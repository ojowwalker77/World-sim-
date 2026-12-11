//! Direct solver for the discrete pressure Poisson equation of the
//! staggered (MAC) grid.
//!
//! The five-point Laplacian with homogeneous Neumann (wall) or periodic
//! conditions in each direction is diagonalised exactly by the discrete
//! cosine (DCT-II) or real Fourier basis of each direction (Schumann &
//! Sweet, "A direct method for the solution of Poisson's equation with
//! Neumann boundary conditions on a staggered grid of arbitrary size",
//! J. Comput. Phys. 20, 171–182 (1976), doi:10.1016/0021-9991(76)90062-2;
//! Strang, "The discrete cosine transform", SIAM Rev. 41, 135–147 (1999),
//! doi:10.1137/S0036144598336745). The transforms are applied as dense
//! orthogonal matrices, O(n⁴) per solve for an n³ grid (O(n³) in 2-D), which is exact,
//! deterministic and fast enough at the resolutions used here.

/// Whether a direction is periodic or bounded by walls (Neumann for the
/// pressure correction).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PoissonBc {
    /// Periodic.
    Periodic,
    /// Homogeneous Neumann at both ends (impermeable walls).
    Neumann,
}

/// Orthonormal eigenbasis of the 1-D second-difference operator.
#[derive(Debug, Clone)]
struct Basis {
    /// q[i * n + k]: component i of eigenvector k.
    q: Vec<f64>,
    /// Eigenvalues of (φ_{i+1} − 2φ_i + φ_{i−1})/h², all ≤ 0.
    lambda: Vec<f64>,
}

impl Basis {
    fn new(n: usize, h: f64, bc: PoissonBc) -> Self {
        let mut q = vec![0.0; n * n];
        let mut lambda = vec![0.0; n];
        let nf = n as f64;
        let pi = std::f64::consts::PI;
        match bc {
            PoissonBc::Neumann => {
                for k in 0..n {
                    let c = if k == 0 {
                        (1.0 / nf).sqrt()
                    } else {
                        (2.0 / nf).sqrt()
                    };
                    for i in 0..n {
                        q[i * n + k] = c * (pi * k as f64 * (i as f64 + 0.5) / nf).cos();
                    }
                    let s = (pi * k as f64 / (2.0 * nf)).sin();
                    lambda[k] = -4.0 * s * s / (h * h);
                }
            }
            PoissonBc::Periodic => {
                // k = 0: constant; then cos/sin pairs; for even n, the
                // alternating mode last.
                let mut k = 0;
                let mut push = |f: &dyn Fn(usize) -> f64, m: usize, q: &mut Vec<f64>| {
                    for i in 0..n {
                        q[i * n + k] = f(i);
                    }
                    let s = (pi * m as f64 / nf).sin();
                    lambda[k] = -4.0 * s * s / (h * h);
                    k += 1;
                };
                push(&|_| (1.0 / nf).sqrt(), 0, &mut q);
                for m in 1..n.div_ceil(2) {
                    let w = 2.0 * pi * m as f64 / nf;
                    push(&|i| (2.0 / nf).sqrt() * (w * i as f64).cos(), m, &mut q);
                    push(&|i| (2.0 / nf).sqrt() * (w * i as f64).sin(), m, &mut q);
                }
                if n % 2 == 0 {
                    push(
                        &|i| if i % 2 == 0 { 1.0 } else { -1.0 } / nf.sqrt(),
                        n / 2,
                        &mut q,
                    );
                }
            }
        }
        Self { q, lambda }
    }
}

/// Exact solver for L φ = r on an `n[0] × n[1] × n[2]` cell grid, where L
/// is the staggered-grid Laplacian D·G with the given boundary conditions.
/// A direction with one cell must be periodic and then contributes nothing.
#[derive(Debug, Clone)]
pub struct Poisson {
    b: [Basis; 3],
    n: [usize; 3],
    work: Vec<f64>,
}

impl Poisson {
    /// Solver for `n` cells with spacings `h` (m) and conditions `bc`.
    pub fn new(n: [usize; 3], h: [f64; 3], bc: [PoissonBc; 3]) -> Self {
        Self {
            b: [0, 1, 2].map(|d| Basis::new(n[d], h[d], bc[d])),
            n,
            work: vec![0.0; n[0] * n[1] * n[2]],
        }
    }

    /// Applies the 1-D matrix `m` (n×n, m[i * n + k]) along direction `d`:
    /// out[.., i, ..] = Σ_k m[i, k] in[.., k, ..] if `transpose` is false,
    /// Σ_k m[k, i] in[.., k, ..] otherwise.
    fn apply_dir(&self, d: usize, transpose: bool, src: &[f64], dst: &mut [f64]) {
        let n = self.n;
        let stride = [1, n[0], n[0] * n[1]][d];
        let nd = n[d];
        let q = &self.b[d].q;
        let total = n[0] * n[1] * n[2];
        for base in 0..total {
            // Visit each line once, from its first element.
            if (base / stride) % nd != 0 {
                continue;
            }
            for i in 0..nd {
                let mut s = 0.0;
                for k in 0..nd {
                    let m = if transpose {
                        q[k * nd + i]
                    } else {
                        q[i * nd + k]
                    };
                    s += m * src[base + k * stride];
                }
                dst[base + i * stride] = s;
            }
        }
    }

    /// Solves L φ = r. Arrays are stored x fastest, then y, then z. `r`
    /// must have zero sum when no direction has a Dirichlet condition
    /// (always, here); the zero-mean solution is returned.
    pub fn solve(&mut self, r: &[f64], phi: &mut [f64]) {
        let mut work = std::mem::take(&mut self.work);
        // Forward transform: phi = Qzᵀ Qyᵀ Qxᵀ r.
        self.apply_dir(0, true, r, &mut work);
        self.apply_dir(1, true, &work, phi);
        self.apply_dir(2, true, phi, &mut work);
        let n = self.n;
        for c in 0..n[2] {
            for b in 0..n[1] {
                for a in 0..n[0] {
                    let idx = a + n[0] * (b + n[1] * c);
                    let lam = self.b[0].lambda[a] + self.b[1].lambda[b] + self.b[2].lambda[c];
                    work[idx] = if lam == 0.0 { 0.0 } else { work[idx] / lam };
                }
            }
        }
        // Back: phi = Qx Qy Qz work.
        self.apply_dir(2, false, &work, phi);
        self.apply_dir(1, false, phi, &mut work);
        self.apply_dir(0, false, &work, phi);
        self.work = work;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn apply(nx: usize, nz: usize, dx: f64, dz: f64, bc: [PoissonBc; 2], phi: &[f64]) -> Vec<f64> {
        let at = |i: isize, j: isize, ci: usize, cj: usize| -> Option<f64> {
            let wrap = |v: isize, n: usize, b: PoissonBc| -> Option<usize> {
                if v >= 0 && (v as usize) < n {
                    Some(v as usize)
                } else if b == PoissonBc::Periodic {
                    Some(v.rem_euclid(n as isize) as usize)
                } else {
                    None
                }
            };
            let _ = (ci, cj);
            Some(phi[wrap(j, nz, bc[1])? * nx + wrap(i, nx, bc[0])?])
        };
        let mut out = vec![0.0; nx * nz];
        for j in 0..nz {
            for i in 0..nx {
                let c = phi[j * nx + i];
                let (ii, jj) = (i as isize, j as isize);
                let mut s = 0.0;
                for (di, dj, h) in [(1, 0, dx), (-1, 0, dx), (0, 1, dz), (0, -1, dz)] {
                    if let Some(v) = at(ii + di, jj + dj, i, j) {
                        s += (v - c) / (h * h);
                    }
                }
                out[j * nx + i] = s;
            }
        }
        out
    }

    #[test]
    fn solves_the_discrete_laplacian_exactly() {
        for bc in [
            [PoissonBc::Neumann, PoissonBc::Neumann],
            [PoissonBc::Periodic, PoissonBc::Neumann],
            [PoissonBc::Periodic, PoissonBc::Periodic],
            [PoissonBc::Neumann, PoissonBc::Periodic],
        ] {
            for (nx, nz) in [(8, 5), (7, 12)] {
                let (dx, dz) = (0.3, 0.17);
                // Pseudo-random zero-mean right-hand side (deterministic LCG).
                let mut seed: u64 = 12345;
                let mut r: Vec<f64> = (0..nx * nz)
                    .map(|_| {
                        seed = seed
                            .wrapping_mul(6364136223846793005)
                            .wrapping_add(1442695040888963407);
                        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
                    })
                    .collect();
                let mean = r.iter().sum::<f64>() / r.len() as f64;
                r.iter_mut().for_each(|v| *v -= mean);
                let mut p = Poisson::new(
                    [nx, nz, 1],
                    [dx, dz, 1.0],
                    [bc[0], bc[1], PoissonBc::Periodic],
                );
                let mut phi = vec![0.0; nx * nz];
                p.solve(&r, &mut phi);
                let back = apply(nx, nz, dx, dz, bc, &phi);
                let scale = r.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                for (a, b) in back.iter().zip(&r) {
                    assert!(
                        (a - b).abs() < 1e-12 * scale,
                        "{bc:?} {nx}x{nz}: {a} vs {b}"
                    );
                }
                assert!(phi.iter().sum::<f64>().abs() < 1e-10);
            }
        }
    }
}
