//! Direct solver for the discrete pressure Poisson equation of the
//! staggered (MAC) grid.
//!
//! The seven-point Laplacian with periodic conditions is diagonalised by
//! the discrete Fourier transform, with eigenvalues
//! −(4/h²) sin²(πm/n) per direction. A homogeneous Neumann (wall)
//! direction on the staggered grid is equivalent to a periodic one of
//! twice the length with the data mirrored about the wall (the ghost value
//! φ₀ = φ₁ is exactly the half-sample even extension), which is the
//! DCT-II diagonalisation of Schumann & Sweet, "A direct method for the
//! solution of Poisson's equation with Neumann boundary conditions on a
//! staggered grid of arbitrary size", J. Comput. Phys. 20, 171–182 (1976),
//! doi:10.1016/0021-9991(76)90062-2 (see also Strang, SIAM Rev. 41,
//! 135–147 (1999), doi:10.1137/S0036144598336745). The solver therefore
//! applies fast cosine transforms (DCT-II via one FFT, Makhoul 1980) along
//! wall directions and fast Fourier transforms along periodic ones
//! (RustFFT, scalar planner, so results do not depend on the CPU's SIMD
//! features): O(N log N) for N cells, exact to rounding. Lines are
//! transformed in parallel; each line's arithmetic is fixed, so the result
//! does not depend on the number of threads.

use rayon::prelude::*;
use rustfft::num_complex::Complex;
use rustfft::{Fft, FftPlannerScalar};
use std::f64::consts::PI;
use std::sync::Arc;

/// Whether a direction is periodic or bounded by walls (Neumann for the
/// pressure correction).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PoissonBc {
    /// Periodic.
    Periodic,
    /// Homogeneous Neumann at both ends (impermeable walls).
    Neumann,
}

type C64 = Complex<f64>;

/// Forward and inverse FFT plans for one periodic direction.
type FftPair = (Arc<dyn Fft<f64>>, Arc<dyn Fft<f64>>);

/// Applies `f` to every line of `data` along direction `d` of an
/// `n[0] × n[1] × n[2]` array (x fastest), in parallel. Lines along y and z
/// are gathered into contiguous storage first. Each line is processed by
/// the same serial code whatever the thread, so results are deterministic.
fn for_lines<T, S>(
    data: &mut [T],
    n: [usize; 3],
    d: usize,
    tmp: &mut Vec<T>,
    init: impl Fn() -> S + Sync + Send,
    f: impl Fn(&mut S, &mut [T]) + Sync + Send,
) where
    T: Copy + Send + Sync,
{
    let len = n[d];
    if len == 1 {
        return;
    }
    if d == 0 {
        data.par_chunks_mut(len)
            .for_each_init(&init, |s, line| f(s, line));
        return;
    }
    // Gather with direction d fastest: line index = the other two indices.
    let (e1, e2) = if d == 1 { (0, 2) } else { (0, 1) };
    let stride = [1, n[0], n[0] * n[1]];
    tmp.clear();
    tmp.reserve(data.len());
    for b in 0..n[e2] {
        for a in 0..n[e1] {
            let base = a * stride[e1] + b * stride[e2];
            for i in 0..len {
                tmp.push(data[base + i * stride[d]]);
            }
        }
    }
    tmp.par_chunks_mut(len)
        .for_each_init(&init, |s, line| f(s, line));
    let mut k = 0;
    for b in 0..n[e2] {
        for a in 0..n[e1] {
            let base = a * stride[e1] + b * stride[e2];
            for i in 0..len {
                data[base + i * stride[d]] = tmp[k];
                k += 1;
            }
        }
    }
}

/// DCT-II, X_k = Σ_i x_i cos(πk(i + ½)/n), and its inverse, through one
/// complex FFT of length n (Makhoul, "A fast cosine transform in one and
/// two dimensions", IEEE Trans. ASSP 28, 27–34 (1980),
/// doi:10.1109/TASSP.1980.1163351).
struct Dct {
    n: usize,
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
    /// e^{−iπk/(2n)}
    twiddle: Vec<C64>,
}

impl Dct {
    fn new(n: usize, planner: &mut FftPlannerScalar<f64>) -> Self {
        Self {
            n,
            fwd: planner.plan_fft_forward(n),
            inv: planner.plan_fft_inverse(n),
            twiddle: (0..n)
                .map(|k| C64::from_polar(1.0, -PI * k as f64 / (2.0 * n as f64)))
                .collect(),
        }
    }

    fn scratch_len(&self) -> usize {
        self.fwd
            .get_inplace_scratch_len()
            .max(self.inv.get_inplace_scratch_len())
    }

    /// In-place DCT-II of a real line; `v` and `scratch` are work space.
    fn forward(&self, x: &mut [f64], v: &mut [C64], scratch: &mut [C64]) {
        let n = self.n;
        for k in 0..n.div_ceil(2) {
            v[k] = C64::new(x[2 * k], 0.0);
        }
        for k in 0..n / 2 {
            v[n - 1 - k] = C64::new(x[2 * k + 1], 0.0);
        }
        self.fwd.process_with_scratch(&mut v[..n], scratch);
        for k in 0..n {
            x[k] = (v[k] * self.twiddle[k]).re;
        }
    }

    /// In-place inverse of [`Self::forward`].
    fn inverse(&self, x: &mut [f64], v: &mut [C64], scratch: &mut [C64]) {
        let n = self.n;
        for k in 0..n {
            let xr = if k == 0 { 0.0 } else { x[n - k] };
            v[k] = C64::new(x[k], -xr) * self.twiddle[k].conj();
        }
        self.inv.process_with_scratch(&mut v[..n], scratch);
        let s = 1.0 / n as f64;
        for k in 0..n.div_ceil(2) {
            x[2 * k] = v[k].re * s;
        }
        for k in 0..n / 2 {
            x[2 * k + 1] = v[n - 1 - k].re * s;
        }
    }
}

/// Exact solver for L φ = r on an `n[0] × n[1] × n[2]` cell grid, where L
/// is the staggered-grid Laplacian D·G with the given boundary conditions.
/// A direction with one cell must be periodic and then contributes nothing.
pub struct Poisson {
    n: [usize; 3],
    bc: [PoissonBc; 3],
    dct: [Option<Dct>; 3],
    fft: [Option<FftPair>; 3],
    /// 1-D eigenvalues per direction.
    eig: [Vec<f64>; 3],
    scratch_len: usize,
    real: Vec<f64>,
    cplx: Vec<C64>,
    tmp_r: Vec<f64>,
    tmp_c: Vec<C64>,
}

impl std::fmt::Debug for Poisson {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Poisson")
            .field("n", &self.n)
            .field("bc", &self.bc)
            .finish()
    }
}

impl Poisson {
    /// Solver for `n` cells with spacings `h` (m) and conditions `bc`.
    pub fn new(n: [usize; 3], h: [f64; 3], bc: [PoissonBc; 3]) -> Self {
        let mut planner = FftPlannerScalar::<f64>::new();
        let mut dct = [None, None, None];
        let mut fft = [None, None, None];
        let mut eig = [Vec::new(), Vec::new(), Vec::new()];
        let mut scratch_len = 0;
        for d in 0..3 {
            // Neumann: DCT-II modes cos(πk(i+½)/n), λ = −(4/h²) sin²(πk/2n);
            // periodic: Fourier modes, λ = −(4/h²) sin²(πk/n).
            let half = bc[d] == PoissonBc::Neumann;
            eig[d] = (0..n[d])
                .map(|k| {
                    let arg = PI * k as f64 / (n[d] as f64 * if half { 2.0 } else { 1.0 });
                    -4.0 * arg.sin().powi(2) / (h[d] * h[d])
                })
                .collect();
            if half {
                let t = Dct::new(n[d], &mut planner);
                scratch_len = scratch_len.max(t.scratch_len());
                dct[d] = Some(t);
            } else {
                let (f, i) = (
                    planner.plan_fft_forward(n[d]),
                    planner.plan_fft_inverse(n[d]),
                );
                scratch_len = scratch_len
                    .max(f.get_inplace_scratch_len())
                    .max(i.get_inplace_scratch_len());
                fft[d] = Some((f, i));
            }
        }
        let len = n[0] * n[1] * n[2];
        Self {
            n,
            bc,
            dct,
            fft,
            eig,
            scratch_len,
            real: vec![0.0; len],
            cplx: vec![C64::new(0.0, 0.0); len],
            tmp_r: Vec::new(),
            tmp_c: Vec::new(),
        }
    }

    /// Solves L φ = r. Arrays are stored x fastest, then y, then z. `r`
    /// must have zero sum (solvability); the zero-mean solution is returned.
    pub fn solve(&mut self, r: &[f64], phi: &mut [f64]) {
        let n = self.n;
        let nmax = *n.iter().max().unwrap();
        let sl = self.scratch_len;
        let init = || (vec![C64::new(0.0, 0.0); nmax], vec![C64::new(0.0, 0.0); sl]);
        // 1. Cosine transforms along wall directions (real data).
        self.real.copy_from_slice(r);
        for d in 0..3 {
            if let Some(t) = &self.dct[d] {
                for_lines(
                    &mut self.real,
                    n,
                    d,
                    &mut self.tmp_r,
                    init,
                    |(v, s), line| t.forward(line, v, s),
                );
            }
        }
        // 2. Fourier transforms along periodic directions.
        for (c, &v) in self.cplx.iter_mut().zip(&self.real) {
            *c = C64::new(v, 0.0);
        }
        for d in 0..3 {
            if let Some((f, _)) = &self.fft[d] {
                for_lines(
                    &mut self.cplx,
                    n,
                    d,
                    &mut self.tmp_c,
                    || vec![C64::new(0.0, 0.0); sl],
                    |s, line| f.process_with_scratch(line, s),
                );
            }
        }
        // 3. Divide by the eigenvalues; the constant mode is set to zero.
        let (ex, ey, ez) = (&self.eig[0], &self.eig[1], &self.eig[2]);
        self.cplx
            .par_chunks_mut(n[0])
            .enumerate()
            .for_each(|(row, line)| {
                let (b, c) = (row % n[1], row / n[1]);
                for (a, v) in line.iter_mut().enumerate() {
                    let lam = ex[a] + ey[b] + ez[c];
                    *v = if lam == 0.0 {
                        C64::new(0.0, 0.0)
                    } else {
                        *v / lam
                    };
                }
            });
        // 4. Inverse Fourier transforms (unnormalised in RustFFT).
        let mut scale = 1.0;
        for d in 0..3 {
            if let Some((_, i)) = &self.fft[d] {
                for_lines(
                    &mut self.cplx,
                    n,
                    d,
                    &mut self.tmp_c,
                    || vec![C64::new(0.0, 0.0); sl],
                    |s, line| i.process_with_scratch(line, s),
                );
                scale /= n[d] as f64;
            }
        }
        for (v, c) in self.real.iter_mut().zip(&self.cplx) {
            *v = c.re * scale;
        }
        // 5. Inverse cosine transforms.
        for d in 0..3 {
            if let Some(t) = &self.dct[d] {
                for_lines(
                    &mut self.real,
                    n,
                    d,
                    &mut self.tmp_r,
                    init,
                    |(v, s), line| t.inverse(line, v, s),
                );
            }
        }
        phi.copy_from_slice(&self.real);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use PoissonBc::{Neumann as N, Periodic as P};

    /// Applies the staggered Laplacian directly (reference operator).
    fn apply(n: [usize; 3], h: [f64; 3], bc: [PoissonBc; 3], phi: &[f64]) -> Vec<f64> {
        let idx = |p: [usize; 3]| p[0] + n[0] * (p[1] + n[1] * p[2]);
        let mut out = vec![0.0; phi.len()];
        for c in 0..n[2] {
            for b in 0..n[1] {
                for a in 0..n[0] {
                    let p = [a, b, c];
                    let centre = phi[idx(p)];
                    let mut s = 0.0;
                    for d in 0..3 {
                        for step in [-1isize, 1] {
                            let v = p[d] as isize + step;
                            let q = if (0..n[d] as isize).contains(&v) {
                                v as usize
                            } else if bc[d] == P {
                                v.rem_euclid(n[d] as isize) as usize
                            } else {
                                continue; // wall: no flux through the face
                            };
                            let mut nb = p;
                            nb[d] = q;
                            s += (phi[idx(nb)] - centre) / (h[d] * h[d]);
                        }
                    }
                    out[idx(p)] = s;
                }
            }
        }
        out
    }

    #[test]
    fn solves_the_discrete_laplacian_exactly() {
        for bc in [[N, N, N], [P, N, P], [P, P, P], [N, P, N], [P, P, N]] {
            for n in [[8, 5, 6], [7, 12, 1], [5, 1, 9]] {
                let bc = [0, 1, 2].map(|d| if n[d] == 1 { P } else { bc[d] });
                let h = [0.3, 0.17, 0.41];
                let len = n[0] * n[1] * n[2];
                // Pseudo-random zero-mean right-hand side (deterministic LCG).
                let mut seed: u64 = 12345;
                let mut r: Vec<f64> = (0..len)
                    .map(|_| {
                        seed = seed
                            .wrapping_mul(6364136223846793005)
                            .wrapping_add(1442695040888963407);
                        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
                    })
                    .collect();
                let mean = r.iter().sum::<f64>() / len as f64;
                r.iter_mut().for_each(|v| *v -= mean);
                let mut p = Poisson::new(n, h, bc);
                let mut phi = vec![0.0; len];
                p.solve(&r, &mut phi);
                let back = apply(n, h, bc, &phi);
                let scale = r.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                for (a, b) in back.iter().zip(&r) {
                    assert!((a - b).abs() < 1e-12 * scale, "{bc:?} {n:?}: {a} vs {b}");
                }
                assert!(phi.iter().sum::<f64>().abs() < 1e-10);
            }
        }
    }
}
