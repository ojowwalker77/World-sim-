//! Linear elastodynamics: explicit central-difference time integration of
//! M ü + K u = f with a row-sum lumped mass matrix.
//!
//! The scheme is the Newmark method with β = 0, γ = ½, written in
//! velocity-Verlet form (Hughes 2000, §9.1.3; Belytschko, Liu, Moran &
//! Elkhodary, *Nonlinear Finite Elements for Continua and Structures*,
//! 2nd ed., Wiley 2014, §6.2). It is second-order accurate, symplectic
//! (no secular energy drift) and conditionally stable for
//! Δt ≤ 2/ω_max, with ω_max the largest natural frequency of the mesh.
//!
//! Kernel units: as in [`super::elasticity`]; time in s.

use super::elasticity::{volume_factor, ElasticProblem};
use super::shape::{gauss_square, map_point};

/// Explicit dynamics state built from an [`ElasticProblem`] (its mesh,
/// material, supports and constant external loads; thermal loads are not
/// used).
pub struct ExplicitDynamics {
    conn: Vec<Vec<usize>>,
    ke: Vec<Vec<f64>>,
    mass: Vec<f64>,
    fixed: Vec<Option<f64>>,
    f_ext: Vec<f64>,
    /// Displacements, m (global dof order).
    pub u: Vec<f64>,
    /// Velocities, m s⁻¹.
    pub v: Vec<f64>,
    a: Vec<f64>,
    time: f64,
}

impl ExplicitDynamics {
    /// Builds the integrator; initial displacement `u0` and velocity `v0`
    /// are nodal [x, y] pairs.
    pub fn new(problem: &ElasticProblem<'_>, u0: &[[f64; 2]], v0: &[[f64; 2]]) -> Self {
        let mesh = problem.mesh();
        let p = mesh.order();
        let rho = problem.material().density;
        let ndofs = mesh.n_nodes() * 2;
        let mut mass = vec![0.0; ndofs];
        let mut ke = Vec::new();
        let mut conn = Vec::new();
        for e in 0..mesh.elements().len() {
            let (k, _) = problem.element_matrices(e);
            ke.push(k);
            let coords = mesh.element_coords(e);
            let nodes = &mesh.elements()[e];
            // Row-sum lumping of the consistent mass ρ ∫ N_a N_b dV: the
            // row sum is ρ ∫ N_a dV (Σ_b N_b = 1).
            for (pt, w) in gauss_square(p + 1) {
                let mp = map_point(p, &coords, pt[0], pt[1]);
                let dv = w * mp.det_j * volume_factor(problem.analysis(), mp.x);
                for (a, &n) in nodes.iter().enumerate() {
                    let m = rho * mp.n[a] * dv;
                    mass[2 * n] += m;
                    mass[2 * n + 1] += m;
                }
            }
            conn.push(nodes.iter().flat_map(|&n| [2 * n, 2 * n + 1]).collect());
        }
        assert!(
            mass.iter().all(|&m| m > 0.0),
            "lumped mass must be positive"
        );
        let fixed = problem.fixed_values();
        let mut u: Vec<f64> = u0.iter().flat_map(|x| [x[0], x[1]]).collect();
        let mut v: Vec<f64> = v0.iter().flat_map(|x| [x[0], x[1]]).collect();
        for (g, fv) in fixed.iter().enumerate() {
            if let Some(val) = fv {
                u[g] = *val;
                v[g] = 0.0;
            }
        }
        let f_ext = problem.external_load_vector();
        let mut s = Self {
            conn,
            ke,
            mass,
            fixed,
            f_ext,
            u,
            v,
            a: vec![0.0; ndofs],
            time: 0.0,
        };
        s.a = s.acceleration();
        s
    }

    fn internal_force(&self, u: &[f64]) -> Vec<f64> {
        let mut f = vec![0.0; u.len()];
        for (ed, k) in self.conn.iter().zip(&self.ke) {
            let m = ed.len();
            for a in 0..m {
                let s: f64 = (0..m).map(|b| k[a * m + b] * u[ed[b]]).sum();
                f[ed[a]] += s;
            }
        }
        f
    }

    fn acceleration(&self) -> Vec<f64> {
        let fi = self.internal_force(&self.u);
        (0..self.u.len())
            .map(|g| {
                if self.fixed[g].is_some() {
                    0.0
                } else {
                    (self.f_ext[g] - fi[g]) / self.mass[g]
                }
            })
            .collect()
    }

    /// Largest natural frequency ω_max of the lumped system (rad s⁻¹),
    /// by power iteration on M⁻¹K restricted to free dofs (Golub & Van
    /// Loan 2013, §8.2.1), with a deterministic start vector.
    pub fn max_frequency(&self) -> f64 {
        let n = self.u.len();
        let free = |g: usize| self.fixed[g].is_none();
        let mut x: Vec<f64> = (0..n)
            .map(|g| {
                if free(g) {
                    1.0 + ((g * 7919) % 13) as f64 / 13.0
                } else {
                    0.0
                }
            })
            .collect();
        let mut lam = 0.0;
        for _ in 0..500 {
            // Symmetric form: y = M^{-1/2} K M^{-1/2} x.
            let xs: Vec<f64> = (0..n).map(|g| x[g] / self.mass[g].sqrt()).collect();
            let kx = self.internal_force(&xs);
            let y: Vec<f64> = (0..n)
                .map(|g| {
                    if free(g) {
                        kx[g] / self.mass[g].sqrt()
                    } else {
                        0.0
                    }
                })
                .collect();
            let norm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
            let new_lam = x.iter().zip(&y).map(|(a, b)| a * b).sum::<f64>()
                / x.iter().map(|v| v * v).sum::<f64>();
            x = y.iter().map(|v| v / norm).collect();
            if (new_lam - lam).abs() <= 1e-10 * new_lam {
                lam = new_lam;
                break;
            }
            lam = new_lam;
        }
        lam.sqrt()
    }

    /// Advances by Δt: v½ = v + ½Δt a; u += Δt v½; a = M⁻¹(f − K u);
    /// v = v½ + ½Δt a.
    pub fn step(&mut self, dt: f64) {
        let n = self.u.len();
        for g in 0..n {
            if self.fixed[g].is_none() {
                self.v[g] += 0.5 * dt * self.a[g];
                self.u[g] += dt * self.v[g];
            }
        }
        self.a = self.acceleration();
        for g in 0..n {
            if self.fixed[g].is_none() {
                self.v[g] += 0.5 * dt * self.a[g];
            }
        }
        self.time += dt;
    }

    /// Kinetic energy ½ vᵀ M v.
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self
            .v
            .iter()
            .zip(&self.mass)
            .map(|(v, m)| m * v * v)
            .sum::<f64>()
    }

    /// Strain energy ½ uᵀ K u.
    pub fn strain_energy(&self) -> f64 {
        let f = self.internal_force(&self.u);
        0.5 * f.iter().zip(&self.u).map(|(a, b)| a * b).sum::<f64>()
    }

    /// Total mechanical energy minus the potential of the constant external
    /// loads, ½vᵀMv + ½uᵀKu − fᵀu: conserved by the exact dynamics.
    pub fn total_energy(&self) -> f64 {
        self.kinetic_energy() + self.strain_energy()
            - self
                .f_ext
                .iter()
                .zip(&self.u)
                .map(|(a, b)| a * b)
                .sum::<f64>()
    }

    /// Displacement of node `n`.
    pub fn node_displacement(&self, n: usize) -> [f64; 2] {
        [self.u[2 * n], self.u[2 * n + 1]]
    }

    /// Elapsed time, s.
    pub fn time(&self) -> f64 {
        self.time
    }
}
