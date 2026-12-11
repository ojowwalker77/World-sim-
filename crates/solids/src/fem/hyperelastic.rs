//! Finite-strain elasticity: the compressible neo-Hookean solid in a total
//! Lagrangian finite-element formulation (plane strain).
//!
//! Strain energy per unit reference volume (Ciarlet, *Mathematical
//! Elasticity* I, North-Holland (1988), §4.10; Bonet & Wood, *Nonlinear
//! Continuum Mechanics for Finite Element Analysis*, 2nd ed., CUP (2008),
//! §6.4.3):
//!
//! ```text
//! W(F) = μ/2 (tr C − 3) − μ ln J + λ/2 (ln J)²,   C = FᵀF, J = det F
//! P    = ∂W/∂F = μ (F − F⁻ᵀ) + λ ln J F⁻ᵀ                (first Piola–Kirchhoff)
//! A_iJkL = ∂P_iJ/∂F_kL = μ δ_ik δ_JL + λ F⁻¹_Ji F⁻¹_Lk + (μ − λ ln J) F⁻¹_Li F⁻¹_Jk
//! ```
//!
//! μ and λ are the Lamé constants of the small-strain limit, so the model
//! reduces to linear isotropic elasticity for small displacement gradients
//! and is frame indifferent for large rotations. W → ∞ as J → 0, so no
//! element can be compressed to zero volume.
//!
//! Plane strain: F = [[F₁₁, F₁₂, 0], [F₂₁, F₂₂, 0], [0, 0, 1]]; the
//! in-plane blocks of P and A use the 2 × 2 inverse, and P₃₃ =
//! μ(1 − 1) + λ ln J = λ ln J is the out-of-plane stress.
//!
//! Weak form in the reference configuration (dead loads):
//! ∫ P : ∇₀δu dV = ∫ b₀·δu dV + ∫ t₀·δu dA, solved by Newton's method on the
//! exact tangent K = ∫ ∇₀N A ∇₀N dV (quadratic convergence).
//!
//! Kernel units: positions in m, P and moduli in Pa, b₀ in N m⁻³, t₀ in Pa
//! (per unit reference area); forces per unit thickness.

use super::dofs::DofMap;
use super::mesh::{edge_metric, edge_points, Mesh, Side};
use super::shape::{gauss_square, map_point};
use super::skyline::NotPositiveDefinite;
use crate::elastic::Isotropic;

type Field = Box<dyn Fn([f64; 2]) -> [f64; 2]>;
type EdgeLoad = Box<dyn Fn([f64; 2], [f64; 2]) -> [f64; 2]>;

/// Compressible neo-Hookean material (Lamé constants in Pa).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NeoHookean {
    /// Shear modulus μ.
    pub mu: f64,
    /// First Lamé constant λ.
    pub lambda: f64,
}

/// 2 × 2 deformation gradient (plane strain, F₃₃ = 1).
pub type Grad2 = [[f64; 2]; 2];

impl NeoHookean {
    /// From the small-strain moduli of an isotropic solid.
    pub fn from_isotropic(el: &Isotropic) -> Self {
        Self {
            mu: el.g(),
            lambda: el.lambda(),
        }
    }

    fn inv_and_det(f: &Grad2) -> (Grad2, f64) {
        let j = f[0][0] * f[1][1] - f[0][1] * f[1][0];
        let inv = [[f[1][1] / j, -f[0][1] / j], [-f[1][0] / j, f[0][0] / j]];
        (inv, j)
    }

    /// Strain energy per unit reference volume (J m⁻³). Infinite for J ≤ 0.
    pub fn energy(&self, f: &Grad2) -> f64 {
        let (_, j) = Self::inv_and_det(f);
        if j <= 0.0 {
            return f64::INFINITY;
        }
        let tr_c = f[0][0].powi(2) + f[0][1].powi(2) + f[1][0].powi(2) + f[1][1].powi(2) + 1.0;
        let lj = j.ln();
        0.5 * self.mu * (tr_c - 3.0) - self.mu * lj + 0.5 * self.lambda * lj * lj
    }

    /// In-plane first Piola–Kirchhoff stress P_iJ (Pa) and the
    /// out-of-plane component P₃₃.
    pub fn piola(&self, f: &Grad2) -> (Grad2, f64) {
        let (inv, j) = Self::inv_and_det(f);
        let lj = j.ln();
        let mut p = [[0.0; 2]; 2];
        for i in 0..2 {
            for jj in 0..2 {
                // F⁻ᵀ_iJ = F⁻¹_Ji
                p[i][jj] = self.mu * f[i][jj] + (self.lambda * lj - self.mu) * inv[jj][i];
            }
        }
        (p, self.lambda * lj)
    }

    /// Cauchy stress σ = J⁻¹ P Fᵀ, components [11, 22, 33, 12] (Pa).
    pub fn cauchy(&self, f: &Grad2) -> [f64; 4] {
        let (p, p33) = self.piola(f);
        let (_, j) = Self::inv_and_det(f);
        let s = |a: usize, b: usize| (p[a][0] * f[b][0] + p[a][1] * f[b][1]) / j;
        [s(0, 0), s(1, 1), p33 / j, s(0, 1)]
    }

    /// Material tangent A_iJkL = ∂P_iJ/∂F_kL, indexed [i][J][k][L].
    pub fn tangent(&self, f: &Grad2) -> [[[[f64; 2]; 2]; 2]; 2] {
        let (inv, j) = Self::inv_and_det(f);
        let lj = j.ln();
        let mut a = [[[[0.0; 2]; 2]; 2]; 2];
        for (i, ai) in a.iter_mut().enumerate() {
            for (jj, aij) in ai.iter_mut().enumerate() {
                for (k, aijk) in aij.iter_mut().enumerate() {
                    for (l, v) in aijk.iter_mut().enumerate() {
                        let d = if i == k && jj == l { self.mu } else { 0.0 };
                        *v = d
                            + self.lambda * inv[jj][i] * inv[l][k]
                            + (self.mu - self.lambda * lj) * inv[l][i] * inv[jj][k];
                    }
                }
            }
        }
        a
    }
}

/// Failure of a load step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HyperelasticError {
    /// The tangent is not positive definite (instability, or a Newton
    /// iterate far from equilibrium).
    Singular(NotPositiveDefinite),
    /// An element was inverted (J ≤ 0) at a Gauss point.
    Inverted,
    /// Newton did not reach the tolerance.
    NoConvergence {
        /// Relative residual reached.
        residual: f64,
    },
}

/// Result of a converged load step.
#[derive(Debug, Clone, PartialEq)]
pub struct HyperelasticStep {
    /// Load factor λ.
    pub load: f64,
    /// Relative residual after each Newton iteration (first entry: after
    /// the predictor).
    pub residuals: Vec<f64>,
}

/// A plane-strain neo-Hookean boundary-value problem (total Lagrangian).
/// Prescribed displacements, body force and tractions all scale with the
/// load factor.
pub struct HyperelasticProblem<'m> {
    mesh: &'m Mesh,
    material: NeoHookean,
    fixed: Vec<Option<f64>>,
    body: Option<Field>,
    edge_loads: Vec<(Side, EdgeLoad)>,
    u: Vec<f64>,
    load: f64,
    /// Newton tolerance on the relative residual.
    pub tolerance: f64,
    /// Maximum Newton iterations per step.
    pub max_iterations: usize,
}

impl<'m> HyperelasticProblem<'m> {
    /// New problem on any-order Lagrange quadrilateral mesh.
    pub fn new(mesh: &'m Mesh, material: NeoHookean) -> Self {
        Self {
            mesh,
            material,
            fixed: vec![None; mesh.n_nodes() * 2],
            body: None,
            edge_loads: Vec::new(),
            u: vec![0.0; mesh.n_nodes() * 2],
            load: 0.0,
            tolerance: 1e-11,
            max_iterations: 30,
        }
    }

    /// Prescribes component `comp` of `node` to `value` × load.
    pub fn fix(&mut self, node: usize, comp: usize, value: f64) {
        self.fixed[node * 2 + comp] = Some(value);
    }

    /// Prescribes component `comp` on a side to f(X) × load.
    pub fn fix_side(&mut self, side: Side, comp: usize, f: impl Fn([f64; 2]) -> f64) {
        for n in self.mesh.side_nodes(side) {
            let v = f(self.mesh.nodes()[n]);
            self.fix(n, comp, v);
        }
    }

    /// Body force per unit reference volume b₀(X) (N m⁻³), dead load.
    pub fn body_force(&mut self, b: impl Fn([f64; 2]) -> [f64; 2] + 'static) {
        self.body = Some(Box::new(b));
    }

    /// Dead traction per unit reference area t₀(X, N) on a side (Pa).
    pub fn traction(&mut self, side: Side, t: impl Fn([f64; 2], [f64; 2]) -> [f64; 2] + 'static) {
        self.edge_loads.push((side, Box::new(t)));
    }

    /// Converged displacement vector (node-major, 2 per node).
    pub fn displacements(&self) -> &[f64] {
        &self.u
    }

    /// Current load factor.
    pub fn load(&self) -> f64 {
        self.load
    }

    fn quad_n(&self) -> usize {
        self.mesh.order() + 1
    }

    /// Deformation gradient at reference point (ξ, η) of element e for
    /// displacement u; returns (F, mapped point).
    fn grad(&self, e: usize, u: &[f64], xi: f64, eta: f64) -> (Grad2, super::shape::MappedPoint) {
        let coords = self.mesh.element_coords(e);
        let mp = map_point(self.mesh.order(), &coords, xi, eta);
        let mut f = [[1.0, 0.0], [0.0, 1.0]];
        for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
            for (i, fi) in f.iter_mut().enumerate() {
                for (jj, v) in fi.iter_mut().enumerate() {
                    *v += u[2 * node + i] * mp.grad[a][jj];
                }
            }
        }
        (f, mp)
    }

    fn external(&self) -> Vec<f64> {
        let p = self.mesh.order();
        let mut f = vec![0.0; self.mesh.n_nodes() * 2];
        if let Some(b) = &self.body {
            for e in 0..self.mesh.elements().len() {
                let coords = self.mesh.element_coords(e);
                for (pt, w) in gauss_square(p + 2) {
                    let mp = map_point(p, &coords, pt[0], pt[1]);
                    let bv = b(mp.x);
                    let dv = w * mp.det_j;
                    for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
                        f[2 * node] += mp.n[a] * bv[0] * dv;
                        f[2 * node + 1] += mp.n[a] * bv[1] * dv;
                    }
                }
            }
        }
        for (side, t) in &self.edge_loads {
            for e in self.mesh.side_elements(*side) {
                let coords = self.mesh.element_coords(e);
                for (pt, w) in edge_points(*side, p + 2) {
                    let mp = map_point(p, &coords, pt[0], pt[1]);
                    let (len, n) = edge_metric(p, &coords, *side, pt[0], pt[1]);
                    let tv = t(mp.x, n);
                    for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
                        f[2 * node] += mp.n[a] * tv[0] * w * len;
                        f[2 * node + 1] += mp.n[a] * tv[1] * w * len;
                    }
                }
            }
        }
        f
    }

    /// Internal force and element tangents at u.
    #[allow(clippy::type_complexity)]
    fn evaluate(&self, u: &[f64]) -> Result<(Vec<f64>, Vec<Vec<f64>>), HyperelasticError> {
        let ne = self.mesh.elements().len();
        let mut fint = vec![0.0; u.len()];
        let mut kes = Vec::with_capacity(ne);
        for e in 0..ne {
            let conn = &self.mesh.elements()[e];
            let nd = 2 * conn.len();
            let mut ke = vec![0.0; nd * nd];
            for (pt, w) in gauss_square(self.quad_n()) {
                let (f, mp) = self.grad(e, u, pt[0], pt[1]);
                if f[0][0] * f[1][1] - f[0][1] * f[1][0] <= 0.0 {
                    return Err(HyperelasticError::Inverted);
                }
                let dv = w * mp.det_j;
                let (p, _) = self.material.piola(&f);
                let a4 = self.material.tangent(&f);
                for (a, &node) in conn.iter().enumerate() {
                    let g = mp.grad[a];
                    for i in 0..2 {
                        fint[2 * node + i] += (p[i][0] * g[0] + p[i][1] * g[1]) * dv;
                    }
                }
                for a in 0..conn.len() {
                    let ga = mp.grad[a];
                    for b in 0..conn.len() {
                        let gb = mp.grad[b];
                        for i in 0..2 {
                            for k in 0..2 {
                                let mut s = 0.0;
                                for jj in 0..2 {
                                    for l in 0..2 {
                                        s += ga[jj] * a4[i][jj][k][l] * gb[l];
                                    }
                                }
                                ke[(2 * b + k) * nd + 2 * a + i] += s * dv;
                            }
                        }
                    }
                }
            }
            kes.push(ke);
        }
        Ok((fint, kes))
    }

    /// Advances to load factor `load` by Newton's method, starting from a
    /// linearised predictor about the last converged state. On failure the
    /// converged state is kept.
    pub fn step_to(&mut self, load: f64) -> Result<HyperelasticStep, HyperelasticError> {
        let mask: Vec<bool> = self.fixed.iter().map(|v| v.is_some()).collect();
        let dofs = DofMap::new(self.mesh, 2, &mask);
        let fext: Vec<f64> = self.external().iter().map(|v| v * load).collect();
        let mut du_fixed = vec![0.0; self.u.len()];
        for (g, v) in self.fixed.iter().enumerate() {
            if let Some(v) = v {
                du_fixed[g] = v * load - self.u[g];
            }
        }
        let zero = vec![0.0; self.u.len()];
        let mut u = self.u.clone();
        let mut residuals = Vec::new();
        let mut predictor = true;
        for _ in 0..=self.max_iterations {
            let (fint, kes) = self.evaluate(&u)?;
            let mut r = vec![0.0; dofs.n_eq()];
            let (mut scale, mut rn) = (0.0f64, 0.0f64);
            for g in 0..u.len() {
                match dofs.eq(g) {
                    Some(i) => {
                        r[i] = fext[g] - fint[g];
                        rn += r[i] * r[i];
                        scale += fext[g] * fext[g];
                    }
                    None => scale += fint[g] * fint[g],
                }
            }
            if !predictor {
                let rel = rn.sqrt() / scale.sqrt().max(f64::MIN_POSITIVE);
                residuals.push(rel);
                if rel <= self.tolerance {
                    self.u = u;
                    self.load = load;
                    return Ok(HyperelasticStep { load, residuals });
                }
            }
            let mut k = dofs.skyline(self.mesh);
            let lift = if predictor { &du_fixed } else { &zero };
            for (e, ke) in kes.iter().enumerate() {
                let ed = dofs.element_dofs(self.mesh, e);
                dofs.assemble(&mut k, &mut r, &ed, ke, lift);
            }
            k.factor().map_err(HyperelasticError::Singular)?;
            k.solve(&mut r);
            for g in 0..u.len() {
                match dofs.eq(g) {
                    Some(i) => u[g] += r[i],
                    None if predictor => u[g] += du_fixed[g],
                    None => {}
                }
            }
            predictor = false;
        }
        Err(HyperelasticError::NoConvergence {
            residual: residuals.last().copied().unwrap_or(f64::INFINITY),
        })
    }

    /// L² norm of the displacement error against an exact field u(X),
    /// integrated over the reference domain.
    pub fn l2_error(&self, exact: impl Fn([f64; 2]) -> [f64; 2]) -> f64 {
        let p = self.mesh.order();
        let mut s = 0.0;
        for e in 0..self.mesh.elements().len() {
            let coords = self.mesh.element_coords(e);
            for (pt, w) in gauss_square(p + 2) {
                let mp = map_point(p, &coords, pt[0], pt[1]);
                let mut uh = [0.0; 2];
                for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
                    uh[0] += mp.n[a] * self.u[2 * node];
                    uh[1] += mp.n[a] * self.u[2 * node + 1];
                }
                let ue = exact(mp.x);
                s += ((uh[0] - ue[0]).powi(2) + (uh[1] - ue[1]).powi(2)) * w * mp.det_j;
            }
        }
        s.sqrt()
    }

    /// Deformation gradient at the centroid-like point (ξ, η) of element
    /// `e` in the converged state.
    pub fn deformation_gradient(&self, e: usize, xi: f64, eta: f64) -> Grad2 {
        self.grad(e, &self.u, xi, eta).0
    }

    /// Sum of reaction forces (N m⁻¹) at the given nodes, at the converged
    /// state.
    pub fn reaction(&self, nodes: &[usize]) -> [f64; 2] {
        let (fint, _) = self
            .evaluate(&self.u)
            .expect("converged state is admissible");
        let fext: Vec<f64> = self.external().iter().map(|v| v * self.load).collect();
        let mut r = [0.0; 2];
        for &n in nodes {
            r[0] += fint[2 * n] - fext[2 * n];
            r[1] += fint[2 * n + 1] - fext[2 * n + 1];
        }
        r
    }
}
