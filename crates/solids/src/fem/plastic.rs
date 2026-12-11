//! Incremental elastoplastic finite-element analysis (plane strain and
//! axisymmetry) with Newton–Raphson iteration on the consistent tangent.
//!
//! Equilibrium at each load level λ: R(u) = ∫ B̄ᵀ σ(ε(u)) dV − λ f_ext = 0
//! with prescribed displacements λ ū, solved by Newton's method using the
//! algorithmic tangent of the return map (Simo & Taylor, *Comput. Methods
//! Appl. Mech. Eng.* 48, 101 (1985)), which gives quadratic convergence for
//! the symmetric models (J2, associated Drucker–Prager). Non-symmetric
//! tangents (non-associated flow) are symmetrised, which still converges,
//! only linearly.
//!
//! Elements: 4-node quadrilaterals with the B̄ (mean-dilatation) method of
//! Hughes, *Int. J. Numer. Meth. Eng.* 15, 1413 (1980) (equivalently
//! Nagtegaal, Parks & Rice, *Comput. Methods Appl. Mech. Eng.* 4, 153
//! (1974)): the volumetric strain is replaced by its element average, which
//! removes the volumetric locking that otherwise spoils near-incompressible
//! plastic flow.
//!
//! Kernel units as in [`super::elasticity`].

use super::dofs::DofMap;
use super::elasticity::{volume_factor, Analysis};
use super::mesh::{edge_metric, edge_points, Mesh, Side};
use super::shape::{gauss_square, map_point};
use super::skyline::NotPositiveDefinite;
use crate::plasticity::{Constitutive, PlasticState};
use crate::tensor::Sym3;

/// Map of the 4 element strain components [11, 22, 33, 12] to Voigt
/// indices.
const VOIGT: [usize; 4] = [0, 1, 2, 5];

type EdgeLoad = Box<dyn Fn([f64; 2], [f64; 2]) -> [f64; 2]>;

/// Failure of an incremental step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PlasticError {
    /// Singular tangent.
    Singular(NotPositiveDefinite),
    /// Newton did not converge at this load factor (for example beyond a
    /// limit load under load control).
    NoConvergence {
        /// Load factor of the failed step.
        lambda: f64,
        /// Relative residual reached.
        residual: f64,
    },
}

/// An elastoplastic boundary-value problem on a Q4 mesh.
pub struct PlasticProblem<'m, M: Constitutive> {
    mesh: &'m Mesh,
    analysis: Analysis,
    material: M,
    fixed: Vec<Option<f64>>,
    edge_loads: Vec<(Side, EdgeLoad)>,
    /// Converged displacements (global dof order).
    u: Vec<f64>,
    /// Converged history at each Gauss point, element-major.
    history: Vec<PlasticState>,
    /// Stress at each Gauss point after the last converged step.
    stress: Vec<Sym3>,
    lambda: f64,
    /// Internal force at the converged state.
    fint: Vec<f64>,
    /// Newton tolerance on the relative residual.
    pub tolerance: f64,
    /// Maximum Newton iterations per step.
    pub max_iterations: usize,
}

struct ElementPoint {
    bbar: Vec<[f64; 4]>,
    dv: f64,
}

/// Result of one converged load step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepReport {
    /// Load factor λ.
    pub lambda: f64,
    /// Newton iterations used.
    pub iterations: usize,
    /// Final relative residual.
    pub residual: f64,
}

impl<'m, M: Constitutive> PlasticProblem<'m, M> {
    /// New problem. Only Q4 meshes, plane strain or axisymmetry.
    pub fn new(mesh: &'m Mesh, analysis: Analysis, material: M) -> Self {
        assert_eq!(mesh.order(), 1, "elastoplastic analysis uses Q4 B̄ elements");
        assert!(
            analysis != Analysis::PlaneStress,
            "plane stress needs a plane-stress-projected return map (not implemented)"
        );
        let ng = mesh.elements().len() * 4;
        Self {
            mesh,
            analysis,
            material,
            fixed: vec![None; mesh.n_nodes() * 2],
            edge_loads: Vec::new(),
            u: vec![0.0; mesh.n_nodes() * 2],
            history: vec![PlasticState::default(); ng],
            stress: vec![Sym3::ZERO; ng],
            lambda: 0.0,
            fint: vec![0.0; mesh.n_nodes() * 2],
            tolerance: 1e-9,
            max_iterations: 50,
        }
    }

    /// Prescribes component `comp` of `node` to `value` × λ.
    pub fn fix(&mut self, node: usize, comp: usize, value: f64) {
        self.fixed[node * 2 + comp] = Some(value);
    }

    /// Prescribes component `comp` on a side to f(x) × λ.
    pub fn fix_side(&mut self, side: Side, comp: usize, f: impl Fn([f64; 2]) -> f64) {
        for n in self.mesh.side_nodes(side) {
            let v = f(self.mesh.nodes()[n]);
            self.fix(n, comp, v);
        }
    }

    /// Reference surface traction t(x, n) on a side, scaled by λ.
    pub fn traction(&mut self, side: Side, t: impl Fn([f64; 2], [f64; 2]) -> [f64; 2] + 'static) {
        self.edge_loads.push((side, Box::new(t)));
    }

    /// Reference pressure on a side, scaled by λ.
    pub fn pressure(&mut self, side: Side, p: f64) {
        self.traction(side, move |_, n| [-p * n[0], -p * n[1]]);
    }

    /// Converged displacement of a node.
    pub fn displacement(&self, node: usize) -> [f64; 2] {
        [self.u[2 * node], self.u[2 * node + 1]]
    }

    /// Current load factor.
    pub fn lambda(&self) -> f64 {
        self.lambda
    }

    /// Converged stress and history at Gauss point `q` (0..4) of element
    /// `e`, with the point's coordinates.
    pub fn gauss_state(&self, e: usize, q: usize) -> (Sym3, PlasticState, [f64; 2]) {
        let coords = self.mesh.element_coords(e);
        let (pt, _) = gauss_square(2)[q];
        let mp = map_point(1, &coords, pt[0], pt[1]);
        (self.stress[e * 4 + q], self.history[e * 4 + q], mp.x)
    }

    fn element_points(&self, e: usize) -> Vec<ElementPoint> {
        let coords = self.mesh.element_coords(e);
        let mut pts = Vec::with_capacity(4);
        let mut vol = 0.0;
        let mut bvol = [[0.0; 2]; 4];
        for (pt, w) in gauss_square(2) {
            let mp = map_point(1, &coords, pt[0], pt[1]);
            let dv = w * mp.det_j * volume_factor(self.analysis, mp.x);
            let mut b = Vec::with_capacity(8);
            for (a, gr) in mp.grad.iter().enumerate() {
                let hoop = if self.analysis == Analysis::Axisymmetric {
                    mp.n[a] / mp.x[0]
                } else {
                    0.0
                };
                b.push([gr[0], 0.0, hoop, gr[1]]);
                b.push([0.0, gr[1], 0.0, gr[0]]);
                bvol[a][0] += (gr[0] + hoop) * dv;
                bvol[a][1] += gr[1] * dv;
            }
            vol += dv;
            pts.push(ElementPoint { bbar: b, dv });
        }
        // B̄ = B − ⅓ m (b_vol) + ⅓ m (b̄_vol), m = [1, 1, 1, 0].
        for p in &mut pts {
            for a in 0..4 {
                for c in 0..2 {
                    let col = &mut p.bbar[2 * a + c];
                    let bv = col[0] + col[1] + col[2];
                    let bbar = bvol[a][c] / vol;
                    for k in 0..3 {
                        col[k] += (bbar - bv) / 3.0;
                    }
                }
            }
        }
        pts
    }

    fn external(&self) -> Vec<f64> {
        let mut f = vec![0.0; self.mesh.n_nodes() * 2];
        for (side, t) in &self.edge_loads {
            for e in self.mesh.side_elements(*side) {
                let coords = self.mesh.element_coords(e);
                for (pt, w) in edge_points(*side, 3) {
                    let mp = map_point(1, &coords, pt[0], pt[1]);
                    let (len, n) = edge_metric(1, &coords, *side, pt[0], pt[1]);
                    let ds = w * len * volume_factor(self.analysis, mp.x);
                    let tv = t(mp.x, n);
                    for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
                        f[2 * node] += mp.n[a] * tv[0] * ds;
                        f[2 * node + 1] += mp.n[a] * tv[1] * ds;
                    }
                }
            }
        }
        f
    }

    /// Internal force, tangent blocks and trial histories at displacement u.
    #[allow(clippy::type_complexity)]
    fn evaluate(&self, u: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>, Vec<PlasticState>, Vec<Sym3>) {
        let ne = self.mesh.elements().len();
        let mut fint = vec![0.0; u.len()];
        let mut kes = Vec::with_capacity(ne);
        let mut hist = Vec::with_capacity(ne * 4);
        let mut stresses = Vec::with_capacity(ne * 4);
        for e in 0..ne {
            let conn = &self.mesh.elements()[e];
            let pts = self.element_points(e);
            let mut ke = vec![0.0; 64];
            for (q, p) in pts.iter().enumerate() {
                let mut eps = [0.0; 4];
                for (a, &node) in conn.iter().enumerate() {
                    for c in 0..2 {
                        let col = p.bbar[2 * a + c];
                        for k in 0..4 {
                            eps[k] += col[k] * u[2 * node + c];
                        }
                    }
                }
                let mut e6 = Sym3::ZERO;
                for k in 0..4 {
                    e6.0[VOIGT[k]] = eps[k];
                }
                let up = self.material.update(&e6, &self.history[e * 4 + q]);
                let sig: [f64; 4] = VOIGT.map(|i| up.stress.0[i]);
                let mut d = [[0.0; 4]; 4];
                for i in 0..4 {
                    for j in 0..4 {
                        d[i][j] = 0.5
                            * (up.tangent.0[VOIGT[i]][VOIGT[j]] + up.tangent.0[VOIGT[j]][VOIGT[i]]);
                    }
                }
                for (a, &node) in conn.iter().enumerate() {
                    for c in 0..2 {
                        let col = p.bbar[2 * a + c];
                        fint[2 * node + c] += (0..4).map(|k| col[k] * sig[k]).sum::<f64>() * p.dv;
                    }
                }
                for i in 0..8 {
                    let bi = p.bbar[i];
                    let db: [f64; 4] = [0, 1, 2, 3].map(|r| (0..4).map(|k| d[r][k] * bi[k]).sum());
                    for j in 0..8 {
                        let bj = p.bbar[j];
                        ke[j * 8 + i] += (0..4).map(|k| bj[k] * db[k]).sum::<f64>() * p.dv;
                    }
                }
                hist.push(up.state);
                stresses.push(up.stress);
            }
            kes.push(ke);
        }
        (fint, kes, hist, stresses)
    }

    /// Advances to load factor `lambda` (displacements λū, tractions λt̄)
    /// with Newton iterations. On failure the converged state is kept.
    pub fn step_to(&mut self, lambda: f64) -> Result<StepReport, PlasticError> {
        let fixed_mask: Vec<bool> = self.fixed.iter().map(|v| v.is_some()).collect();
        let dofs = DofMap::new(self.mesh, 2, &fixed_mask);
        let fext: Vec<f64> = self.external().iter().map(|v| v * lambda).collect();
        // Predictor: linearise about the converged state and carry the
        // prescribed-displacement increment through the tangent, instead of
        // jumping the prescribed nodes alone (which strains a single layer
        // of elements violently and can make the first tangent singular).
        let mut du_fixed = vec![0.0; self.u.len()];
        for (g, v) in self.fixed.iter().enumerate() {
            if let Some(v) = v {
                du_fixed[g] = v * lambda - self.u[g];
            }
        }
        let mut u = self.u.clone();
        {
            let (fint, kes, _, _) = self.evaluate(&u);
            let mut k = dofs.skyline(self.mesh);
            let mut rhs = vec![0.0; dofs.n_eq()];
            for (e, ke) in kes.iter().enumerate() {
                let ed = dofs.element_dofs(self.mesh, e);
                dofs.assemble(&mut k, &mut rhs, &ed, ke, &du_fixed);
            }
            for g in 0..u.len() {
                if let Some(i) = dofs.eq(g) {
                    rhs[i] += fext[g] - fint[g];
                }
            }
            k.factor().map_err(PlasticError::Singular)?;
            k.solve(&mut rhs);
            for g in 0..u.len() {
                match dofs.eq(g) {
                    Some(i) => u[g] += rhs[i],
                    None => u[g] += du_fixed[g],
                }
            }
        }
        let zero = vec![0.0; u.len()];
        let mut last = f64::INFINITY;
        for it in 1..=self.max_iterations {
            let (fint, kes, hist, stresses) = self.evaluate(&u);
            // Residual on free dofs; scale by the larger of the applied
            // load and the support reactions.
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
            let rel = rn.sqrt() / scale.sqrt().max(f64::MIN_POSITIVE);
            last = rel;
            if rel <= self.tolerance {
                self.u = u;
                self.history = hist;
                self.stress = stresses;
                self.lambda = lambda;
                self.fint = fint;
                return Ok(StepReport {
                    lambda,
                    iterations: it,
                    residual: rel,
                });
            }
            let mut k = dofs.skyline(self.mesh);
            let mut dummy = vec![0.0; dofs.n_eq()];
            for (e, ke) in kes.iter().enumerate() {
                let ed = dofs.element_dofs(self.mesh, e);
                dofs.assemble(&mut k, &mut dummy, &ed, ke, &zero);
            }
            k.factor().map_err(PlasticError::Singular)?;
            k.solve(&mut r);
            for g in 0..u.len() {
                if let Some(i) = dofs.eq(g) {
                    u[g] += r[i];
                }
            }
        }
        Err(PlasticError::NoConvergence {
            lambda,
            residual: last,
        })
    }

    /// Sum of reaction forces at the given nodes (N m⁻¹ in plane strain, N
    /// in axisymmetry), at the converged state.
    pub fn reaction(&self, nodes: &[usize]) -> [f64; 2] {
        let fint = &self.fint;
        let fext: Vec<f64> = self.external().iter().map(|v| v * self.lambda).collect();
        let mut r = [0.0; 2];
        for &n in nodes {
            r[0] += fint[2 * n] - fext[2 * n];
            r[1] += fint[2 * n + 1] - fext[2 * n + 1];
        }
        r
    }
}
