//! Linear thermoelastic statics by the displacement finite-element method.
//!
//! Solves the small-strain equilibrium problem
//!
//! ```text
//! ∇·σ + b = 0  in Ω,   σ = C : (ε − α ΔT I),   ε = ½(∇u + ∇uᵀ),
//! u = ū on Γ_u,   σ·n = t̄ on Γ_t
//! ```
//!
//! for an isotropic solid in plane strain, plane stress or axisymmetry, by
//! the Bubnov–Galerkin method on isoparametric Q4/Q9 elements (Hughes 2000,
//! ch. 2–3; Zienkiewicz, Taylor & Zhu 2013, ch. 6). Thermal strain:
//! Duhamel–Neumann law (Boley & Weiner, *Theory of Thermal Stresses*,
//! Wiley 1960, §1.12).
//!
//! Stress and strain are carried as four components [11, 22, 33, 12] where
//! 1, 2 are the in-plane axes (x, y, or r, z) and 3 is the out-of-plane
//! direction (z in plane problems, the hoop direction θ in axisymmetry);
//! shear strain is the engineering value γ₁₂.
//!
//! Kernel units: coordinates m, displacements m, stresses Pa, ΔT K, α K⁻¹,
//! forces N. Plane problems are per metre of thickness (forces in N m⁻¹,
//! energies in J m⁻¹); axisymmetric problems are for the full 2π ring (N, J).

use super::dofs::DofMap;
use super::mesh::{edge_metric, edge_points, Mesh, Side};
use super::shape::{gauss_square, map_point, MappedPoint};
use super::skyline::NotPositiveDefinite;
use crate::elastic::Isotropic;
use std::f64::consts::PI;

/// Two-dimensional reduction of the 3-D problem.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Analysis {
    /// ε₃₃ = ε₁₃ = ε₂₃ = 0: long bodies constrained along z.
    PlaneStrain,
    /// σ₃₃ = σ₁₃ = σ₂₃ = 0: thin plates loaded in their plane.
    PlaneStress,
    /// Bodies of revolution under axisymmetric load; coordinates (r, z),
    /// with r = x ≥ 0.
    Axisymmetric,
}

/// Isotropic thermoelastic material for the finite-element models.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermoelasticMaterial {
    /// Elastic moduli.
    pub elastic: Isotropic,
    /// Linear thermal expansion coefficient α, K⁻¹.
    pub alpha: f64,
    /// Mass density ρ, kg m⁻³.
    pub density: f64,
}

impl ThermoelasticMaterial {
    /// Constitutive matrix D (4 × 4 on [11, 22, 33, 12]) and thermal stress
    /// vector β (Pa K⁻¹) so that σ = D ε − β ΔT.
    pub fn d_beta(&self, analysis: Analysis) -> ([[f64; 4]; 4], [f64; 4]) {
        let (lam, mu) = (self.elastic.lambda(), self.elastic.g());
        let (e, nu) = (self.elastic.e(), self.elastic.nu());
        match analysis {
            Analysis::PlaneStrain | Analysis::Axisymmetric => {
                let a = lam + 2.0 * mu;
                let b3 = 3.0 * self.elastic.k() * self.alpha;
                (
                    [
                        [a, lam, lam, 0.0],
                        [lam, a, lam, 0.0],
                        [lam, lam, a, 0.0],
                        [0.0, 0.0, 0.0, mu],
                    ],
                    [b3, b3, b3, 0.0],
                )
            }
            Analysis::PlaneStress => {
                let c = e / (1.0 - nu * nu);
                let bt = e * self.alpha / (1.0 - nu);
                (
                    [
                        [c, c * nu, 0.0, 0.0],
                        [c * nu, c, 0.0, 0.0],
                        [0.0, 0.0, 0.0, 0.0],
                        [0.0, 0.0, 0.0, mu],
                    ],
                    [bt, bt, 0.0, 0.0],
                )
            }
        }
    }
}

/// Strain-displacement rows at a mapped point: B (4 × 2n, row-major).
pub(crate) fn b_matrix(analysis: Analysis, mp: &MappedPoint) -> Vec<[f64; 4]> {
    // Returned as one [f64; 4] column-pair per dof: entry k of dof (a, c)
    // is B[k][2a + c].
    let mut cols = Vec::with_capacity(2 * mp.n.len());
    let r = mp.x[0];
    for (a, g) in mp.grad.iter().enumerate() {
        let hoop = if analysis == Analysis::Axisymmetric {
            mp.n[a] / r
        } else {
            0.0
        };
        cols.push([g[0], 0.0, hoop, g[1]]);
        cols.push([0.0, g[1], 0.0, g[0]]);
    }
    cols
}

/// Volume weight: 1 m thickness for plane problems, 2πr for axisymmetry.
pub(crate) fn volume_factor(analysis: Analysis, x: [f64; 2]) -> f64 {
    match analysis {
        Analysis::Axisymmetric => 2.0 * PI * x[0],
        _ => 1.0,
    }
}

type VecField = Box<dyn Fn([f64; 2]) -> [f64; 2]>;
type EdgeLoad = Box<dyn Fn([f64; 2], [f64; 2]) -> [f64; 2]>;

/// A linear thermoelastic boundary-value problem on a mesh.
pub struct ElasticProblem<'m> {
    mesh: &'m Mesh,
    analysis: Analysis,
    material: ThermoelasticMaterial,
    fixed: Vec<Option<f64>>,
    nodal_forces: Vec<f64>,
    edge_loads: Vec<(Side, EdgeLoad)>,
    body: Option<VecField>,
    delta_t: Option<Vec<f64>>,
}

impl<'m> ElasticProblem<'m> {
    /// New problem with no loads and no supports.
    pub fn new(mesh: &'m Mesh, analysis: Analysis, material: ThermoelasticMaterial) -> Self {
        let n = mesh.n_nodes() * 2;
        Self {
            mesh,
            analysis,
            material,
            fixed: vec![None; n],
            nodal_forces: vec![0.0; n],
            edge_loads: Vec::new(),
            body: None,
            delta_t: None,
        }
    }

    /// The mesh.
    pub fn mesh(&self) -> &Mesh {
        self.mesh
    }
    /// The analysis type.
    pub fn analysis(&self) -> Analysis {
        self.analysis
    }
    /// The material.
    pub fn material(&self) -> &ThermoelasticMaterial {
        &self.material
    }

    /// Prescribes displacement component `comp` (0 or 1) of `node`.
    pub fn fix(&mut self, node: usize, comp: usize, value: f64) {
        self.fixed[node * 2 + comp] = Some(value);
    }

    /// Removes a displacement prescription.
    pub fn release(&mut self, node: usize, comp: usize) {
        self.fixed[node * 2 + comp] = None;
    }

    /// Whether a component is prescribed.
    pub fn is_fixed(&self, node: usize, comp: usize) -> bool {
        self.fixed[node * 2 + comp].is_some()
    }

    /// Prescribes component `comp` on every node of a side to `f(x)`.
    pub fn fix_side(&mut self, side: Side, comp: usize, f: impl Fn([f64; 2]) -> f64) {
        for n in self.mesh.side_nodes(side) {
            let x = self.mesh.nodes()[n];
            self.fix(n, comp, f(x));
        }
    }

    /// Prescribes both components on a side from a displacement field.
    pub fn fix_side_field(&mut self, side: Side, u: impl Fn([f64; 2]) -> [f64; 2]) {
        for n in self.mesh.side_nodes(side) {
            let v = u(self.mesh.nodes()[n]);
            self.fix(n, 0, v[0]);
            self.fix(n, 1, v[1]);
        }
    }

    /// Adds a concentrated force at a node (N m⁻¹ in plane problems, total
    /// ring force in N in axisymmetry).
    pub fn add_nodal_force(&mut self, node: usize, f: [f64; 2]) {
        self.nodal_forces[node * 2] += f[0];
        self.nodal_forces[node * 2 + 1] += f[1];
    }

    /// Applies a surface traction t(x, n) (Pa) on a side; n is the outward
    /// unit normal.
    pub fn traction(&mut self, side: Side, t: impl Fn([f64; 2], [f64; 2]) -> [f64; 2] + 'static) {
        self.edge_loads.push((side, Box::new(t)));
    }

    /// Applies a uniform normal pressure p (Pa, positive compressive) on a
    /// side: t = −p n.
    pub fn pressure(&mut self, side: Side, p: f64) {
        self.traction(side, move |_, n| [-p * n[0], -p * n[1]]);
    }

    /// Applies a body force density b(x), N m⁻³.
    pub fn body_force(&mut self, b: impl Fn([f64; 2]) -> [f64; 2] + 'static) {
        self.body = Some(Box::new(b));
    }

    /// Sets a nodal temperature change ΔT = T − T_ref (K) from the
    /// stress-free reference state.
    pub fn set_temperature_change(&mut self, dt: Vec<f64>) {
        assert_eq!(dt.len(), self.mesh.n_nodes());
        self.delta_t = Some(dt);
    }

    fn element_delta_t(&self, e: usize, n: &[f64]) -> f64 {
        match &self.delta_t {
            None => 0.0,
            Some(dt) => self.mesh.elements()[e]
                .iter()
                .zip(n)
                .map(|(&node, ni)| ni * dt[node])
                .sum(),
        }
    }

    /// Element stiffness matrix (row-major, 2n × 2n) and element load
    /// vector from body force and thermal strain.
    pub(crate) fn element_matrices(&self, e: usize) -> (Vec<f64>, Vec<f64>) {
        let p = self.mesh.order();
        let coords = self.mesh.element_coords(e);
        let m = 2 * coords.len();
        let (d, beta) = self.material.d_beta(self.analysis);
        let mut ke = vec![0.0; m * m];
        let mut fe = vec![0.0; m];
        for (pt, w) in gauss_square(p + 1) {
            let mp = map_point(p, &coords, pt[0], pt[1]);
            let dv = w * mp.det_j * volume_factor(self.analysis, mp.x);
            let b = b_matrix(self.analysis, &mp);
            let db: Vec<[f64; 4]> = b
                .iter()
                .map(|col| {
                    let mut o = [0.0; 4];
                    for r in 0..4 {
                        o[r] = (0..4).map(|k| d[r][k] * col[k]).sum();
                    }
                    o
                })
                .collect();
            for i in 0..m {
                for j in i..m {
                    let v: f64 = (0..4).map(|k| b[i][k] * db[j][k]).sum::<f64>() * dv;
                    ke[i * m + j] += v;
                    if j != i {
                        ke[j * m + i] += v;
                    }
                }
            }
            let dt = self.element_delta_t(e, &mp.n);
            if dt != 0.0 {
                for i in 0..m {
                    fe[i] += (0..4).map(|k| b[i][k] * beta[k]).sum::<f64>() * dt * dv;
                }
            }
            if let Some(bf) = &self.body {
                let f = bf(mp.x);
                for (a, na) in mp.n.iter().enumerate() {
                    fe[2 * a] += na * f[0] * dv;
                    fe[2 * a + 1] += na * f[1] * dv;
                }
            }
        }
        (ke, fe)
    }

    /// Prescribed displacement values by global dof (None = free).
    pub fn fixed_values(&self) -> Vec<Option<f64>> {
        self.fixed.clone()
    }

    /// Consistent external load vector (tractions and nodal forces) by
    /// global dof.
    pub fn external_load_vector(&self) -> Vec<f64> {
        self.external_loads()
    }

    /// Consistent external load vector from tractions and nodal forces.
    fn external_loads(&self) -> Vec<f64> {
        let p = self.mesh.order();
        let mut f = self.nodal_forces.clone();
        for (side, t) in &self.edge_loads {
            for e in self.mesh.side_elements(*side) {
                let coords = self.mesh.element_coords(e);
                for (pt, w) in edge_points(*side, p + 2) {
                    let mp = map_point(p, &coords, pt[0], pt[1]);
                    let (len, n) = edge_metric(p, &coords, *side, pt[0], pt[1]);
                    let ds = w * len * volume_factor(self.analysis, mp.x);
                    let tv = t(mp.x, n);
                    for (a, &node) in self.mesh.elements()[e].iter().enumerate() {
                        f[node * 2] += mp.n[a] * tv[0] * ds;
                        f[node * 2 + 1] += mp.n[a] * tv[1] * ds;
                    }
                }
            }
        }
        f
    }

    /// Assembles and solves the reduced system K u = f.
    pub fn solve(&self) -> Result<ElasticSolution, NotPositiveDefinite> {
        let mesh = self.mesh;
        let fixed: Vec<bool> = self.fixed.iter().map(|v| v.is_some()).collect();
        let dofs = DofMap::new(mesh, 2, &fixed);
        let u_fixed: Vec<f64> = self.fixed.iter().map(|v| v.unwrap_or(0.0)).collect();
        let mut k = dofs.skyline(mesh);
        let mut rhs = vec![0.0; dofs.n_eq()];
        let f_ext = self.external_loads();
        let mut f_body = vec![0.0; mesh.n_nodes() * 2];
        for e in 0..mesh.elements().len() {
            let (ke, fe) = self.element_matrices(e);
            let ed = dofs.element_dofs(mesh, e);
            dofs.assemble(&mut k, &mut rhs, &ed, &ke, &u_fixed);
            for (a, &g) in ed.iter().enumerate() {
                f_body[g] += fe[a];
            }
        }
        for g in 0..f_ext.len() {
            if let Some(i) = dofs.eq(g) {
                rhs[i] += f_ext[g] + f_body[g];
            }
        }
        k.factor()?;
        k.solve(&mut rhs);
        let mut u = vec![[0.0; 2]; mesh.n_nodes()];
        for (n, un) in u.iter_mut().enumerate() {
            for c in 0..2 {
                let g = n * 2 + c;
                un[c] = match dofs.eq(g) {
                    Some(i) => rhs[i],
                    None => u_fixed[g],
                };
            }
        }
        // Reactions: R = f_int − f_ext − f_body at every dof (zero to
        // round-off at free dofs).
        let mut f_int = vec![0.0; mesh.n_nodes() * 2];
        for e in 0..mesh.elements().len() {
            let (ke, fe) = self.element_matrices(e);
            let ed = dofs.element_dofs(mesh, e);
            let m = ed.len();
            for a in 0..m {
                let s: f64 = (0..m)
                    .map(|b| ke[a * m + b] * u[ed[b] / 2][ed[b] % 2])
                    .sum();
                f_int[ed[a]] += s - fe[a];
            }
        }
        let reactions = (0..mesh.n_nodes())
            .map(|n| {
                [
                    f_int[2 * n] - f_ext[2 * n],
                    f_int[2 * n + 1] - f_ext[2 * n + 1],
                ]
            })
            .collect();
        Ok(ElasticSolution {
            u,
            reactions,
            analysis: self.analysis,
            material: self.material,
            delta_t: self.delta_t.clone(),
        })
    }
}

/// Displacement solution of an [`ElasticProblem`].
#[derive(Debug, Clone)]
pub struct ElasticSolution {
    /// Nodal displacements, m.
    pub u: Vec<[f64; 2]>,
    /// Nodal reaction forces at prescribed dofs (N m⁻¹ or N); ≈ 0 elsewhere.
    pub reactions: Vec<[f64; 2]>,
    analysis: Analysis,
    material: ThermoelasticMaterial,
    delta_t: Option<Vec<f64>>,
}

/// Errors of a solution against an exact one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ErrorNorms {
    /// ‖u − u_h‖_L2.
    pub l2_displacement: f64,
    /// ‖u‖_L2 of the exact solution.
    pub l2_exact: f64,
    /// Energy norm of the error, (∫ (σ − σ_h) : (ε − ε_h) dV)^½.
    pub energy: f64,
    /// Energy norm of the exact solution.
    pub energy_exact: f64,
}

impl ElasticSolution {
    /// Strain [ε11, ε22, ε33, γ12] and stress [σ11, σ22, σ33, σ12] at local
    /// point (ξ, η) of element `e`, plus the physical point.
    pub fn strain_stress_at(
        &self,
        mesh: &Mesh,
        e: usize,
        xi: f64,
        eta: f64,
    ) -> ([f64; 4], [f64; 4], [f64; 2]) {
        let p = mesh.order();
        let coords = mesh.element_coords(e);
        let mp = map_point(p, &coords, xi, eta);
        let b = b_matrix(self.analysis, &mp);
        let mut eps = [0.0; 4];
        for (a, &node) in mesh.elements()[e].iter().enumerate() {
            for c in 0..2 {
                let col = b[2 * a + c];
                for k in 0..4 {
                    eps[k] += col[k] * self.u[node][c];
                }
            }
        }
        let (d, beta) = self.material.d_beta(self.analysis);
        let dt = match &self.delta_t {
            None => 0.0,
            Some(t) => mesh.elements()[e]
                .iter()
                .zip(&mp.n)
                .map(|(&n, ni)| ni * t[n])
                .sum(),
        };
        let mut sig = [0.0; 4];
        for r in 0..4 {
            sig[r] = (0..4).map(|k| d[r][k] * eps[k]).sum::<f64>() - beta[r] * dt;
        }
        if self.analysis == Analysis::PlaneStress {
            // Out-of-plane strain from σ33 = 0.
            let nu = self.material.elastic.nu();
            eps[2] = -nu / (1.0 - nu) * (eps[0] + eps[1])
                + (1.0 + nu) / (1.0 - nu) * self.material.alpha * dt;
        }
        (eps, sig, mp.x)
    }

    /// Displacement at local point (ξ, η) of element `e`.
    pub fn displacement_at(&self, mesh: &Mesh, e: usize, xi: f64, eta: f64) -> [f64; 2] {
        let (n, _) = super::shape::quad_shape(mesh.order(), xi, eta);
        let mut u = [0.0; 2];
        for (a, &node) in mesh.elements()[e].iter().enumerate() {
            u[0] += n[a] * self.u[node][0];
            u[1] += n[a] * self.u[node][1];
        }
        u
    }

    /// Strain energy U = ½ ∫ σ : ε dV (J m⁻¹ in plane problems, J in
    /// axisymmetry). Meaningful for purely mechanical loading (ΔT = 0).
    pub fn strain_energy(&self, mesh: &Mesh) -> f64 {
        let p = mesh.order();
        let mut u = 0.0;
        for e in 0..mesh.elements().len() {
            let coords = mesh.element_coords(e);
            for (pt, w) in gauss_square(p + 1) {
                let mp = map_point(p, &coords, pt[0], pt[1]);
                let (eps, sig, x) = self.strain_stress_at(mesh, e, pt[0], pt[1]);
                let dv = w * mp.det_j * volume_factor(self.analysis, x);
                u += 0.5 * (0..4).map(|k| sig[k] * eps[k]).sum::<f64>() * dv;
            }
        }
        u
    }

    /// L2 and energy-norm errors against an exact displacement field and
    /// its exact stress [σ11, σ22, σ33, σ12], integrated with a (p+3)-point
    /// Gauss rule per direction.
    pub fn error_norms(
        &self,
        mesh: &Mesh,
        exact_u: impl Fn([f64; 2]) -> [f64; 2],
        exact_stress: impl Fn([f64; 2]) -> [f64; 4],
    ) -> ErrorNorms {
        let p = mesh.order();
        let (d, _) = self.material.d_beta(self.analysis);
        // Compliance on the active components for the energy norm.
        let comp = compliance_4(self.analysis, &d);
        let mut l2 = 0.0;
        let mut l2x = 0.0;
        let mut en = 0.0;
        let mut enx = 0.0;
        for e in 0..mesh.elements().len() {
            let coords = mesh.element_coords(e);
            for (pt, w) in gauss_square((p + 3).min(5)) {
                let mp = map_point(p, &coords, pt[0], pt[1]);
                let dv = w * mp.det_j * volume_factor(self.analysis, mp.x);
                let uh = self.displacement_at(mesh, e, pt[0], pt[1]);
                let ux = exact_u(mp.x);
                l2 += ((uh[0] - ux[0]).powi(2) + (uh[1] - ux[1]).powi(2)) * dv;
                l2x += (ux[0] * ux[0] + ux[1] * ux[1]) * dv;
                let (_, sh, _) = self.strain_stress_at(mesh, e, pt[0], pt[1]);
                let sx = exact_stress(mp.x);
                let ds: Vec<f64> = (0..4).map(|k| sx[k] - sh[k]).collect();
                for i in 0..4 {
                    for j in 0..4 {
                        en += ds[i] * comp[i][j] * ds[j] * dv;
                        enx += sx[i] * comp[i][j] * sx[j] * dv;
                    }
                }
            }
        }
        ErrorNorms {
            l2_displacement: l2.sqrt(),
            l2_exact: l2x.sqrt(),
            energy: en.sqrt(),
            energy_exact: enx.sqrt(),
        }
    }
}

/// Inverse of D restricted to its non-zero block (σ33 row is empty in plane
/// stress).
fn compliance_4(analysis: Analysis, d: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let idx: Vec<usize> = if analysis == Analysis::PlaneStress {
        vec![0, 1, 3]
    } else {
        vec![0, 1, 2, 3]
    };
    let n = idx.len();
    let mut a = vec![vec![0.0; 2 * n]; n];
    for (r, &i) in idx.iter().enumerate() {
        for (c, &j) in idx.iter().enumerate() {
            a[r][c] = d[i][j];
        }
        a[r][n + r] = 1.0;
    }
    for col in 0..n {
        let piv = (col..n)
            .max_by(|&p, &q| a[p][col].abs().total_cmp(&a[q][col].abs()))
            .unwrap();
        a.swap(col, piv);
        let dv = a[col][col];
        for v in a[col].iter_mut() {
            *v /= dv;
        }
        for r in 0..n {
            if r != col {
                let f = a[r][col];
                let row = a[col].clone();
                for (x, y) in a[r].iter_mut().zip(row) {
                    *x -= f * y;
                }
            }
        }
    }
    let mut out = [[0.0; 4]; 4];
    for (r, &i) in idx.iter().enumerate() {
        for (c, &j) in idx.iter().enumerate() {
            out[i][j] = a[r][n + c];
        }
    }
    out
}
