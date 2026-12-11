//! Heat conduction in solids by finite elements.
//!
//! Fourier's law q = −k ∇T with energy conservation gives
//!
//! ```text
//! ρ c_p ∂T/∂t = ∇·(k ∇T) + s   in Ω
//! T = T̄ on Γ_T,   −k ∂T/∂n = −q̄ (inward flux q̄) on Γ_q,
//! −k ∂T/∂n = h (T − T_∞) on Γ_h (Newton cooling)
//! ```
//!
//! (Carslaw & Jaeger, *Conduction of Heat in Solids*, 2nd ed., OUP 1959,
//! §§1.1–1.9), discretised by Galerkin Q4/Q9 elements with a consistent
//! capacity matrix and the θ-method in time (θ = ½ Crank–Nicolson, second
//! order and A-stable; θ = 1 backward Euler, first order and L-stable;
//! Hughes 2000, §8.2). For constant k and ρc_p the conduction matrix has
//! zero row sums, so an insulated body conserves ∫ρc_pT dV to round-off.
//!
//! Kernel units: T in K, k in W m⁻¹ K⁻¹, ρ in kg m⁻³, c_p in J kg⁻¹ K⁻¹,
//! q̄ in W m⁻², h in W m⁻² K⁻¹, s in W m⁻³, t in s.

use super::dofs::DofMap;
use super::elasticity::{volume_factor, Analysis};
use super::mesh::{edge_metric, edge_points, Mesh, Side};
use super::shape::{gauss_square, map_point};
use super::skyline::{NotPositiveDefinite, Skyline};

/// Isotropic, temperature-independent thermal properties.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalMaterial {
    /// Thermal conductivity k, W m⁻¹ K⁻¹.
    pub conductivity: f64,
    /// Density ρ, kg m⁻³.
    pub density: f64,
    /// Specific heat capacity c_p, J kg⁻¹ K⁻¹.
    pub specific_heat: f64,
}

impl ThermalMaterial {
    /// Thermal diffusivity κ = k/(ρ c_p), m² s⁻¹.
    pub fn diffusivity(&self) -> f64 {
        self.conductivity / (self.density * self.specific_heat)
    }
}

type Field = Box<dyn Fn([f64; 2]) -> f64>;

/// A heat-conduction problem on a mesh. Plane problems are per metre of
/// thickness; axisymmetric ones are for the full ring.
pub struct HeatProblem<'m> {
    mesh: &'m Mesh,
    geometry: Analysis,
    material: ThermalMaterial,
    fixed: Vec<Option<f64>>,
    fluxes: Vec<(Side, Field)>,
    convection: Vec<(Side, f64, f64)>,
    source: Option<Field>,
}

/// Element matrices: conduction K_e, capacity C_e and load f_e.
struct ElementSet {
    k: Vec<Vec<f64>>,
    c: Vec<Vec<f64>>,
    f: Vec<f64>,
}

impl<'m> HeatProblem<'m> {
    /// New problem; `geometry` selects plane (either plane variant) or
    /// axisymmetric integration.
    pub fn new(mesh: &'m Mesh, geometry: Analysis, material: ThermalMaterial) -> Self {
        Self {
            mesh,
            geometry,
            material,
            fixed: vec![None; mesh.n_nodes()],
            fluxes: Vec::new(),
            convection: Vec::new(),
            source: None,
        }
    }

    /// Prescribes the temperature on a side.
    pub fn fix_side(&mut self, side: Side, t: impl Fn([f64; 2]) -> f64) {
        for n in self.mesh.side_nodes(side) {
            self.fixed[n] = Some(t(self.mesh.nodes()[n]));
        }
    }

    /// Inward heat flux q̄(x) (W m⁻²) through a side.
    pub fn flux(&mut self, side: Side, q: impl Fn([f64; 2]) -> f64 + 'static) {
        self.fluxes.push((side, Box::new(q)));
    }

    /// Newton cooling on a side: outward flux h (T − T_∞).
    pub fn convection(&mut self, side: Side, h: f64, t_inf: f64) {
        self.convection.push((side, h, t_inf));
    }

    /// Volumetric heat source s(x), W m⁻³.
    pub fn source(&mut self, s: impl Fn([f64; 2]) -> f64 + 'static) {
        self.source = Some(Box::new(s));
    }

    fn element_set(&self) -> ElementSet {
        let mesh = self.mesh;
        let p = mesh.order();
        let m = &self.material;
        let ne = mesh.elements().len();
        let mut k = Vec::with_capacity(ne);
        let mut c = Vec::with_capacity(ne);
        let mut f = vec![0.0; mesh.n_nodes()];
        for e in 0..ne {
            let coords = mesh.element_coords(e);
            let nn = coords.len();
            let mut ke = vec![0.0; nn * nn];
            let mut ce = vec![0.0; nn * nn];
            for (pt, w) in gauss_square(p + 1) {
                let mp = map_point(p, &coords, pt[0], pt[1]);
                let dv = w * mp.det_j * volume_factor(self.geometry, mp.x);
                for a in 0..nn {
                    for b in 0..nn {
                        let g = mp.grad[a][0] * mp.grad[b][0] + mp.grad[a][1] * mp.grad[b][1];
                        ke[a * nn + b] += m.conductivity * g * dv;
                        ce[a * nn + b] += m.density * m.specific_heat * mp.n[a] * mp.n[b] * dv;
                    }
                }
                if let Some(s) = &self.source {
                    let sv = s(mp.x);
                    for (a, &node) in mesh.elements()[e].iter().enumerate() {
                        f[node] += mp.n[a] * sv * dv;
                    }
                }
            }
            k.push(ke);
            c.push(ce);
        }
        // Boundary terms.
        for (side, q) in &self.fluxes {
            for e in mesh.side_elements(*side) {
                let conn = &mesh.elements()[e];
                edge_integrate(mesh, self.geometry, *side, e, |n, ds, x| {
                    let qv = q(x);
                    for (a, &node) in conn.iter().enumerate() {
                        f[node] += n[a] * qv * ds;
                    }
                });
            }
        }
        for &(side, h, t_inf) in &self.convection {
            for e in mesh.side_elements(side) {
                let conn = &mesh.elements()[e];
                let nn = conn.len();
                let ke = &mut k[e];
                edge_integrate(mesh, self.geometry, side, e, |n, ds, _| {
                    for a in 0..nn {
                        f[conn[a]] += n[a] * h * t_inf * ds;
                        for b in 0..nn {
                            ke[a * nn + b] += h * n[a] * n[b] * ds;
                        }
                    }
                });
            }
        }
        ElementSet { k, c, f }
    }

    fn dofs(&self) -> (DofMap, Vec<f64>) {
        let fixed: Vec<bool> = self.fixed.iter().map(|v| v.is_some()).collect();
        (
            DofMap::new(self.mesh, 1, &fixed),
            self.fixed.iter().map(|v| v.unwrap_or(0.0)).collect(),
        )
    }

    /// Steady-state temperature field K T = f.
    pub fn steady(&self) -> Result<Vec<f64>, NotPositiveDefinite> {
        let set = self.element_set();
        let (dofs, t_fixed) = self.dofs();
        let mut a = dofs.skyline(self.mesh);
        let mut rhs = vec![0.0; dofs.n_eq()];
        for e in 0..self.mesh.elements().len() {
            let ed = dofs.element_dofs(self.mesh, e);
            dofs.assemble(&mut a, &mut rhs, &ed, &set.k[e], &t_fixed);
        }
        for (g, fv) in set.f.iter().enumerate() {
            if let Some(i) = dofs.eq(g) {
                rhs[i] += fv;
            }
        }
        a.factor()?;
        a.solve(&mut rhs);
        Ok(expand(&dofs, &rhs, &t_fixed))
    }

    /// Prepares a transient θ-method integrator with time step `dt` (s)
    /// from initial field `t0`. Prescribed nodes take their prescribed
    /// values.
    pub fn transient(
        &self,
        t0: Vec<f64>,
        dt: f64,
        theta: f64,
    ) -> Result<Transient, NotPositiveDefinite> {
        assert!(
            (0.5..=1.0).contains(&theta),
            "θ must be in [½, 1] for unconditional stability"
        );
        let set = self.element_set();
        let (dofs, t_fixed) = self.dofs();
        let mut a = dofs.skyline(self.mesh);
        let mut rhs_fixed = vec![0.0; dofs.n_eq()];
        let ne = self.mesh.elements().len();
        let mut conn = Vec::with_capacity(ne);
        for e in 0..ne {
            let ed = dofs.element_dofs(self.mesh, e);
            let ae: Vec<f64> = set.c[e]
                .iter()
                .zip(&set.k[e])
                .map(|(c, k)| c + theta * dt * k)
                .collect();
            dofs.assemble(&mut a, &mut rhs_fixed, &ed, &ae, &t_fixed);
            conn.push(ed);
        }
        a.factor()?;
        let mut t = t0;
        for (g, v) in self.fixed.iter().enumerate() {
            if let Some(v) = v {
                t[g] = *v;
            }
        }
        Ok(Transient {
            a,
            dofs,
            conn,
            k: set.k,
            c: set.c,
            f: set.f,
            rhs_fixed,
            t_fixed,
            t,
            time: 0.0,
            dt,
            theta,
        })
    }

    /// Thermal energy ∫ ρ c_p T dV of a nodal field (J m⁻¹ or J), using
    /// the consistent capacity matrix.
    pub fn heat_content(&self, t: &[f64]) -> f64 {
        let set = self.element_set();
        let mut sum = 0.0;
        for (e, conn) in self.mesh.elements().iter().enumerate() {
            let nn = conn.len();
            for a in 0..nn {
                for b in 0..nn {
                    sum += set.c[e][a * nn + b] * t[conn[b]];
                }
            }
        }
        sum
    }
}

/// Integrates over the `side` edge of element `e`: calls `f(N, ds, x)` at
/// each Gauss point.
fn edge_integrate(
    mesh: &Mesh,
    geometry: Analysis,
    side: Side,
    e: usize,
    mut f: impl FnMut(&[f64], f64, [f64; 2]),
) {
    let p = mesh.order();
    let coords = mesh.element_coords(e);
    for (pt, w) in edge_points(side, p + 2) {
        let mp = map_point(p, &coords, pt[0], pt[1]);
        let (len, _) = edge_metric(p, &coords, side, pt[0], pt[1]);
        f(&mp.n, w * len * volume_factor(geometry, mp.x), mp.x);
    }
}

fn expand(dofs: &DofMap, x: &[f64], fixed: &[f64]) -> Vec<f64> {
    (0..fixed.len())
        .map(|g| match dofs.eq(g) {
            Some(i) => x[i],
            None => fixed[g],
        })
        .collect()
}

/// θ-method time integrator for [`HeatProblem`]:
/// (C + θΔtK) Tⁿ⁺¹ = (C − (1−θ)ΔtK) Tⁿ + Δt f.
pub struct Transient {
    a: Skyline,
    dofs: DofMap,
    conn: Vec<Vec<usize>>,
    k: Vec<Vec<f64>>,
    c: Vec<Vec<f64>>,
    f: Vec<f64>,
    rhs_fixed: Vec<f64>,
    t_fixed: Vec<f64>,
    t: Vec<f64>,
    time: f64,
    dt: f64,
    theta: f64,
}

impl Transient {
    /// Advances one step.
    pub fn step(&mut self) {
        let mut b = vec![0.0; self.t.len()];
        let w = (1.0 - self.theta) * self.dt;
        for (e, ed) in self.conn.iter().enumerate() {
            let nn = ed.len();
            for a in 0..nn {
                let mut s = 0.0;
                for c in 0..nn {
                    s += (self.c[e][a * nn + c] - w * self.k[e][a * nn + c]) * self.t[ed[c]];
                }
                b[ed[a]] += s;
            }
        }
        let mut rhs = self.rhs_fixed.clone();
        for g in 0..b.len() {
            if let Some(i) = self.dofs.eq(g) {
                rhs[i] += b[g] + self.dt * self.f[g];
            }
        }
        self.a.solve(&mut rhs);
        self.t = expand(&self.dofs, &rhs, &self.t_fixed);
        self.time += self.dt;
    }

    /// Current nodal temperatures, K.
    pub fn temperature(&self) -> &[f64] {
        &self.t
    }

    /// Current time, s.
    pub fn time(&self) -> f64 {
        self.time
    }
}
