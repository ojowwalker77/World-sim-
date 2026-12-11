//! Rate-independent small-strain elastoplasticity: von Mises (J2),
//! Drucker–Prager and Mohr–Coulomb materials with implicit (backward-Euler)
//! return mapping and their consistent tangent operators.
//!
//! Additive split ε = εᵉ + εᵖ, isotropic linear elasticity σ = C : εᵉ,
//! yield function f(σ, q) ≤ 0, flow rule ε̇ᵖ = γ̇ ∂g/∂σ, Kuhn–Tucker
//! conditions γ̇ ≥ 0, f ≤ 0, γ̇ f = 0 (Simo & Hughes, *Computational
//! Inelasticity*, Springer 1998, ch. 1–3; de Souza Neto, Perić & Owen,
//! *Computational Methods for Plasticity*, Wiley 2008, ch. 6–8). The
//! backward-Euler return map is first-order accurate in the strain increment
//! and unconditionally stable; for J2 with linear hardening it is exact
//! along radial (proportional deviatoric) paths.
//!
//! Sign convention: tension positive; p = tr σ / 3 (so compression has
//! p < 0). Strains are Voigt engineering strains (see [`crate::tensor`]).
//! Kernel units: stresses and moduli in Pa, strains dimensionless.

use crate::elastic::Isotropic;
use crate::tensor::{Sym3, Voigt6};

/// History (internal) variables at one material point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlasticState {
    /// Plastic strain εᵖ (engineering Voigt form).
    pub plastic_strain: Sym3,
    /// Accumulated equivalent plastic strain ε̄ᵖ (hardening variable).
    pub eq_plastic_strain: f64,
    /// Back stress (kinematic hardening), stress-like.
    pub back_stress: Sym3,
}

impl Default for PlasticState {
    fn default() -> Self {
        Self {
            plastic_strain: Sym3::ZERO,
            eq_plastic_strain: 0.0,
            back_stress: Sym3::ZERO,
        }
    }
}

/// Result of a constitutive update.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Update {
    /// Stress σ_{n+1}.
    pub stress: Sym3,
    /// Updated history.
    pub state: PlasticState,
    /// Consistent (algorithmic) tangent dσ_{n+1}/dε_{n+1}.
    pub tangent: Voigt6,
    /// Whether the step was plastic.
    pub plastic: bool,
}

/// A strain-driven, rate-independent constitutive model.
pub trait Constitutive: Sync {
    /// Stress, history and consistent tangent at total strain `strain`,
    /// given the converged history `state` of the previous step.
    fn update(&self, strain: &Sym3, state: &PlasticState) -> Update;
    /// Elastic moduli.
    fn elastic(&self) -> Isotropic;
    /// Yield function value at a stress and history (≤ 0 is admissible),
    /// in Pa.
    fn yield_function(&self, stress: &Sym3, state: &PlasticState) -> f64;
}

/// Linear elastic material as a [`Constitutive`] model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearElastic(pub Isotropic);

impl Constitutive for LinearElastic {
    fn update(&self, strain: &Sym3, state: &PlasticState) -> Update {
        Update {
            stress: self.0.stress(strain),
            state: *state,
            tangent: self.0.stiffness(),
            plastic: false,
        }
    }
    fn elastic(&self) -> Isotropic {
        self.0
    }
    fn yield_function(&self, _: &Sym3, _: &PlasticState) -> f64 {
        f64::NEG_INFINITY
    }
}

/// Unit deviatoric projector P = I_sym − ⅓ 1⊗1 in Voigt form acting on
/// engineering strain (shear diagonal ½).
fn dev_projector() -> Voigt6 {
    let mut p = Voigt6::ZERO;
    for i in 0..3 {
        for j in 0..3 {
            p.0[i][j] = if i == j { 2.0 / 3.0 } else { -1.0 / 3.0 };
        }
        p.0[i + 3][i + 3] = 0.5;
    }
    p
}

/// Elastic engineering strain C⁻¹σ of an isotropic solid.
fn elastic_strain(el: &Isotropic, s: &Sym3) -> Sym3 {
    let p = s.mean();
    s.deviator()
        .scale(1.0 / (2.0 * el.g()))
        .add_scaled(&Sym3::IDENTITY, p / (3.0 * el.k()))
        .to_engineering_strain()
}

/// Norm of a stress-like symmetric tensor, ‖a‖ = √(a : a).
fn norm(a: &Sym3) -> f64 {
    a.ddot(a).sqrt()
}

/// Von Mises (J2) plasticity with linear isotropic and linear kinematic
/// (Prager) hardening (Simo & Hughes 1998, §§2.3.2, 3.3.1, Box 3.1).
///
/// f = ‖dev σ − β‖ − √(2/3) (σ_y0 + H_iso ε̄ᵖ),  with σ_y0 the initial
/// uniaxial yield stress.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VonMises {
    /// Elastic moduli.
    pub elastic: Isotropic,
    /// Initial uniaxial yield stress σ_y0, Pa.
    pub yield_stress: f64,
    /// Isotropic hardening modulus H_iso, Pa.
    pub isotropic_hardening: f64,
    /// Kinematic hardening modulus H_kin, Pa.
    pub kinematic_hardening: f64,
}

impl Constitutive for VonMises {
    fn elastic(&self) -> Isotropic {
        self.elastic
    }

    fn yield_function(&self, stress: &Sym3, state: &PlasticState) -> f64 {
        let xi = stress.deviator().add_scaled(&state.back_stress, -1.0);
        norm(&xi)
            - (2.0f64 / 3.0).sqrt()
                * (self.yield_stress + self.isotropic_hardening * state.eq_plastic_strain)
    }

    fn update(&self, strain: &Sym3, state: &PlasticState) -> Update {
        let (k, g) = (self.elastic.k(), self.elastic.g());
        let (hi, hk) = (self.isotropic_hardening, self.kinematic_hardening);
        let ee = strain.add_scaled(&state.plastic_strain, -1.0);
        let trial = self.elastic.stress(&ee);
        let p = trial.mean();
        let s_tr = trial.deviator();
        let xi = s_tr.add_scaled(&state.back_stress, -1.0);
        let xn = norm(&xi);
        let r = (2.0f64 / 3.0).sqrt() * (self.yield_stress + hi * state.eq_plastic_strain);
        let f = xn - r;
        if f <= 0.0 {
            return Update {
                stress: trial,
                state: *state,
                tangent: self.elastic.stiffness(),
                plastic: false,
            };
        }
        let dgamma = f / (2.0 * g + 2.0 / 3.0 * (hi + hk));
        let n = xi.scale(1.0 / xn);
        let s = s_tr.add_scaled(&n, -2.0 * g * dgamma);
        let stress = s.add_scaled(&Sym3::IDENTITY, p);
        let mut st = *state;
        // Plastic strain increment Δγ n, stored in engineering form.
        st.plastic_strain = st
            .plastic_strain
            .add_scaled(&n.to_engineering_strain(), dgamma);
        st.eq_plastic_strain += (2.0f64 / 3.0).sqrt() * dgamma;
        st.back_stress = st.back_stress.add_scaled(&n, 2.0 / 3.0 * hk * dgamma);
        // Consistent tangent (Simo & Hughes 1998, Box 3.2):
        // C = K 1⊗1 + 2Gθ P − 2G θ̄ n⊗n.
        let theta = 1.0 - 2.0 * g * dgamma / xn;
        let theta_bar = 1.0 / (1.0 + (hi + hk) / (3.0 * g)) - (1.0 - theta);
        let pd = dev_projector();
        let mut c = Voigt6::ZERO;
        for i in 0..6 {
            for j in 0..6 {
                let one = if i < 3 && j < 3 { k } else { 0.0 };
                c.0[i][j] =
                    one + 2.0 * g * theta * pd.0[i][j] - 2.0 * g * theta_bar * n.0[i] * n.0[j];
            }
        }
        Update {
            stress,
            state: st,
            tangent: c,
            plastic: true,
        }
    }
}

/// Drucker–Prager plasticity with linear cohesion hardening and optionally
/// non-associated flow (de Souza Neto et al. 2008, §8.3, Boxes 8.5 and
/// 8.7):
///
/// f = √J₂ + η p − ξ c(ε̄ᵖ),  g = √J₂ + η̄ p,  c = c₀ + H ε̄ᵖ,
/// with ε̄ᵖ evolving as dε̄ᵖ = ξ dγ.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DruckerPrager {
    /// Elastic moduli.
    pub elastic: Isotropic,
    /// Initial cohesion c₀, Pa.
    pub cohesion: f64,
    /// Cohesion hardening modulus H, Pa.
    pub hardening: f64,
    /// Friction parameter η.
    pub eta: f64,
    /// Cohesion parameter ξ.
    pub xi: f64,
    /// Dilatancy parameter η̄ (η̄ = η for associated flow).
    pub eta_bar: f64,
}

/// How a Drucker–Prager cone is fitted to a Mohr–Coulomb surface (de Souza
/// Neto et al. 2008, Table 8.1 and §8.3.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConeFit {
    /// Through the outer (compressive-meridian) edges: matches triaxial
    /// compression.
    OuterEdges,
    /// Through the inner (tensile-meridian) edges: matches triaxial
    /// extension.
    InnerEdges,
    /// Gives the same plane-strain collapse loads as Mohr–Coulomb for
    /// associated flow.
    PlaneStrain,
}

impl DruckerPrager {
    /// Cone fitted to a Mohr–Coulomb surface with friction angle φ and
    /// dilatancy angle ψ (radians), cohesion c₀ and hardening H.
    pub fn from_mohr_coulomb(
        elastic: Isotropic,
        cohesion: f64,
        hardening: f64,
        phi: f64,
        psi: f64,
        fit: ConeFit,
    ) -> Self {
        let r3 = 3f64.sqrt();
        let (eta, xi, eta_bar) = match fit {
            ConeFit::OuterEdges => (
                6.0 * phi.sin() / (r3 * (3.0 - phi.sin())),
                6.0 * phi.cos() / (r3 * (3.0 - phi.sin())),
                6.0 * psi.sin() / (r3 * (3.0 - psi.sin())),
            ),
            ConeFit::InnerEdges => (
                6.0 * phi.sin() / (r3 * (3.0 + phi.sin())),
                6.0 * phi.cos() / (r3 * (3.0 + phi.sin())),
                6.0 * psi.sin() / (r3 * (3.0 + psi.sin())),
            ),
            ConeFit::PlaneStrain => {
                let d = |a: f64| (9.0 + 12.0 * a.tan().powi(2)).sqrt();
                (
                    3.0 * phi.tan() / d(phi),
                    3.0 / d(phi),
                    3.0 * psi.tan() / d(psi),
                )
            }
        };
        Self {
            elastic,
            cohesion,
            hardening,
            eta,
            xi,
            eta_bar,
        }
    }

    fn c(&self, ep: f64) -> f64 {
        self.cohesion + self.hardening * ep
    }
}

impl Constitutive for DruckerPrager {
    fn elastic(&self) -> Isotropic {
        self.elastic
    }

    fn yield_function(&self, stress: &Sym3, state: &PlasticState) -> f64 {
        stress.j2().sqrt() + self.eta * stress.mean() - self.xi * self.c(state.eq_plastic_strain)
    }

    fn update(&self, strain: &Sym3, state: &PlasticState) -> Update {
        let (k, g) = (self.elastic.k(), self.elastic.g());
        let (eta, xi, etab, h) = (self.eta, self.xi, self.eta_bar, self.hardening);
        let ee = strain.add_scaled(&state.plastic_strain, -1.0);
        let trial = self.elastic.stress(&ee);
        let p_tr = trial.mean();
        let s_tr = trial.deviator();
        let sqj2 = (0.5 * s_tr.ddot(&s_tr)).sqrt();
        let ep_n = state.eq_plastic_strain;
        let f = sqj2 + eta * p_tr - xi * self.c(ep_n);
        if f <= 0.0 {
            return Update {
                stress: trial,
                state: *state,
                tangent: self.elastic.stiffness(),
                plastic: false,
            };
        }
        let mut st = *state;
        let a = 1.0 / (g + k * eta * etab + xi * xi * h);
        let dgamma = f * a;
        if sqj2 - g * dgamma >= 0.0 {
            // Return to the smooth portion of the cone.
            let s = s_tr.scale(1.0 - g * dgamma / sqj2);
            let p = p_tr - k * etab * dgamma;
            let stress = s.add_scaled(&Sym3::IDENTITY, p);
            // Flow direction ∂g/∂σ = s/(2√J₂) + η̄/3 1.
            let nflow = s_tr
                .scale(0.5 / sqj2)
                .add_scaled(&Sym3::IDENTITY, etab / 3.0);
            st.plastic_strain = st
                .plastic_strain
                .add_scaled(&nflow.to_engineering_strain(), dgamma);
            st.eq_plastic_strain += xi * dgamma;
            // Consistent tangent (de Souza Neto et al. 2008, eq. 8.95):
            // D = 2G(1 − Δγ/(√2‖ε_d‖)) P + 2G(Δγ/(√2‖ε_d‖) − GA) D̂⊗D̂
            //     − √2 G A K (η D̂⊗1 + η̄ 1⊗D̂) + K(1 − K η η̄ A) 1⊗1,
            // with ε_d the elastic trial deviatoric strain (tensorial).
            let ed = s_tr.scale(1.0 / (2.0 * g));
            let edn = norm(&ed);
            let dh = ed.scale(1.0 / edn);
            let w = dgamma / (2f64.sqrt() * edn);
            let pd = dev_projector();
            let mut c = Voigt6::ZERO;
            for i in 0..6 {
                for j in 0..6 {
                    let oi = if i < 3 { 1.0 } else { 0.0 };
                    let oj = if j < 3 { 1.0 } else { 0.0 };
                    c.0[i][j] = 2.0 * g * (1.0 - w) * pd.0[i][j]
                        + 2.0 * g * (w - g * a) * dh.0[i] * dh.0[j]
                        - 2f64.sqrt() * g * a * k * (eta * dh.0[i] * oj + etab * oi * dh.0[j])
                        + k * (1.0 - k * eta * etab * a) * oi * oj;
                }
            }
            return Update {
                stress,
                state: st,
                tangent: c,
                plastic: true,
            };
        }
        // Return to the apex (de Souza Neto et al. 2008, Box 8.5):
        // β c(ε̄ᵖ_n + α Δε_v) − (p_tr − K Δε_v) = 0, α = ξ/η̄, β = ξ/η.
        assert!(
            eta > 0.0 && etab > 0.0,
            "apex return needs a frictional, dilatant cone"
        );
        let alpha = xi / etab;
        let beta = xi / eta;
        let dev = (p_tr - beta * self.c(ep_n)) / (k + alpha * beta * h);
        let p = p_tr - k * dev;
        let stress = Sym3::IDENTITY.scale(p);
        st.plastic_strain = strain.add_scaled(&elastic_strain(&self.elastic, &stress), -1.0);
        st.eq_plastic_strain += alpha * dev;
        let kt = k * (1.0 - k / (k + alpha * beta * h));
        let mut c = Voigt6::ZERO;
        for i in 0..3 {
            for j in 0..3 {
                c.0[i][j] = kt;
            }
        }
        Update {
            stress,
            state: st,
            tangent: c,
            plastic: true,
        }
    }
}

/// Mohr–Coulomb plasticity with linear cohesion hardening, associated or
/// non-associated, by return mapping in principal stress space (de Souza
/// Neto et al. 2008, §8.2.2, Boxes 8.1–8.4): returns to the main plane, to
/// the right or left edge, or to the apex.
///
/// f = (σ₁ − σ₃) + (σ₁ + σ₃) sin φ − 2 c cos φ (σ₁ ≥ σ₂ ≥ σ₃),
/// g = (σ₁ − σ₃) + (σ₁ + σ₃) sin ψ, c = c₀ + H ε̄ᵖ, dε̄ᵖ = 2 cos φ dγ.
///
/// The consistent tangent is computed by central differences of the
/// return map (Pérez-Foguet, Rodríguez-Ferran & Huerta, *Int. J. Numer.
/// Meth. Eng.* 48, 159 (2000)), which avoids the lengthy spectral
/// derivative and is accurate to O(h²) in the perturbation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MohrCoulomb {
    /// Elastic moduli.
    pub elastic: Isotropic,
    /// Initial cohesion c₀, Pa.
    pub cohesion: f64,
    /// Cohesion hardening modulus H, Pa.
    pub hardening: f64,
    /// Friction angle φ, rad.
    pub phi: f64,
    /// Dilatancy angle ψ, rad (ψ = φ: associated).
    pub psi: f64,
}

/// Principal values and eigenvectors (columns) of a symmetric tensor,
/// sorted descending.
fn spectral(s: &Sym3) -> ([f64; 3], [[f64; 3]; 3]) {
    let (ev, v) = crate::tensor::jacobi_eigen(s.to_matrix());
    let mut idx = [0usize, 1, 2];
    idx.sort_by(|&a, &b| ev[b].total_cmp(&ev[a]));
    let vals = idx.map(|i| ev[i]);
    let mut vecs = [[0.0; 3]; 3];
    for (c, &i) in idx.iter().enumerate() {
        for r in 0..3 {
            vecs[r][c] = v[r][i];
        }
    }
    (vals, vecs)
}

/// Reassembles σ = Σ σ_i e_i ⊗ e_i.
fn from_spectral(vals: [f64; 3], vecs: &[[f64; 3]; 3]) -> Sym3 {
    let mut m = [[0.0; 3]; 3];
    for (a, &l) in vals.iter().enumerate() {
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += l * vecs[i][a] * vecs[j][a];
            }
        }
    }
    Sym3::from_matrix(m)
}

impl MohrCoulomb {
    fn c(&self, ep: f64) -> f64 {
        self.cohesion + self.hardening * ep
    }

    /// Return map without the tangent: (stress, state, plastic).
    fn return_map(&self, strain: &Sym3, state: &PlasticState) -> (Sym3, PlasticState, bool) {
        let (k, g) = (self.elastic.k(), self.elastic.g());
        let (sphi, cphi, spsi) = (self.phi.sin(), self.phi.cos(), self.psi.sin());
        let h = self.hardening;
        let ee = strain.add_scaled(&state.plastic_strain, -1.0);
        let trial = self.elastic.stress(&ee);
        let (s, vecs) = spectral(&trial);
        let ep_n = state.eq_plastic_strain;
        let f_tr = (s[0] - s[2]) + (s[0] + s[2]) * sphi - 2.0 * self.c(ep_n) * cphi;
        if f_tr <= 0.0 {
            return (trial, *state, false);
        }
        // Principal-space elasticity D = (K − 2G/3) 1⊗1 + 2G I, flow
        // vectors N = ∂g/∂σ and yield normals n = ∂f/∂σ of the three planes
        // σ1–σ3 (main), σ1–σ2 (right edge partner), σ2–σ3 (left edge
        // partner).
        let lam = k - 2.0 * g / 3.0;
        let dmul = |v: [f64; 3]| -> [f64; 3] {
            let t = lam * (v[0] + v[1] + v[2]);
            [t + 2.0 * g * v[0], t + 2.0 * g * v[1], t + 2.0 * g * v[2]]
        };
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let plane = |i: usize, j: usize, sn: f64| {
            let mut v = [0.0; 3];
            v[i] = 1.0 + sn;
            v[j] = -(1.0 - sn);
            v
        };
        let n_main = plane(0, 2, sphi);
        let g_main = plane(0, 2, spsi);
        let hh = 4.0 * h * cphi * cphi;
        let fval = |v: [f64; 3], i: usize, j: usize, c: f64| {
            (v[i] - v[j]) + (v[i] + v[j]) * sphi - 2.0 * c * cphi
        };
        // Main plane (one-vector return), Box 8.1.
        let dn = dmul(g_main);
        let dg = f_tr / (dot(n_main, dn) + hh);
        let mut out = [s[0] - dg * dn[0], s[1] - dg * dn[1], s[2] - dg * dn[2]];
        let mut ep = ep_n + 2.0 * cphi * dg;
        if !(out[0] >= out[1] && out[1] >= out[2]) {
            // Two-vector return to an edge (Boxes 8.2–8.3): the right edge
            // joins planes σ1–σ3 and σ1–σ2; the left edge σ1–σ3 and σ2–σ3.
            let right = (1.0 - spsi) * s[0] - 2.0 * s[1] + (1.0 + spsi) * s[2] > 0.0;
            let (bi, bj) = if right { (0, 1) } else { (1, 2) };
            let n_b = plane(bi, bj, sphi);
            let g_b = plane(bi, bj, spsi);
            let (da_n, db_n) = (dmul(g_main), dmul(g_b));
            let m = [
                [dot(n_main, da_n) + hh, dot(n_main, db_n) + hh],
                [dot(n_b, da_n) + hh, dot(n_b, db_n) + hh],
            ];
            let c_n = self.c(ep_n);
            let ra = fval(s, 0, 2, c_n);
            let rb = fval(s, bi, bj, c_n);
            let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
            let da = (ra * m[1][1] - m[0][1] * rb) / det;
            let db = (m[0][0] * rb - m[1][0] * ra) / det;
            out = [
                s[0] - da * da_n[0] - db * db_n[0],
                s[1] - da * da_n[1] - db * db_n[1],
                s[2] - da * da_n[2] - db * db_n[2],
            ];
            ep = ep_n + 2.0 * cphi * (da + db);
            let tol = 1e-12 * (s[0].abs() + s[2].abs() + c_n);
            let ok = out[0] + tol >= out[1] && out[1] + tol >= out[2] && da >= 0.0 && db >= 0.0;
            if !ok {
                // Apex return (Box 8.4): hydrostatic state on the apex
                // p = c cot φ, with ε̄ᵖ increment (cos φ / sin ψ) Δε_v.
                assert!(
                    sphi > 0.0 && spsi > 0.0,
                    "apex return needs friction and dilatancy"
                );
                let p_tr = (s[0] + s[1] + s[2]) / 3.0;
                let alpha = cphi / spsi;
                let cot = cphi / sphi;
                let dev = (p_tr - c_n * cot) / (k + alpha * cot * h);
                let p = p_tr - k * dev;
                out = [p, p, p];
                ep = ep_n + alpha * dev;
            }
        }
        let stress = from_spectral(out, &vecs);
        let mut st = *state;
        // Plastic strain from the elastic relation: εᵖ = ε − C⁻¹σ.
        let ce = elastic_strain(&self.elastic, &stress);
        st.plastic_strain = strain.add_scaled(&ce, -1.0);
        st.eq_plastic_strain = ep;
        (stress, st, true)
    }
}

impl Constitutive for MohrCoulomb {
    fn elastic(&self) -> Isotropic {
        self.elastic
    }

    fn yield_function(&self, stress: &Sym3, state: &PlasticState) -> f64 {
        let s = stress.principal();
        (s[0] - s[2]) + (s[0] + s[2]) * self.phi.sin()
            - 2.0 * self.c(state.eq_plastic_strain) * self.phi.cos()
    }

    fn update(&self, strain: &Sym3, state: &PlasticState) -> Update {
        let (stress, st, plastic) = self.return_map(strain, state);
        if !plastic {
            return Update {
                stress,
                state: st,
                tangent: self.elastic.stiffness(),
                plastic,
            };
        }
        let scale = strain
            .0
            .iter()
            .fold(0.0f64, |m, v| m.max(v.abs()))
            .max(1e-6);
        let hstep = 1e-6 * scale;
        let mut c = Voigt6::ZERO;
        for j in 0..6 {
            let mut ep = *strain;
            ep.0[j] += hstep;
            let mut em = *strain;
            em.0[j] -= hstep;
            let (sp, _, _) = self.return_map(&ep, state);
            let (sm, _, _) = self.return_map(&em, state);
            for i in 0..6 {
                c.0[i][j] = (sp.0[i] - sm.0[i]) / (2.0 * hstep);
            }
        }
        Update {
            stress,
            state: st,
            tangent: c,
            plastic,
        }
    }
}
