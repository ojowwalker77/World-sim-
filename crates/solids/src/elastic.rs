//! Linear (small-strain) elasticity: Hooke's law for isotropic and
//! anisotropic solids, crystal-symmetry stiffness forms, polycrystal
//! averages and elastic wave speeds.
//!
//! Hooke's law σ_ij = C_ijkl ε_kl (Landau & Lifshitz, *Theory of
//! Elasticity*, 3rd ed., §§4–5, 10; Nye 1957, ch. VIII). Isotropic moduli
//! relations follow the standard conversion table (e.g. Mavko, Mukerji &
//! Dvorkin, *The Rock Physics Handbook*, 3rd ed., CUP 2020, §2.2).
//!
//! Kernel units: stiffness in Pa, density in kg m⁻³, speeds in m s⁻¹.

use crate::tensor::{jacobi_eigen, Sym3, Voigt6};
use worldsim_units::prelude::*;
use worldsim_units::si::{mass_density::kilogram_per_cubic_meter, pressure::pascal};

/// Isotropic linear-elastic constants. Any two independent moduli determine
/// the rest; this type stores the bulk modulus K and shear modulus G.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Isotropic {
    k: f64,
    g: f64,
}

/// Elastic constants that violate thermodynamic stability (positive-definite
/// strain energy requires K > 0 and G > 0, i.e. −1 < ν < ½).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnstableElasticity;

impl Isotropic {
    /// From bulk modulus K and shear modulus G.
    pub fn from_bulk_shear(k: Pressure, g: Pressure) -> Result<Self, UnstableElasticity> {
        Self::from_kg(k.value, g.value)
    }

    /// From Young's modulus E and Poisson's ratio ν:
    /// K = E / (3(1 − 2ν)), G = E / (2(1 + ν)).
    pub fn from_young_poisson(e: Pressure, nu: f64) -> Result<Self, UnstableElasticity> {
        if !(nu > -1.0 && nu < 0.5) || e.value <= 0.0 {
            return Err(UnstableElasticity);
        }
        Self::from_kg(
            e.value / (3.0 * (1.0 - 2.0 * nu)),
            e.value / (2.0 * (1.0 + nu)),
        )
    }

    /// From Lamé's first parameter λ and the shear modulus μ = G:
    /// K = λ + 2μ/3.
    pub fn from_lame(lambda: Pressure, mu: Pressure) -> Result<Self, UnstableElasticity> {
        Self::from_kg(lambda.value + 2.0 * mu.value / 3.0, mu.value)
    }

    /// From density and P- and S-wave speeds (dynamic moduli):
    /// G = ρ V_S², K = ρ (V_P² − 4/3 V_S²).
    pub fn from_wave_speeds(
        rho: MassDensity,
        vp: Velocity,
        vs: Velocity,
    ) -> Result<Self, UnstableElasticity> {
        let r = rho.value;
        Self::from_kg(
            r * (vp.value * vp.value - 4.0 / 3.0 * vs.value * vs.value),
            r * vs.value * vs.value,
        )
    }

    /// From K and G in Pa (kernel form).
    pub fn from_kg(k: f64, g: f64) -> Result<Self, UnstableElasticity> {
        if k > 0.0 && g > 0.0 && k.is_finite() && g.is_finite() {
            Ok(Self { k, g })
        } else {
            Err(UnstableElasticity)
        }
    }

    /// Bulk modulus K.
    pub fn bulk_modulus(&self) -> Pressure {
        Pressure::new::<pascal>(self.k)
    }
    /// Shear modulus G (= μ).
    pub fn shear_modulus(&self) -> Pressure {
        Pressure::new::<pascal>(self.g)
    }
    /// Young's modulus E = 9KG / (3K + G).
    pub fn young_modulus(&self) -> Pressure {
        Pressure::new::<pascal>(self.e())
    }
    /// Poisson's ratio ν = (3K − 2G) / (2(3K + G)).
    pub fn poisson_ratio(&self) -> f64 {
        (3.0 * self.k - 2.0 * self.g) / (2.0 * (3.0 * self.k + self.g))
    }
    /// Lamé's first parameter λ = K − 2G/3.
    pub fn lame_lambda(&self) -> Pressure {
        Pressure::new::<pascal>(self.lambda())
    }
    /// P-wave (longitudinal) modulus M = K + 4G/3 = λ + 2μ.
    pub fn p_wave_modulus(&self) -> Pressure {
        Pressure::new::<pascal>(self.k + 4.0 * self.g / 3.0)
    }

    /// P-wave speed √(M/ρ).
    pub fn p_wave_speed(&self, rho: MassDensity) -> Velocity {
        Velocity::new::<worldsim_units::si::velocity::meter_per_second>(
            ((self.k + 4.0 * self.g / 3.0) / rho.value).sqrt(),
        )
    }
    /// S-wave speed √(G/ρ).
    pub fn s_wave_speed(&self, rho: MassDensity) -> Velocity {
        Velocity::new::<worldsim_units::si::velocity::meter_per_second>((self.g / rho.value).sqrt())
    }

    /// K in Pa.
    pub fn k(&self) -> f64 {
        self.k
    }
    /// G in Pa.
    pub fn g(&self) -> f64 {
        self.g
    }
    /// E in Pa.
    pub fn e(&self) -> f64 {
        9.0 * self.k * self.g / (3.0 * self.k + self.g)
    }
    /// ν.
    pub fn nu(&self) -> f64 {
        self.poisson_ratio()
    }
    /// λ in Pa.
    pub fn lambda(&self) -> f64 {
        self.k - 2.0 * self.g / 3.0
    }

    /// 6 × 6 Voigt stiffness of the isotropic solid.
    pub fn stiffness(&self) -> Voigt6 {
        let (l, m) = (self.lambda(), self.g);
        let mut c = Voigt6::ZERO;
        for i in 0..3 {
            for j in 0..3 {
                c.0[i][j] = l;
            }
            c.0[i][i] = l + 2.0 * m;
            c.0[i + 3][i + 3] = m;
        }
        c
    }

    /// Stress from engineering strain, σ = λ tr(ε) I + 2μ ε.
    pub fn stress(&self, strain: &Sym3) -> Sym3 {
        self.stiffness().apply(strain)
    }
}

/// General anisotropic linear-elastic stiffness tensor (21 independent
/// constants at most), with constructors for the crystal systems.
///
/// Matrix forms: Nye (1957) Table 9; Auld (1990) Appendix 2. Axes follow the
/// IEEE/IRE 1949 standard for crystals (z ∥ c; for trigonal and hexagonal
/// crystals x ∥ a).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Anisotropic {
    c: Voigt6,
}

impl Anisotropic {
    /// From a full 6 × 6 Voigt stiffness in Pa. The matrix must be symmetric
    /// and positive definite (Born stability: Born & Huang, *Dynamical
    /// Theory of Crystal Lattices*, OUP 1954, §11).
    pub fn new(c: Voigt6) -> Result<Self, UnstableElasticity> {
        if c.asymmetry() > 1e-12 || c.symmetric_eigenvalues()[0] <= 0.0 {
            return Err(UnstableElasticity);
        }
        Ok(Self { c })
    }

    /// Cubic crystal (classes m3m, 432, −43m, m3, 23): C11, C12, C44.
    pub fn cubic(c11: Pressure, c12: Pressure, c44: Pressure) -> Result<Self, UnstableElasticity> {
        let (a, b, d) = (c11.value, c12.value, c44.value);
        let mut c = Voigt6::ZERO;
        for i in 0..3 {
            for j in 0..3 {
                c.0[i][j] = if i == j { a } else { b };
            }
            c.0[i + 3][i + 3] = d;
        }
        Self::new(c)
    }

    /// Hexagonal crystal (transversely isotropic about z): C11, C12, C13,
    /// C33, C44, with C66 = (C11 − C12)/2.
    pub fn hexagonal(
        c11: Pressure,
        c12: Pressure,
        c13: Pressure,
        c33: Pressure,
        c44: Pressure,
    ) -> Result<Self, UnstableElasticity> {
        Self::trigonal(c11, c12, c13, Pressure::new::<pascal>(0.0), c33, c44)
    }

    /// Trigonal crystal, classes 32, 3m, −3m (e.g. α-quartz, calcite):
    /// C11, C12, C13, C14, C33, C44, with C66 = (C11 − C12)/2 and
    ///
    /// ```text
    /// | C11  C12  C13  C14   0    0  |
    /// | C12  C11  C13 −C14   0    0  |
    /// | C13  C13  C33   0    0    0  |
    /// | C14 −C14   0   C44   0    0  |
    /// |  0    0    0    0   C44  C14 |
    /// |  0    0    0    0   C14  C66 |
    /// ```
    pub fn trigonal(
        c11: Pressure,
        c12: Pressure,
        c13: Pressure,
        c14: Pressure,
        c33: Pressure,
        c44: Pressure,
    ) -> Result<Self, UnstableElasticity> {
        let (c11, c12, c13, c14, c33, c44) = (
            c11.value, c12.value, c13.value, c14.value, c33.value, c44.value,
        );
        let c66 = 0.5 * (c11 - c12);
        let c = Voigt6([
            [c11, c12, c13, c14, 0.0, 0.0],
            [c12, c11, c13, -c14, 0.0, 0.0],
            [c13, c13, c33, 0.0, 0.0, 0.0],
            [c14, -c14, 0.0, c44, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, c44, c14],
            [0.0, 0.0, 0.0, 0.0, c14, c66],
        ]);
        Self::new(c)
    }

    /// Orthorhombic crystal (e.g. olivine): nine constants
    /// [C11, C22, C33, C44, C55, C66, C12, C13, C23].
    pub fn orthorhombic(k: [Pressure; 9]) -> Result<Self, UnstableElasticity> {
        let v: Vec<f64> = k.iter().map(|p| p.value).collect();
        let c = Voigt6([
            [v[0], v[6], v[7], 0.0, 0.0, 0.0],
            [v[6], v[1], v[8], 0.0, 0.0, 0.0],
            [v[7], v[8], v[2], 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, v[3], 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, v[4], 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, v[5]],
        ]);
        Self::new(c)
    }

    /// The isotropic solid as an anisotropic stiffness.
    pub fn from_isotropic(iso: &Isotropic) -> Self {
        Self { c: iso.stiffness() }
    }

    /// Voigt stiffness matrix C_IJ, Pa.
    pub fn stiffness(&self) -> Voigt6 {
        self.c
    }

    /// Voigt compliance matrix S_IJ = C⁻¹, Pa⁻¹.
    pub fn compliance(&self) -> Voigt6 {
        self.c
            .inverse()
            .expect("stiffness is positive definite by construction")
    }

    /// Stress from engineering strain.
    pub fn stress(&self, strain: &Sym3) -> Sym3 {
        self.c.apply(strain)
    }

    /// Strain from stress.
    pub fn strain(&self, stress: &Sym3) -> Sym3 {
        self.compliance().apply(stress)
    }

    /// Stiffness in a rotated frame (see [`Voigt6::rotate`]).
    pub fn rotated(&self, r: [[f64; 3]; 3]) -> Self {
        Self {
            c: self.c.rotate(r),
        }
    }

    /// Voigt (uniform-strain) bound on the bulk and shear moduli of a
    /// randomly oriented polycrystal (Voigt, *Lehrbuch der
    /// Kristallphysik*, 1928):
    /// 9K_V = (C11+C22+C33) + 2(C12+C13+C23),
    /// 15G_V = (C11+C22+C33) − (C12+C13+C23) + 3(C44+C55+C66).
    pub fn voigt_bound(&self) -> (Pressure, Pressure) {
        let c = &self.c.0;
        let a = c[0][0] + c[1][1] + c[2][2];
        let b = c[0][1] + c[0][2] + c[1][2];
        let d = c[3][3] + c[4][4] + c[5][5];
        (
            Pressure::new::<pascal>((a + 2.0 * b) / 9.0),
            Pressure::new::<pascal>((a - b + 3.0 * d) / 15.0),
        )
    }

    /// Reuss (uniform-stress) bound (Reuss, *Z. Angew. Math. Mech.* 9, 49
    /// (1929)): 1/K_R = (S11+S22+S33) + 2(S12+S13+S23),
    /// 15/G_R = 4(S11+S22+S33) − 4(S12+S13+S23) + 3(S44+S55+S66).
    pub fn reuss_bound(&self) -> (Pressure, Pressure) {
        let s = self.compliance().0;
        let a = s[0][0] + s[1][1] + s[2][2];
        let b = s[0][1] + s[0][2] + s[1][2];
        let d = s[3][3] + s[4][4] + s[5][5];
        (
            Pressure::new::<pascal>(1.0 / (a + 2.0 * b)),
            Pressure::new::<pascal>(15.0 / (4.0 * a - 4.0 * b + 3.0 * d)),
        )
    }

    /// Voigt–Reuss–Hill estimate: the arithmetic mean of the two bounds
    /// (Hill, *Proc. Phys. Soc. A* 65, 349 (1952)). Hill showed the Voigt
    /// and Reuss values are rigorous upper and lower bounds; the mean is an
    /// estimate, not a bound, and the bounds are returned too so callers
    /// can carry the uncertainty.
    pub fn voigt_reuss_hill(&self) -> Isotropic {
        let (kv, gv) = self.voigt_bound();
        let (kr, gr) = self.reuss_bound();
        Isotropic::from_kg(0.5 * (kv.value + kr.value), 0.5 * (gv.value + gr.value))
            .expect("averages of positive moduli are positive")
    }

    /// Christoffel matrix Γ_ik = C_ijkl n_j n_l for unit propagation
    /// direction `n` (Auld 1990, §7.D).
    pub fn christoffel(&self, n: [f64; 3]) -> [[f64; 3]; 3] {
        let mut g = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                let mut s = 0.0;
                for j in 0..3 {
                    for l in 0..3 {
                        s += self.c.component(i, j, k, l) * n[j] * n[l];
                    }
                }
                g[i][k] = s;
            }
        }
        g
    }

    /// Phase velocities of the three plane elastic waves travelling along
    /// `n` (normalised internally), from det(Γ − ρv² I) = 0, sorted
    /// fastest first (quasi-P, then the two quasi-S), with their
    /// polarisation vectors.
    pub fn phase_velocities(&self, rho: MassDensity, n: [f64; 3]) -> [(Velocity, [f64; 3]); 3] {
        let norm = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        assert!(norm > 0.0, "propagation direction must be non-zero");
        let n = [n[0] / norm, n[1] / norm, n[2] / norm];
        let (ev, vecs) = jacobi_eigen(self.christoffel(n));
        let mut idx = [0usize, 1, 2];
        idx.sort_by(|&a, &b| ev[b].total_cmp(&ev[a]));
        idx.map(|i| {
            let v = (ev[i].max(0.0) / rho.value).sqrt();
            (
                Velocity::new::<worldsim_units::si::velocity::meter_per_second>(v),
                [vecs[0][i], vecs[1][i], vecs[2][i]],
            )
        })
    }
}

/// Convenience: mass density from kg m⁻³.
pub fn density(kg_per_m3: f64) -> MassDensity {
    MassDensity::new::<kilogram_per_cubic_meter>(kg_per_m3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use worldsim_units::si::pressure::gigapascal;

    fn gpa(v: f64) -> Pressure {
        Pressure::new::<gigapascal>(v)
    }

    #[test]
    fn isotropic_conversions_round_trip() {
        let m = Isotropic::from_young_poisson(gpa(70.0), 0.25).unwrap();
        assert!((m.e() - 70e9).abs() < 1e-3);
        assert!((m.nu() - 0.25).abs() < 1e-15);
        // ν = 1/4 gives λ = μ (Poisson solid).
        assert!((m.lambda() - m.g()).abs() < 1e-3);
        let back = Isotropic::from_lame(m.lame_lambda(), m.shear_modulus()).unwrap();
        assert!((back.k() - m.k()).abs() < 1e-3);
        assert!(Isotropic::from_young_poisson(gpa(1.0), 0.5).is_err());
        assert!(Isotropic::from_young_poisson(gpa(1.0), -1.0).is_err());
    }

    #[test]
    fn wave_speeds_round_trip() {
        let rho = density(2650.0);
        let m = Isotropic::from_young_poisson(gpa(60.0), 0.2).unwrap();
        let back =
            Isotropic::from_wave_speeds(rho, m.p_wave_speed(rho), m.s_wave_speed(rho)).unwrap();
        assert!((back.k() / m.k() - 1.0).abs() < 1e-14);
        assert!((back.g() / m.g() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn isotropic_bounds_coincide() {
        let iso = Isotropic::from_bulk_shear(gpa(40.0), gpa(30.0)).unwrap();
        let a = Anisotropic::from_isotropic(&iso);
        let (kv, gv) = a.voigt_bound();
        let (kr, gr) = a.reuss_bound();
        for (x, y) in [(kv, kr), (gv, gr)] {
            assert!((x.value / y.value - 1.0).abs() < 1e-13);
        }
        assert!((kv.value / 40e9 - 1.0).abs() < 1e-13);
        assert!((gv.value / 30e9 - 1.0).abs() < 1e-13);
    }

    #[test]
    fn negative_definite_is_rejected() {
        // C12 > C11 makes the cubic stiffness indefinite (Born: C11 − C12 > 0).
        assert!(Anisotropic::cubic(gpa(10.0), gpa(20.0), gpa(5.0)).is_err());
    }
}
