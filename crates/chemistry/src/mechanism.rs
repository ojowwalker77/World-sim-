//! Species, reactions and reaction mechanisms.

use crate::elements::Element;
use crate::thermo::Nasa7;

/// An ideal-gas species.
#[derive(Debug, Clone, PartialEq)]
pub struct Species {
    /// Name as written in the mechanism ("CH2(S)").
    pub name: String,
    /// Atoms per molecule: (index into [`Mechanism::elements`], count).
    pub composition: Vec<(usize, f64)>,
    /// Molar mass, kg mol⁻¹.
    pub molar_mass: f64,
    /// Standard-state thermochemistry.
    pub thermo: Nasa7,
}

/// Modified Arrhenius rate coefficient k(T) = A Tᵇ exp(−Eₐ/(RT)).
///
/// S. Arrhenius, Z. Phys. Chem. 4 (1889) 226; the Tᵇ factor follows
/// transition-state theory (e.g. CHEMKIN-II manual, eq. (51)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Arrhenius {
    /// Pre-exponential factor, SI: (m³ mol⁻¹)^(order−1) s⁻¹ K^(−b).
    pub a: f64,
    /// Temperature exponent b (dimensionless).
    pub b: f64,
    /// Activation energy Eₐ, J mol⁻¹.
    pub ea: f64,
}

impl Arrhenius {
    /// k at temperature T (K), given R in J mol⁻¹ K⁻¹.
    pub fn eval(&self, t: f64, r: f64) -> f64 {
        let mut k = self.a;
        if self.b != 0.0 {
            k *= t.powf(self.b);
        }
        if self.ea != 0.0 {
            k *= (-self.ea / (r * t)).exp();
        }
        k
    }
}

/// Troe broadening of a falloff curve (R. G. Gilbert, K. Luther &
/// J. Troe, Ber. Bunsenges. Phys. Chem. 87 (1983) 169–177):
///
/// ```text
/// F_cent = (1 − α) exp(−T/T***) + α exp(−T/T*) + exp(−T**/T)
/// log₁₀ F = log₁₀ F_cent / (1 + [(log₁₀ Pᵣ + c)/(n − 0.14 (log₁₀ Pᵣ + c))]²)
/// c = −0.4 − 0.67 log₁₀ F_cent,   n = 0.75 − 1.27 log₁₀ F_cent
/// ```
///
/// The T** term is omitted when only three parameters are given.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Troe {
    /// α (dimensionless).
    pub alpha: f64,
    /// T***, K.
    pub t3: f64,
    /// T*, K.
    pub t1: f64,
    /// T**, K (None when not given).
    pub t2: Option<f64>,
}

impl Troe {
    /// Broadening factor F at T (K) and reduced pressure Pᵣ.
    pub fn factor(&self, t: f64, pr: f64) -> f64 {
        // A zero T*** or T* would mean an infinitely fast decay of that term;
        // treat it as zero, as CHEMKIN and Cantera do.
        let term = |tt: f64, w: f64| if tt == 0.0 { 0.0 } else { w * (-t / tt).exp() };
        let mut fcent = term(self.t3, 1.0 - self.alpha) + term(self.t1, self.alpha);
        if let Some(t2) = self.t2 {
            fcent += (-t2 / t).exp();
        }
        let log_fc = fcent.max(f64::MIN_POSITIVE).log10();
        let c = -0.4 - 0.67 * log_fc;
        let n = 0.75 - 1.27 * log_fc;
        let log_pr = pr.max(f64::MIN_POSITIVE).log10();
        let x = (log_pr + c) / (n - 0.14 * (log_pr + c));
        10f64.powf(log_fc / (1.0 + x * x))
    }
}

/// What acts as the collision partner M.
#[derive(Debug, Clone, PartialEq)]
pub enum Collider {
    /// The whole mixture, [M] = Σₖ εₖ Cₖ with collision efficiencies εₖ
    /// (one per species, default 1).
    Mixture(Vec<f64>),
    /// One species only, written "(+N2)" in CHEMKIN.
    Species(usize),
}

impl Collider {
    /// Effective third-body concentration [M], mol m⁻³.
    pub fn concentration(&self, conc: &[f64]) -> f64 {
        match self {
            Collider::Mixture(eff) => eff.iter().zip(conc).map(|(e, c)| e * c).sum(),
            Collider::Species(k) => conc[*k],
        }
    }
}

/// How the forward rate coefficient depends on T and on the mixture.
#[derive(Debug, Clone, PartialEq)]
pub enum RateLaw {
    /// k(T), mass action in the written reactants.
    Elementary(Arrhenius),
    /// k(T) [M]: a third body takes part (A + B + M ⇌ AB + M).
    ThreeBody {
        /// Rate coefficient (its order counts M).
        k: Arrhenius,
        /// The third body.
        collider: Collider,
    },
    /// Pressure-dependent unimolecular/recombination reaction between the
    /// low- and high-pressure limits (Lindemann, Trans. Faraday Soc. 17
    /// (1922) 598, broadened by Troe when given):
    /// k = k∞ (Pᵣ/(1 + Pᵣ)) F with Pᵣ = k₀[M]/k∞.
    Falloff {
        /// High-pressure limit k∞.
        high: Arrhenius,
        /// Low-pressure limit k₀ (one order higher than k∞).
        low: Arrhenius,
        /// Broadening; None means the Lindemann form, F = 1.
        troe: Option<Troe>,
        /// The bath gas.
        collider: Collider,
    },
}

/// One elementary reaction Σ ν′ᵢ Aᵢ ⇌ Σ ν″ᵢ Aᵢ.
#[derive(Debug, Clone, PartialEq)]
pub struct Reaction {
    /// Equation as written in the source.
    pub equation: String,
    /// (species index, stoichiometric coefficient ν′) of the reactants.
    pub reactants: Vec<(usize, f64)>,
    /// (species index, stoichiometric coefficient ν″) of the products.
    pub products: Vec<(usize, f64)>,
    /// Whether the reverse reaction occurs.
    pub reversible: bool,
    /// Forward rate law.
    pub rate: RateLaw,
    /// Explicit reverse Arrhenius parameters (CHEMKIN `REV`); when None,
    /// the reverse rate follows from detailed balance.
    pub reverse: Option<Arrhenius>,
    /// Marked DUPLICATE in the source.
    pub duplicate: bool,
}

impl Reaction {
    /// Δν = Σ ν″ − Σ ν′ (moles of gas produced per unit of progress).
    pub fn delta_nu(&self) -> f64 {
        self.products.iter().map(|p| p.1).sum::<f64>()
            - self.reactants.iter().map(|r| r.1).sum::<f64>()
    }
}

/// A reaction mechanism: elements, species with thermochemistry, reactions.
#[derive(Debug, Clone, PartialEq)]
pub struct Mechanism {
    /// Elements, in declaration order.
    pub elements: Vec<&'static Element>,
    /// Species, in declaration order.
    pub species: Vec<Species>,
    /// Reactions, in declaration order.
    pub reactions: Vec<Reaction>,
    /// Standard-state pressure p° of the species thermochemistry, Pa: the
    /// pressure at which the polynomial entropies (and hence G°) hold. It
    /// enters the chemical potentials μₖ = G°ₖ + RT ln(xₖ p/p°) and the
    /// equilibrium constants K_c = K_p (p°/RT)^Δν.
    pub reference_pressure: f64,
}

/// GRI-Mech 3.0 reaction mechanism file, CHEMKIN-II format (vendored).
pub const GRI30_MECHANISM: &str = include_str!("../data/grimech30.dat");
/// GRI-Mech 3.0 thermodynamic data file, CHEMKIN-II format (vendored).
pub const GRI30_THERMO: &str = include_str!("../data/thermo30.dat");

impl Mechanism {
    /// GRI-Mech 3.0: 53 species, 325 reactions, for natural-gas combustion
    /// and NOx formation (G. P. Smith, D. M. Golden, M. Frenklach et al.,
    /// <http://combustion.berkeley.edu/gri-mech/>, 1999).
    ///
    /// Standard-state pressure: 1 bar. The CHEMKIN format does not record
    /// p° and CHEMKIN-II assumes 1 atm, but the GRI-Mech 3.0 polynomials
    /// are fits to tables on the 1 bar standard state (NASA Lewis
    /// "L" and Gurvich "TPIS" data): their entropies match NIST-JANAF's
    /// 1 bar values to ~10⁻⁵, and differ from 1 atm values by
    /// R ln(1.01325) = 0.109 J K⁻¹ mol⁻¹ (see `tests/thermo.rs`). The
    /// engine uses the physically consistent value.
    pub fn gri30() -> Self {
        crate::chemkin::parse(
            GRI30_MECHANISM,
            Some(GRI30_THERMO),
            crate::thermo::standard_state_pressure(),
        )
        .expect("vendored GRI-Mech 3.0 files parse")
    }

    /// Index of a species by name (exact match).
    pub fn species_index(&self, name: &str) -> Option<usize> {
        self.species.iter().position(|s| s.name == name)
    }

    /// Number of species.
    pub fn n_species(&self) -> usize {
        self.species.len()
    }

    /// Element–species matrix: a[i][j] = atoms of element i in species j.
    pub fn element_matrix(&self) -> Vec<Vec<f64>> {
        let mut a = vec![vec![0.0; self.species.len()]; self.elements.len()];
        for (j, s) in self.species.iter().enumerate() {
            for &(i, n) in &s.composition {
                a[i][j] = n;
            }
        }
        a
    }

    /// The sub-mechanism made of the species whose atoms all belong to
    /// `elements` (symbols, case-insensitive), and the reactions among
    /// them. Every reaction of the full mechanism that involves only the
    /// kept species is kept, unchanged; collision efficiencies of removed
    /// species are dropped with the species.
    pub fn restrict_to_elements(&self, elements: &[&str]) -> Self {
        let keep_el: Vec<bool> = self
            .elements
            .iter()
            .map(|e| elements.iter().any(|s| e.symbol.eq_ignore_ascii_case(s)))
            .collect();
        let keep_sp: Vec<bool> = self
            .species
            .iter()
            .map(|s| s.composition.iter().all(|&(i, _)| keep_el[i]))
            .collect();
        self.restrict(&keep_el, &keep_sp)
    }

    fn restrict(&self, keep_el: &[bool], keep_sp: &[bool]) -> Self {
        let el_map = index_map(keep_el);
        let sp_map = index_map(keep_sp);
        let elements = self
            .elements
            .iter()
            .zip(keep_el)
            .filter(|(_, k)| **k)
            .map(|(e, _)| *e)
            .collect();
        let species = self
            .species
            .iter()
            .zip(keep_sp)
            .filter(|(_, k)| **k)
            .map(|(s, _)| {
                let mut s = s.clone();
                s.composition = s
                    .composition
                    .iter()
                    .map(|&(i, n)| (el_map[i].expect("kept element"), n))
                    .collect();
                s
            })
            .collect();
        let map_side = |side: &[(usize, f64)]| -> Option<Vec<(usize, f64)>> {
            side.iter()
                .map(|&(k, n)| sp_map[k].map(|k| (k, n)))
                .collect()
        };
        let map_collider = |c: &Collider| -> Option<Collider> {
            match c {
                Collider::Mixture(eff) => Some(Collider::Mixture(
                    eff.iter()
                        .zip(keep_sp)
                        .filter(|(_, k)| **k)
                        .map(|(e, _)| *e)
                        .collect(),
                )),
                Collider::Species(k) => sp_map[*k].map(Collider::Species),
            }
        };
        let reactions = self
            .reactions
            .iter()
            .filter_map(|r| {
                let reactants = map_side(&r.reactants)?;
                let products = map_side(&r.products)?;
                let rate = match &r.rate {
                    RateLaw::Elementary(k) => RateLaw::Elementary(*k),
                    RateLaw::ThreeBody { k, collider } => RateLaw::ThreeBody {
                        k: *k,
                        collider: map_collider(collider)?,
                    },
                    RateLaw::Falloff {
                        high,
                        low,
                        troe,
                        collider,
                    } => RateLaw::Falloff {
                        high: *high,
                        low: *low,
                        troe: *troe,
                        collider: map_collider(collider)?,
                    },
                };
                Some(Reaction {
                    reactants,
                    products,
                    rate,
                    ..r.clone()
                })
            })
            .collect();
        Self {
            elements,
            species,
            reactions,
            reference_pressure: self.reference_pressure,
        }
    }
}

fn index_map(keep: &[bool]) -> Vec<Option<usize>> {
    let mut next = 0;
    keep.iter()
        .map(|&k| {
            if k {
                next += 1;
                Some(next - 1)
            } else {
                None
            }
        })
        .collect()
}
