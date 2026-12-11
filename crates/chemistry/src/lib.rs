//! Ideal-gas chemistry: thermochemistry, chemical equilibrium and
//! elementary reaction kinetics (milestone M4).
//!
//! - [`thermo`]: standard-state c°ₚ, H°, S°, G° of species from NASA
//!   7-coefficient polynomials.
//! - [`chemkin`]: reader for CHEMKIN-II mechanisms and thermodynamic data;
//!   [`Mechanism::gri30`] loads the vendored GRI-Mech 3.0.
//! - [`kinetics`]: law of mass action with modified-Arrhenius, third-body
//!   and Lindemann/Troe falloff rate coefficients; reverse rates from
//!   detailed balance.
//! - [`equilibrium`]: Gibbs-energy minimisation at fixed (T, p) or (H, p),
//!   by the NASA CEA method.
//! - [`transport`]: mixture-averaged viscosity, thermal conductivity and
//!   diffusion coefficients from Chapman–Enskog kinetic theory, with the
//!   Stockmayer collision integrals of [`collision`] and the vendored
//!   GRI-Mech 3.0 transport data.
//! - [`reactor`]: adiabatic homogeneous reactors at constant pressure or
//!   volume, integrated with the stiff Rosenbrock method RODAS; ignition
//!   delays.
//!
//! Model cards: `docs/models/ideal-gas-thermochemistry.md`,
//! `docs/models/chemical-equilibrium.md`, `docs/models/gas-kinetics.md`.
//! Each model's declared metadata is in [`MODELS`].
//!
//! Units: the public typed API ([`GasState`], [`thermo::Nasa7::cp`], …)
//! uses `worldsim-units` quantities. The numerical kernels take `f64` in
//! coherent SI units (K, Pa, mol m⁻³, J mol⁻¹, kg mol⁻¹, s), stated on each
//! function.
//!
//! ```
//! use worldsim_chemistry::equilibrium::{equilibrate_hp, EquilibriumOptions};
//! use worldsim_chemistry::Mechanism;
//!
//! // Adiabatic flame temperature of stoichiometric methane–air.
//! let gri = Mechanism::gri30();
//! let x0 = gri.mole_fractions(&[("CH4", 1.0), ("O2", 2.0), ("N2", 7.52)]);
//! let eq = equilibrate_hp(&gri, 300.0, 101_325.0, &x0, &EquilibriumOptions::default()).unwrap();
//! assert!((eq.temperature - 2226.0).abs() < 5.0);
//! ```

pub mod chemkin;
pub mod collision;
pub mod elements;
pub mod equilibrium;
pub mod ideal_gas;
pub mod kinetics;
pub mod mechanism;
pub mod reactor;
pub mod thermo;
pub mod transport;

pub use ideal_gas::GasState;
pub use mechanism::Mechanism;

/// Declared metadata of a model: what it computes, where its equations and
/// data come from, where it is valid, and what it conserves. Mirrors the
/// model card; the test suite checks the claims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ModelInfo {
    /// Short name.
    pub name: &'static str,
    /// Model card path in the repository.
    pub card: &'static str,
    /// Primary sources of equations and data.
    pub sources: &'static [&'static str],
    /// Validity range.
    pub validity: &'static str,
    /// Quantities conserved exactly by the model equations.
    pub invariants: &'static [&'static str],
}

/// The chemistry models of this crate.
pub const MODELS: &[ModelInfo] = &[
    ModelInfo {
        name: "Ideal-gas thermochemistry (NASA 7-coefficient polynomials)",
        card: "docs/models/ideal-gas-thermochemistry.md",
        sources: &[
            "McBride, Gordon & Reno, NASA TM-4513 (1993)",
            "GRI-Mech 3.0 thermo30.dat (Smith et al., 1999)",
            "NIST-JANAF Thermochemical Tables, 4th ed. (Chase, 1998) [validation]",
            "CIAAW abridged standard atomic weights 2024",
        ],
        validity: "Ideal gas; each species within its fitted range \
                   (GRI-Mech 3.0: 200 or 300 K to 3500-6000 K)",
        invariants: &["dH/dT = c_p and dS/dT = c_p/T exactly (polynomial integrals)"],
    },
    ModelInfo {
        name: "Chemical equilibrium by Gibbs minimisation",
        card: "docs/models/chemical-equilibrium.md",
        sources: &["Gordon & McBride, NASA RP-1311 (1994)"],
        validity: "Ideal-gas mixtures, no condensed phases or ions; \
                   T within the data range of every species present",
        invariants: &["element amounts", "enthalpy (HP problem)"],
    },
    ModelInfo {
        name: "Elementary gas-phase kinetics and adiabatic homogeneous reactor",
        card: "docs/models/gas-kinetics.md",
        sources: &[
            "Kee, Rupley & Miller, CHEMKIN-II, SAND89-8009 (1989)",
            "Gilbert, Luther & Troe, Ber. Bunsenges. Phys. Chem. 87 (1983) 169",
            "GRI-Mech 3.0 (Smith et al., 1999)",
            "Hairer & Wanner, Solving ODEs II (1996), RODAS",
        ],
        validity: "Well-mixed ideal gas, no transport; GRI-Mech 3.0 is \
                   validated for natural gas, 1000-2500 K, 10 Torr-10 atm",
        invariants: &[
            "element amounts",
            "mass",
            "enthalpy (constant p) or internal energy (constant V)",
        ],
    },
    ModelInfo {
        name: "Mixture-averaged gas transport (Chapman-Enskog)",
        card: "docs/models/gas-transport.md",
        sources: &[
            "Hirschfelder, Curtiss & Bird, Molecular Theory of Gases and Liquids (1954)",
            "Monchick & Mason, J. Chem. Phys. 35 (1961) 1676 [collision integrals]",
            "Kee et al., CHEMKIN TRANSPORT manual TRA-036-1 (2000)",
            "GRI-Mech 3.0 transport.dat (Smith et al., 1999)",
        ],
        validity: "Dilute ideal gas (p up to ~10 atm), 300-3000 K; species \
                   with GRI-Mech 3.0 Lennard-Jones/Stockmayer parameters",
        invariants: &["symmetry D_jk = D_kj", "positivity of all coefficients"],
    },
];
