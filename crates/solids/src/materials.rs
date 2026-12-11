//! Measured properties of minerals and rocks, each with its source.
//!
//! Every number here is a laboratory measurement transcribed from the cited
//! publication, in that publication's units and converted exactly to SI.
//! Nothing is fitted or adjusted. Where a source gives an uncertainty it is
//! kept (one standard deviation unless noted). Rocks are natural, variable
//! materials: their entries describe one well-characterised rock body and
//! sampling level, not "granite" in general.
//!
//! Provenance details and the text of each transcription are in
//! `crates/solids/data/README.md`.

use crate::elastic::{Anisotropic, Isotropic};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    length::angstrom, mass_density::kilogram_per_cubic_meter, molar_mass::gram_per_mole,
    pressure::gigapascal, pressure::megapascal, temperature_coefficient::per_kelvin,
    thermal_conductivity::watt_per_meter_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};

/// A bibliographic source.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Source {
    /// Authors, year, title, journal, volume, pages.
    pub citation: &'static str,
    /// DOI given by the source itself, or the URL the values were read from.
    pub locator: &'static str,
}

/// A measured scalar with its one-sigma uncertainty (same unit) when the
/// source reports one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measured<Q> {
    /// Value.
    pub value: Q,
    /// One-standard-deviation uncertainty, if reported.
    pub sigma: Option<Q>,
    /// Where it comes from.
    pub source: Source,
}

/// Crystal system of a mineral.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CrystalSystem {
    /// Cubic.
    Cubic,
    /// Trigonal (rhombohedral lattice).
    Trigonal,
    /// Orthorhombic.
    Orthorhombic,
}

/// Single-crystal elastic and thermal data of a mineral.
#[derive(Debug, Clone)]
pub struct Mineral {
    /// Mineral name.
    pub name: &'static str,
    /// Chemical formula.
    pub formula: &'static str,
    /// Crystal system.
    pub system: CrystalSystem,
    /// Adiabatic single-crystal stiffness (IEEE axes, z ∥ c).
    pub stiffness: Anisotropic,
    /// Source of the stiffness.
    pub stiffness_source: Source,
    /// Temperature of the elastic measurement.
    pub temperature: ThermodynamicTemperature,
    /// Density.
    pub density: Measured<MassDensity>,
    /// Thermal conductivity parallel and perpendicular to c (uniaxial
    /// crystals), where measured.
    pub conductivity: Option<(Measured<ThermalConductivity>, Measured<ThermalConductivity>)>,
    /// Linear thermal expansion coefficient parallel and perpendicular to c
    /// (uniaxial crystals) near room temperature, where measured.
    pub expansion: Option<(
        Measured<TemperatureCoefficient>,
        Measured<TemperatureCoefficient>,
    )>,
    /// Formula-unit molar mass.
    pub molar_mass: Option<Measured<MolarMass>>,
    /// Unit cell, where a structure refinement is in the database.
    pub cell: Option<UnitCell>,
}

/// Unit-cell metrics from an X-ray structure refinement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitCell {
    /// Volume of the cell.
    pub volume: Volume,
    /// Formula units per cell, Z.
    pub z: f64,
    /// Where the cell parameters come from.
    pub source: Source,
}

impl UnitCell {
    /// Hexagonal cell (a = b, γ = 120°): V = (√3/2) a² c.
    pub fn hexagonal(a: Length, c: Length, z: f64, source: Source) -> Self {
        Self {
            volume: 0.75f64.sqrt() * a * a * c,
            z,
            source,
        }
    }

    /// X-ray density ρ = Z M / (N_A V), with N_A the CODATA 2022 Avogadro
    /// constant (exact since the 2019 SI).
    pub fn xray_density(&self, molar_mass: MolarMass) -> MassDensity {
        let na = worldsim_constants::typed::avogadro();
        self.z * molar_mass / (na * self.volume)
    }
}

fn gpa(v: f64) -> Pressure {
    Pressure::new::<gigapascal>(v)
}
fn kgm3(v: f64) -> MassDensity {
    MassDensity::new::<kilogram_per_cubic_meter>(v)
}
fn per_k(v: f64) -> TemperatureCoefficient {
    TemperatureCoefficient::new::<per_kelvin>(v)
}
fn gmol(v: f64) -> MolarMass {
    MolarMass::new::<gram_per_mole>(v)
}
fn wmk(v: f64) -> ThermalConductivity {
    ThermalConductivity::new::<watt_per_meter_kelvin>(v)
}

/// Thermochemical calorie, J (NIST SP 811, 2008, B.8): used to convert
/// conductivities reported in 10⁻³ cal cm⁻¹ s⁻¹ °C⁻¹.
const CAL_TH: f64 = 4.184;
/// 10⁻³ cal cm⁻¹ s⁻¹ K⁻¹ in W m⁻¹ K⁻¹.
const MILLICAL_CM_S_K: f64 = 1e-3 * CAL_TH * 100.0;

/// Ogi, Ohmori, Nakamura & Hirao (2006).
pub const OGI_2006: Source = Source {
    citation: "Ogi H., Ohmori T., Nakamura N., Hirao M. (2006). Elastic, anelastic, and \
               piezoelectric coefficients of α-quartz determined by resonance ultrasound \
               spectroscopy. J. Appl. Phys. 100, 053511. Table I, mean of 17 crystals, 30 °C.",
    locator: "doi:10.1063/1.2335684",
};

/// Chen, Lin, Liu, Sinogeikin & Bass (2001).
pub const CHEN_2001: Source = Source {
    citation: "Chen C.-C., Lin C.-C., Liu L.-G., Sinogeikin S.V., Bass J.D. (2001). Elasticity \
               of single-crystal calcite and rhodochrosite by Brillouin spectroscopy. Am. \
               Mineral. 86, 1525–1529. Abstract values, ambient conditions.",
    locator: "doi:10.2138/am-2001-11-1222",
};

/// Experimental forsterite constants as compiled by da Silva et al. (1997).
pub const DA_SILVA_1997: Source = Source {
    citation: "da Silva C., Stixrude L., Wentzcovitch R.M. (1997). Elastic constants and \
               anisotropy of forsterite at high pressure. Geophys. Res. Lett. 24, 1963–1966. \
               Table 1, 'Experiment' column (from Kumazawa & Anderson 1969; Yoneda & Morioka \
               1992; Zha et al. 1996), zero pressure.",
    locator: "https://discovery-pp.ucl.ac.uk/112634/1/97GL01756.pdf",
};

/// Chang (1965), NaCl second-order constants.
pub const CHANG_1965: Source = Source {
    citation: "Chang Z.-P. (1965). The third order elastic constants of NaCl and KCl single \
               crystals. Rensselaer Polytechnic Institute (based on a 1964 Ph.D. thesis), NASA \
               NTRS 19650013595. Table II, adiabatic, 25 °C; density 2.162 g cm⁻³ (Table I).",
    locator: "https://ntrs.nasa.gov/api/citations/19650013595/downloads/19650013595.pdf",
};

/// Birch & Clark (1940), quartz conductivity, as tabulated by Robertson (1988).
pub const BIRCH_CLARK_1940_QUARTZ: Source = Source {
    citation: "Birch F., Clark H. (1940). The thermal conductivity of rocks and its dependence \
               upon temperature and composition. Am. J. Sci. 238, 529–558, 613–635; values as \
               quoted by Robertson E.C. (1988), Thermal properties of rocks, USGS Open-File \
               Report 88-441, p. 20: 14.62 (⊥c) and 24.36 (∥c) mcal cm⁻¹ s⁻¹ °C⁻¹, near room \
               temperature.",
    locator: "https://pubs.usgs.gov/of/1988/0441/report.pdf",
};

/// Kosinski, Gualtieri & Ballato (1992), recommended quartz expansion.
pub const KOSINSKI_1992: Source = Source {
    citation: "Kosinski J.A., Gualtieri J.G., Ballato A. (1992). Thermoelastic coefficients of \
               alpha quartz. IEEE Trans. Ultrason. Ferroelectr. Freq. Control 39, 502–507; \
               recommended values at 20 °C as quoted by Sutter & Yavaş (2017), \
               arXiv:1612.07049: α_a = 13.55e-6 K⁻¹ (⊥c), α_c = 7.43e-6 K⁻¹ (∥c).",
    locator: "https://arxiv.org/abs/1612.07049",
};

/// Kihara (1990), quartz cell at 298 K.
pub const KIHARA_1990: Source = Source {
    citation: "Kihara K. (1990). An X-ray study of the temperature dependence of the quartz \
               structure. Eur. J. Mineral. 2, 63–77; a = 4.9137 Å, c = 5.4047 Å at 298 K, \
               Z = 3, as quoted by Sutter & Yavaş (2017), arXiv:1612.07049.",
    locator: "https://arxiv.org/abs/1612.07049",
};

/// Robie & Hemingway (1995) formula weights, as tabulated by Robertson &
/// Hemingway (1995).
pub const ROBIE_HEMINGWAY_1995: Source = Source {
    citation: "Robie R.A., Hemingway B.S. (1995). Thermodynamic properties of minerals and \
               related substances at 298.15 K and 1 bar. USGS Bulletin 2131; formula weights \
               as listed in Robertson E.C., Hemingway B.S. (1995), Estimating heat capacity \
               and heat content of rocks, USGS Open-File Report 95-622, Table 5.",
    locator: "https://pubs.usgs.gov/of/1995/0622/report.pdf",
};

/// Rosenholtz & Smith (1949), calcite expansion 20–100 °C.
pub const ROSENHOLTZ_SMITH_1949: Source = Source {
    citation: "Rosenholtz J.L., Smith D.T. (1949). Linear thermal expansion of calcite, var. \
               Iceland spar, and Yule marble. Am. Mineral. 34, 846–854. Table 1, mean over \
               20–100 °C.",
    locator: "https://msaweb.org/AmMin/AM34/AM34_846.pdf",
};

/// Diment & Pratt (1988), theoretical calcite density.
pub const DIMENT_PRATT_1988: Source = Source {
    citation: "Diment W.H., Pratt H.R. (1988). Thermal conductivity of some rock-forming \
               minerals: a tabulation. USGS Open-File Report 88-690, Table 1 (calcite, \
               theoretical density 2.712 g cm⁻³).",
    locator: "https://pubs.usgs.gov/of/1988/0690/report.pdf",
};

/// Duffy & Anderson (1989), olivine density at X_Fe = 0.
pub const DUFFY_ANDERSON_1989: Source = Source {
    citation: "Duffy T.S., Anderson D.L. (1989). Seismic velocities in mantle minerals and the \
               mineralogy of the upper mantle. J. Geophys. Res. 94(B2), 1895–1912; olivine \
               density 3.222 + 1.182 X_Fe g cm⁻³, evaluated at X_Fe = 0.",
    locator: "https://authors.library.caltech.edu/records/v1ca8-zj672",
};

/// α-quartz, SiO₂ (trigonal, class 32), synthetic crystals at 30 °C.
pub fn alpha_quartz() -> Mineral {
    let stiffness = Anisotropic::trigonal(
        gpa(86.76),
        gpa(6.868),
        gpa(11.85),
        gpa(-18.02),
        gpa(105.46),
        gpa(58.14),
    )
    .expect("published quartz constants are stable");
    Mineral {
        name: "alpha-quartz",
        formula: "SiO2",
        system: CrystalSystem::Trigonal,
        stiffness,
        stiffness_source: OGI_2006,
        temperature: ThermodynamicTemperature::new::<kelvin>(303.15),
        density: Measured {
            value: kgm3(2644.67),
            // SD 0.049 % across the 17 specimens.
            sigma: Some(kgm3(2644.67 * 0.049e-2)),
            source: OGI_2006,
        },
        conductivity: Some((
            Measured {
                value: wmk(24.36 * MILLICAL_CM_S_K),
                sigma: None,
                source: BIRCH_CLARK_1940_QUARTZ,
            },
            Measured {
                value: wmk(14.62 * MILLICAL_CM_S_K),
                sigma: None,
                source: BIRCH_CLARK_1940_QUARTZ,
            },
        )),
        expansion: Some((
            Measured {
                value: per_k(7.43e-6),
                sigma: None,
                source: KOSINSKI_1992,
            },
            Measured {
                value: per_k(13.55e-6),
                sigma: None,
                source: KOSINSKI_1992,
            },
        )),
        molar_mass: Some(Measured {
            value: gmol(60.084),
            sigma: None,
            source: ROBIE_HEMINGWAY_1995,
        }),
        cell: Some(UnitCell::hexagonal(
            Length::new::<angstrom>(4.9137),
            Length::new::<angstrom>(5.4047),
            3.0,
            KIHARA_1990,
        )),
    }
}

/// Calcite, CaCO₃ (trigonal, class −3m), ambient conditions. Uncertainties
/// of the constants (GPa): C11 0.7, C33 1.8, C44 0.5, C12 1.1, C13 0.9,
/// C14 0.2 (Chen et al. 2001).
///
/// The density is the theoretical (X-ray) density tabulated by Diment &
/// Pratt (1988).
pub fn calcite() -> Mineral {
    let stiffness = Anisotropic::trigonal(
        gpa(149.4),
        gpa(57.9),
        gpa(53.5),
        gpa(-20.0),
        gpa(85.2),
        gpa(34.1),
    )
    .expect("published calcite constants are stable");
    Mineral {
        name: "calcite",
        formula: "CaCO3",
        system: CrystalSystem::Trigonal,
        stiffness,
        stiffness_source: CHEN_2001,
        temperature: ThermodynamicTemperature::new::<kelvin>(298.15),
        density: Measured {
            value: kgm3(2712.0),
            sigma: None,
            source: DIMENT_PRATT_1988,
        },
        conductivity: None,
        expansion: Some((
            Measured {
                value: per_k(23.58e-6),
                sigma: None,
                source: ROSENHOLTZ_SMITH_1949,
            },
            Measured {
                value: per_k(-5.22e-6),
                sigma: None,
                source: ROSENHOLTZ_SMITH_1949,
            },
        )),
        molar_mass: Some(Measured {
            value: gmol(100.087),
            sigma: None,
            source: ROBIE_HEMINGWAY_1995,
        }),
        cell: None,
    }
}

/// Forsterite, Mg₂SiO₄ (orthorhombic, Pbnm setting), zero pressure, room
/// temperature.
pub fn forsterite() -> Mineral {
    let stiffness = Anisotropic::orthorhombic([
        gpa(328.4),
        gpa(199.8),
        gpa(235.3),
        gpa(65.15),
        gpa(81.20),
        gpa(80.88),
        gpa(63.9),
        gpa(68.8),
        gpa(73.8),
    ])
    .expect("published forsterite constants are stable");
    Mineral {
        name: "forsterite",
        formula: "Mg2SiO4",
        system: CrystalSystem::Orthorhombic,
        stiffness,
        stiffness_source: DA_SILVA_1997,
        temperature: ThermodynamicTemperature::new::<kelvin>(298.15),
        density: Measured {
            value: kgm3(3222.0),
            sigma: None,
            source: DUFFY_ANDERSON_1989,
        },
        conductivity: None,
        expansion: None,
        molar_mass: None,
        cell: None,
    }
}

/// Halite, NaCl (cubic, Fm3m), adiabatic constants at 25 °C.
pub fn halite() -> Mineral {
    let stiffness = Anisotropic::cubic(gpa(49.34), gpa(12.93), gpa(12.78))
        .expect("published NaCl constants are stable");
    Mineral {
        name: "halite",
        formula: "NaCl",
        system: CrystalSystem::Cubic,
        stiffness,
        stiffness_source: CHANG_1965,
        temperature: ThermodynamicTemperature::new::<kelvin>(298.15),
        density: Measured {
            value: kgm3(2162.0),
            sigma: None,
            source: CHANG_1965,
        },
        conductivity: None,
        expansion: None,
        molar_mass: Some(Measured {
            value: gmol(58.442),
            sigma: None,
            source: ROBIE_HEMINGWAY_1995,
        }),
        cell: None,
    }
}

/// All minerals in the database.
pub fn minerals() -> Vec<Mineral> {
    vec![alpha_quartz(), calcite(), forsterite(), halite()]
}

/// Mechanical properties of an intact rock measured in the laboratory.
#[derive(Debug, Clone)]
pub struct Rock {
    /// Rock name and locality.
    pub name: &'static str,
    /// Bulk density.
    pub density: Measured<MassDensity>,
    /// Static Young's modulus (tangent, uniaxial compression).
    pub young_modulus: Measured<Pressure>,
    /// Static Poisson's ratio (dimensionless).
    pub poisson_ratio: Measured<f64>,
    /// Laboratory P-wave speed.
    pub vp: Measured<Velocity>,
    /// Laboratory S-wave speed.
    pub vs: Measured<Velocity>,
    /// Uniaxial compressive strength.
    pub ucs: Measured<Pressure>,
    /// Crack-initiation stress σ_ci (onset of stable microcracking).
    pub crack_initiation: Measured<Pressure>,
    /// Crack-damage stress σ_cd (onset of unstable crack growth).
    pub crack_damage: Measured<Pressure>,
}

impl Rock {
    /// Static isotropic elasticity from E and ν.
    pub fn static_elasticity(&self) -> Isotropic {
        Isotropic::from_young_poisson(self.young_modulus.value, self.poisson_ratio.value)
            .expect("measured moduli are stable")
    }
    /// Dynamic isotropic elasticity from ρ, V_P and V_S. For cracked rock the
    /// dynamic and static moduli differ (Mavko et al. 2020, §7.1); both are
    /// kept so that callers choose the one their loading rate calls for.
    pub fn dynamic_elasticity(&self) -> Isotropic {
        Isotropic::from_wave_speeds(self.density.value, self.vp.value, self.vs.value)
            .expect("measured wave speeds are stable")
    }
}

/// Eberhardt, Stead & Stimpson (1999).
pub const EBERHARDT_1999: Source = Source {
    citation: "Eberhardt E., Stead D., Stimpson B. (1999). Effects of sample disturbance on the \
               stress-induced microfracturing characteristics of brittle rock. Can. Geotech. J. \
               36, 239–250. Tables 4–6, 130 m level of the URL, means ± SD (E, ν: n = 20).",
    locator: "https://www.eoas.ubc.ca/personal/erik/e-papers/99EE_CGJ.pdf",
};

/// Szczepanik, Milne, Kostakis & Eberhardt (2003).
pub const SZCZEPANIK_2003: Source = Source {
    citation: "Szczepanik Z., Milne D., Kostakis K., Eberhardt E. (2003). Long term laboratory \
               strength tests in hard rock. ISRM 2003 – Technology Roadmap for Rock Mechanics, \
               SAIMM, 1179–1184. Table I (after Eberhardt et al. 1998), 130 m level, n = 20.",
    locator: "https://www.eoas.ubc.ca/personal/erik/e-papers/03EE_ISRMCongress-RockStrength.pdf",
};

/// Lac du Bonnet pink granite, AECL Underground Research Laboratory,
/// Manitoba, 130 m level (low in-situ stress, little sampling damage).
pub fn lac_du_bonnet_granite() -> Rock {
    let mpa = |v: f64| Pressure::new::<megapascal>(v);
    let ms = |v: f64| Velocity::new::<meter_per_second>(v);
    fn m<Q>(value: Q, sigma: Option<Q>, source: Source) -> Measured<Q> {
        Measured {
            value,
            sigma,
            source,
        }
    }
    Rock {
        name: "Lac du Bonnet granite (URL, 130 m level)",
        density: m(kgm3(2620.0), Some(kgm3(10.0)), EBERHARDT_1999),
        young_modulus: m(gpa(66.5), Some(gpa(3.0)), EBERHARDT_1999),
        poisson_ratio: Measured {
            value: 0.31,
            sigma: Some(0.04),
            source: EBERHARDT_1999,
        },
        vp: m(ms(4885.0), Some(ms(190.0)), EBERHARDT_1999),
        vs: m(ms(3030.0), Some(ms(115.0)), EBERHARDT_1999),
        ucs: m(mpa(206.9), None, SZCZEPANIK_2003),
        crack_initiation: m(mpa(81.5), Some(mpa(3.7)), EBERHARDT_1999),
        crack_damage: m(mpa(156.0), Some(mpa(13.2)), EBERHARDT_1999),
    }
}

/// All rocks in the database.
pub fn rocks() -> Vec<Rock> {
    vec![lac_du_bonnet_granite()]
}

/// A measured mode I fracture toughness K_IC.
///
/// K_IC has units of Pa·m^½, for which `worldsim-units` has no quantity
/// type; values are stored in SI (Pa·m^½) as plain `f64`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FractureToughness {
    /// Rock name and locality as printed by the source.
    pub rock: &'static str,
    /// Mean K_IC in Pa·m^½.
    pub k_ic: f64,
    /// The "±" printed next to the mean, in Pa·m^½. The source does not
    /// define the statistic, so it is not labelled a standard deviation.
    pub scatter: f64,
    /// Number of specimens.
    pub tests: u32,
    /// Test method and conditions.
    pub method: &'static str,
    /// Where it comes from.
    pub source: Source,
}

const BACKERS_2004: Source = Source {
    citation: "Backers, T. (2004). Fracture Toughness Determination and Micromechanics of \
               Rock Under Mode I and Mode II Loading. Dr. rer. nat. dissertation, \
               Universität Potsdam (GFZ Potsdam). Tab. 4-2, p. 24.",
    locator: "https://publishup.uni-potsdam.de/files/210/backers.pdf",
};

/// ISRM Chevron Bend, ambient laboratory conditions, no confining pressure;
/// K_IC corrected for non-linearity with the plasticity factor p (ISRM
/// 1988), which the thesis tabulates as K_IC.
const BACKERS_METHOD: &str = "ISRM Chevron Bend (CB), ambient, non-linearity corrected (K_cIC)";

/// Mode I fracture toughness of six rocks measured by Backers (2004),
/// Table 4-2. For Flechtingen sandstone the thesis text (Sec. 4.2.2)
/// states the uncorrected value is 0.66 ± 0.03 MPa·m^½ and the corrected
/// one 1.15 ± 0.05, which is the value tabulated; the other rows are the
/// same corrected quantity.
pub fn fracture_toughness_backers_2004() -> Vec<FractureToughness> {
    let row = |rock, k: f64, pm: f64, n| FractureToughness {
        rock,
        k_ic: k * 1e6,
        scatter: pm * 1e6,
        tests: n,
        method: BACKERS_METHOD,
        source: BACKERS_2004,
    };
    vec![
        row("Äspö diorite (Sweden)", 3.83, 0.03, 4),
        row("Aue granite (Germany)", 1.60, 0.13, 5),
        row("Mizunami granite (Japan)", 2.38, 0.12, 6),
        row("Carrara marble (Italy)", 2.44, 0.07, 5),
        row("Flechtingen sandstone (Germany)", 1.15, 0.05, 5),
        row("Rüdersdorf limestone (Germany)", 1.12, 0.06, 4),
    ]
}
