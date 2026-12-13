//! Aerosol optical properties on the g points of a k-distribution, as
//! ECMWF's ecRad "general aerosol optics" with the IFS cycle 50R1 aerosol
//! scheme (ecRad commit 646ee28, `radiation_aerosol_optics.F90`).
//!
//! The vendored table (`data/aerosols/ifs_50r1.txt`, from ecRad's
//! `aerosol_ifs_50R1.nc`, made with ECMWF's ecaerrad 1.20) gives the mass
//! extinction coefficient k_e (m² kg⁻¹), single-scattering albedo ω and
//! asymmetry factor g on 331 wavenumbers, for hydrophobic species and, in
//! 12 relative-humidity bins, for hydrophilic ones (Mie theory with the
//! size distributions and refractive indices of the sources listed in
//! the file: OPAC sea salt and organics, GACP sulfate, Woodward 2001 dust,
//! OPAC black carbon, Palmer & Williams 1975 stratospheric sulfate). The
//! species and their sources are those of Bozzo et al., Geosci. Model Dev.
//! 13, 1007 (2020).
//!
//! Spectral averaging onto g point i with the mapping matrix M of
//! [`CkdModel::spectral_mapping`] (ecRad `calc_mapping`), weighted by
//! extinction and scattering ("thin averaging"):
//! k̄_e = Σ M_ij k_e,j, ω̄ = Σ M_ij k_e,j ω_j / k̄_e,
//! ḡ = Σ M_ij k_e,j ω_j g_j / (k̄_e ω̄).
//! Layer optical depth τ = k̄_e m Δp/g with m the mass mixing ratio.
//! Hydrophilic species use the bin whose lower bound is the largest one
//! below the layer's relative humidity (ecRad `calc_rh_index`).
//!
//! Model card: `docs/models/aerosol-optics.md`.

use std::sync::OnceLock;

use crate::ckd_model::CkdModel;

/// One species of the table: [rh][wavenumber] (one RH row if hydrophobic).
#[derive(Debug, Clone)]
pub struct Species {
    /// Index of the species in the source file (1-based).
    pub index: usize,
    /// Description from the source file.
    pub description: String,
    /// Whether the properties depend on relative humidity.
    pub hydrophilic: bool,
    /// Mass extinction coefficient, m² kg⁻¹.
    pub mass_extinction: Vec<f64>,
    /// Single-scattering albedo.
    pub ssa: Vec<f64>,
    /// Asymmetry factor.
    pub asymmetry: Vec<f64>,
}

/// A spectral aerosol optics table.
#[derive(Debug, Clone)]
pub struct AerosolTable {
    /// Wavenumbers, cm⁻¹.
    pub wavenumber: Vec<f64>,
    /// Lower bounds of the relative-humidity bins (0–1).
    pub rh_lower: Vec<f64>,
    /// Species.
    pub species: Vec<Species>,
}

impl AerosolTable {
    /// Parses the layout of `tools/radiation/gen_aerosol_optics.py`.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut t = AerosolTable {
            wavenumber: vec![],
            rh_lower: vec![],
            species: vec![],
        };
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let (tag, rest) = line.split_once(' ').ok_or("empty line")?;
            let nums = |skip: usize| -> Result<Vec<f64>, String> {
                rest.split_whitespace()
                    .skip(skip)
                    .map(|x| x.parse::<f64>().map_err(|e| e.to_string()))
                    .collect()
            };
            match tag {
                "wavenumber" => t.wavenumber = nums(1)?,
                "rh_lower" => t.rh_lower = nums(1)?,
                "hydrophobic" | "hydrophilic" => {
                    let (i, d) = rest.split_once(' ').ok_or("bad species line")?;
                    t.species.push(Species {
                        index: i.parse().map_err(|_| "bad index")?,
                        description: d.to_string(),
                        hydrophilic: tag == "hydrophilic",
                        mass_extinction: vec![],
                        ssa: vec![],
                        asymmetry: vec![],
                    });
                }
                "mass_extinction" | "single_scattering_albedo" | "asymmetry" => {
                    let s = t.species.last_mut().ok_or("property before species")?;
                    let skip = if s.hydrophilic { 2 } else { 1 };
                    let v = nums(skip)?;
                    let n = t.wavenumber.len() * if s.hydrophilic { t.rh_lower.len() } else { 1 };
                    if v.len() != n {
                        return Err(format!("{tag}: {} values, expected {n}", v.len()));
                    }
                    match tag {
                        "mass_extinction" => s.mass_extinction = v,
                        "single_scattering_albedo" => s.ssa = v,
                        _ => s.asymmetry = v,
                    }
                }
                _ => return Err(format!("unknown record {tag}")),
            }
        }
        Ok(t)
    }

    /// The vendored IFS cycle 50R1 table.
    pub fn ifs_50r1() -> &'static AerosolTable {
        static T: OnceLock<AerosolTable> = OnceLock::new();
        T.get_or_init(|| {
            AerosolTable::parse(include_str!("../data/aerosols/ifs_50r1.txt"))
                .expect("vendored aerosol table")
        })
    }

    /// The species with source index `index`.
    pub fn find(&self, hydrophilic: bool, index: usize) -> &Species {
        self.species
            .iter()
            .find(|s| s.hydrophilic == hydrophilic && s.index == index)
            .expect("species not in the table")
    }
}

/// The 13 aerosol classes of the IFS (cycle 50R1) and the optical model of
/// each, as `(name, hydrophilic, index in the source file)`
/// (`i_aerosol_type_map = -1, -2, -3, 7, 8, 9, -4, 10, 11, 11, -5, 10, 20`).
pub const IFS_CLASSES: [(&str, bool, usize); 13] = [
    ("sea salt, 0.03–0.5 µm", true, 1),
    ("sea salt, 0.5–5 µm", true, 2),
    ("sea salt, 5–20 µm", true, 3),
    ("desert dust, 0.03–0.55 µm", false, 7),
    ("desert dust, 0.55–0.9 µm", false, 8),
    ("desert dust, 0.9–20 µm", false, 9),
    ("hydrophilic organic matter", true, 4),
    ("hydrophobic organic matter", false, 10),
    ("black carbon (hydrophilic)", false, 11),
    ("black carbon (hydrophobic)", false, 11),
    ("ammonium sulfate", true, 5),
    ("tropospheric background organics", false, 10),
    ("stratospheric sulfate", false, 20),
];

/// Per-g-point optics of one class: [rh][g] (one row if hydrophobic).
#[derive(Debug, Clone)]
struct ClassOptics {
    hydrophilic: bool,
    mass_extinction: Vec<f64>,
    ssa: Vec<f64>,
    asymmetry: Vec<f64>,
}

/// Aerosol optics of the [`IFS_CLASSES`] on the g points of a model.
#[derive(Debug, Clone)]
pub struct AerosolOptics {
    ng: usize,
    rh_lower: Vec<f64>,
    classes: Vec<ClassOptics>,
}

impl AerosolOptics {
    /// Averages `table` onto the g points of `model` for the IFS classes.
    pub fn new(table: &AerosolTable, model: &CkdModel) -> Self {
        let mapping = model.spectral_mapping(&table.wavenumber);
        let ng = model.n_g();
        let nw = table.wavenumber.len();
        let classes = IFS_CLASSES
            .iter()
            .map(|&(_, philic, index)| {
                let s = table.find(philic, index);
                let nrh = if philic { table.rh_lower.len() } else { 1 };
                let mut c = ClassOptics {
                    hydrophilic: philic,
                    mass_extinction: vec![0.0; nrh * ng],
                    ssa: vec![0.0; nrh * ng],
                    asymmetry: vec![0.0; nrh * ng],
                };
                for r in 0..nrh {
                    let row = r * nw..(r + 1) * nw;
                    let (e, w, a) = (
                        &s.mass_extinction[row.clone()],
                        &s.ssa[row.clone()],
                        &s.asymmetry[row],
                    );
                    for (g, m) in mapping.iter().enumerate() {
                        let ext: f64 = (0..nw).map(|j| m[j] * e[j]).sum();
                        let scat: f64 = (0..nw).map(|j| m[j] * e[j] * w[j]).sum();
                        let scat_g: f64 = (0..nw).map(|j| m[j] * e[j] * w[j] * a[j]).sum();
                        c.mass_extinction[r * ng + g] = ext;
                        c.ssa[r * ng + g] = scat / ext;
                        c.asymmetry[r * ng + g] = scat_g / scat;
                    }
                }
                c
            })
            .collect();
        Self {
            ng,
            rh_lower: table.rh_lower.clone(),
            classes,
        }
    }

    /// Number of g points.
    pub fn n_g(&self) -> usize {
        self.ng
    }

    /// Relative-humidity bin (0-based) of relative humidity `rh` (0–1).
    pub fn rh_index(&self, rh: f64) -> usize {
        let n = self.rh_lower.len();
        if rh > self.rh_lower[n - 1] {
            return n - 1;
        }
        let mut i = 0;
        while rh > self.rh_lower[i + 1] {
            i += 1;
        }
        i
    }

    /// (k_e m² kg⁻¹, ω, g) of IFS class `class` in RH bin `irh` at g point
    /// `g`.
    pub fn properties(&self, class: usize, irh: usize, g: usize) -> (f64, f64, f64) {
        let c = &self.classes[class];
        let i = if c.hydrophilic { irh * self.ng + g } else { g };
        (c.mass_extinction[i], c.ssa[i], c.asymmetry[i])
    }

    /// Extinction, scattering and scattering × asymmetry optical depths
    /// of a layer at g point `g`: `mixing_ratio[c]` the mass mixing ratio
    /// (kg kg⁻¹) of class c, `air_mass` the layer's air mass per area
    /// Δp/g (kg m⁻²), `irh` its RH bin.
    pub fn layer(&self, g: usize, mixing_ratio: &[f64], irh: usize, air_mass: f64) -> [f64; 3] {
        assert_eq!(mixing_ratio.len(), self.classes.len());
        let mut out = [0.0; 3];
        for (c, &m) in mixing_ratio.iter().enumerate() {
            if m <= 0.0 {
                continue;
            }
            let (e, w, a) = self.properties(c, irh, g);
            let od = air_mass * m * e;
            out[0] += od;
            out[1] += od * w;
            out[2] += od * w * a;
        }
        out
    }
}

/// Relative humidity with respect to liquid water as ecRad computes it for
/// the aerosol bins: q / q_s with q_s = min(1, 0.622 e_s/p) and
/// e_s = 611 exp(17.269 (T − 273.16)/(T − 35.86)) Pa (the Tetens (1930)
/// formula in the form of Murray, J. Appl. Meteorol. 6, 203 (1967)).
pub fn relative_humidity(q: f64, pressure: f64, temperature: f64) -> f64 {
    let e_s = 611.0 * (17.269 * (temperature - 273.16) / (temperature - 35.86)).exp();
    q / (0.622 * e_s / pressure).min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_parses_with_the_ifs_species() {
        let t = AerosolTable::ifs_50r1();
        assert_eq!(t.wavenumber.len(), 331);
        assert_eq!(t.rh_lower.len(), 12);
        assert_eq!(t.species.len(), 11);
        assert!(t.find(true, 1).description.starts_with("Sea salt, bin 1"));
        assert!(t.find(false, 11).description.starts_with("Black carbon"));
        for s in &t.species {
            for (&w, &g) in s.ssa.iter().zip(&s.asymmetry) {
                assert!((0.0..=1.0).contains(&w) && (-1.0..=1.0).contains(&g));
            }
            assert!(s.mass_extinction.iter().all(|&e| e >= 0.0));
        }
    }

    /// Spectrally constant properties are preserved by the averaging, and
    /// properties of each g point lie within the range of the table.
    #[test]
    fn averaging_preserves_constants_and_bounds() {
        let t = AerosolTable::ifs_50r1();
        for m in [CkdModel::lw_climate(), CkdModel::sw_climate()] {
            let mut c = t.clone();
            for s in &mut c.species {
                s.mass_extinction.iter_mut().for_each(|x| *x = 3.0);
                s.ssa.iter_mut().for_each(|x| *x = 0.9);
                s.asymmetry.iter_mut().for_each(|x| *x = 0.7);
            }
            let o = AerosolOptics::new(&c, m);
            for cl in 0..13 {
                for g in 0..o.n_g() {
                    let (e, w, a) = o.properties(cl, 11, g);
                    assert!((e - 3.0).abs() < 1e-12 && (w - 0.9).abs() < 1e-12);
                    assert!((a - 0.7).abs() < 1e-12);
                }
            }
            let o = AerosolOptics::new(t, m);
            for (cl, &(_, philic, index)) in IFS_CLASSES.iter().enumerate() {
                let s = t.find(philic, index);
                let max = s.mass_extinction.iter().cloned().fold(0.0, f64::max);
                for g in 0..o.n_g() {
                    let (e, w, a) = o.properties(cl, 0, g);
                    assert!(e >= 0.0 && e <= max * (1.0 + 1e-12));
                    assert!((0.0..=1.0).contains(&w) && (-1.0..=1.0).contains(&a));
                }
            }
        }
    }

    /// Known physics in the table: sea salt grows with humidity (extinction
    /// per dry mass rises steeply above 80 % RH), black carbon absorbs
    /// strongly in the visible, sulfate barely absorbs, and the visible
    /// extinction of fine dust exceeds that of coarse dust per unit mass.
    #[test]
    fn known_aerosol_behaviour() {
        let o = AerosolOptics::new(AerosolTable::ifs_50r1(), CkdModel::sw_climate());
        let m = CkdModel::sw_climate();
        // The g point with the most solar flux near 0.55 µm (18182 cm⁻¹).
        let mapping = m.spectral_mapping(&[18_181.8]);
        let g = (0..o.n_g())
            .max_by(|&a, &b| mapping[a][0].partial_cmp(&mapping[b][0]).unwrap())
            .unwrap();
        let dry = o.properties(1, o.rh_index(0.3), g).0;
        let wet = o.properties(1, o.rh_index(0.96), g).0;
        assert!(wet > 3.0 * dry, "{dry} {wet}");
        assert!(o.properties(9, 0, g).1 < 0.4);
        assert!(o.properties(10, o.rh_index(0.5), g).1 > 0.99);
        assert!(o.properties(3, 0, g).0 > o.properties(5, 0, g).0);
    }

    #[test]
    fn relative_humidity_bins() {
        let o = AerosolOptics::new(AerosolTable::ifs_50r1(), CkdModel::sw_climate());
        assert_eq!(o.rh_index(0.0), 0);
        assert_eq!(o.rh_index(0.05), 0);
        assert_eq!(o.rh_index(0.15), 1);
        assert_eq!(o.rh_index(0.82), 8);
        assert_eq!(o.rh_index(0.97), 11);
        assert_eq!(o.rh_index(1.5), 11);
        // Saturation vapour pressure at 20 °C, 2.34 kPa (2.339 kPa from
        // IAPWS); q at saturation gives RH 1.
        let p = 100_000.0;
        let e = 611.0 * (17.269f64 * 20.0 / (293.15 - 35.86)).exp();
        assert!((e - 2339.0).abs() < 5.0, "{e}");
        assert!((relative_humidity(0.622 * e / p, p, 293.16) - 1.0).abs() < 1e-3);
    }
}
