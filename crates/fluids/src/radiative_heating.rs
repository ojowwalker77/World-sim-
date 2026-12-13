//! Radiative heating of the global atmosphere core: an adapter that runs
//! [`worldsim_radiation::column::ColumnRadiation`] in every column of a
//! [`crate::primitive::PrimitiveEquations`] model as a
//! [`ColumnForcing`].
//!
//! ```text
//! p_{k+½} = σ_{k+½} p_s                         (half-level pressures)
//! dT/dt_k = (g / c_p,m,k) (F_net(k+½) − F_net(k−½)) / (p_{k+½} − p_{k−½})
//! F_net = F_up − F_down                          (shortwave + longwave)
//! ```
//!
//! The layer heat capacity passed to the radiation is the model's
//! c_p,m = c_p(1 + (δ − 1)q), so the energy the radiation deposits is the
//! energy the model gains: ∫ c_p,m Ṫ Δp/g = net flux into the column.
//! Sunlight is the exact time mean of cos θ₀ over
//! [t, t + averaging] ([`solar::mean_cos_zenith`]), starting from the
//! Julian date of model time zero. The surface skin temperature, albedo
//! and emissivity come from the coupled surface
//! ([`crate::primitive::PrimitiveEquations::set_surface`]) when there is
//! one, otherwise from the prescribed values given here. The surface
//! fluxes (SW and LW, up and down) at the surface and at the top of the
//! atmosphere are reported in the surface exchange.
//!
//! With [`RadiativeHeating::with_clouds`] the model's clouds enter the
//! radiation: cloud fraction and grid-mean liquid and ice water paths per
//! layer from [`XuRandall`] (`cloud_cover.rs`), effective radii diagnosed
//! as in the IFS ([`effective_radius::diagnose`]: Martin et al. 1994
//! droplets, Sun 2001 ice), the fractional standard deviation of in-cloud
//! water 1.0 and the overlap decorrelation length of Shonk et al. (2010),
//! L = 2.899 − 0.02759 |φ/°| km; the all-sky solver is ecRad's
//! Tripleclouds ([`ColumnRadiation::compute_all_sky`]). Cloud optics need
//! the CKD gas optics; the grey models have none.
//!
//! Model card: `docs/models/primitive-equations.md` (radiation section).

use crate::cloud_cover::XuRandall;
use crate::primitive::{ColumnForcing, ColumnState, ColumnTendency, Roughness};
use worldsim_radiation::column::{
    Clouds, Column, ColumnOutput, ColumnRadiation, Gases, LongwaveOptics, ShortwaveOptics, Surface,
    Workspace,
};
use worldsim_radiation::effective_radius::{self, DropletSource};
use worldsim_radiation::solar;

type SurfaceTemperature = Box<dyn Fn(f64, f64) -> f64 + Send + Sync>;
type OzoneProfile = Box<dyn Fn(f64, f64) -> f64 + Send + Sync>;
type LandFraction = Box<dyn Fn(f64, f64) -> f64 + Send + Sync>;

/// Fractional standard deviation of in-cloud water content (ECMWF IFS up
/// to cycle 45R1; Hogan & Bozzo 2018).
pub const CLOUD_FRACTIONAL_STD: f64 = 1.0;

/// Overlap decorrelation length at latitude `lat` (rad), m: Shonk et al.
/// (Q. J. R. Meteorol. Soc. 136, 1191 (2010)), L = 2.899 − 0.02759 |φ/°| km.
pub fn decorrelation_length(lat: f64) -> f64 {
    (2.899 - 0.027_59 * lat.to_degrees().abs()) * 1.0e3
}

/// How the radiation sees the model's clouds.
struct CloudRadiation {
    cover: XuRandall,
    land_fraction: Option<LandFraction>,
    ccn: Option<f64>,
}

/// Radiative heating as column physics for the primitive-equation core.
pub struct RadiativeHeating<L: LongwaveOptics, S: ShortwaveOptics> {
    /// The column radiation solver and its optics.
    pub radiation: ColumnRadiation<L, S>,
    /// Julian date (UT) of model time zero.
    pub epoch_julian_date: f64,
    /// Averaging interval of the solar zenith angle, s (normally the time
    /// step or the radiation call interval).
    pub averaging: f64,
    /// Surface radiative properties.
    pub surface: Surface,
    /// Well-mixed CO₂, CH₄, N₂O volume mixing ratios, mol mol⁻¹.
    pub well_mixed: [f64; 3],
    surface_temperature: SurfaceTemperature,
    ozone: Option<OzoneProfile>,
    clouds: Option<CloudRadiation>,
}

impl<L: LongwaveOptics, S: ShortwaveOptics> std::fmt::Debug for RadiativeHeating<L, S> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RadiativeHeating")
            .field("epoch_julian_date", &self.epoch_julian_date)
            .field("averaging", &self.averaging)
            .field("surface", &self.surface)
            .field("well_mixed", &self.well_mixed)
            .finish_non_exhaustive()
    }
}

impl<L: LongwaveOptics, S: ShortwaveOptics> RadiativeHeating<L, S> {
    /// Radiation with the given solver, epoch (Julian date of model time
    /// zero), zenith-angle averaging interval (s), surface properties and
    /// prescribed surface skin temperature `t_surface(lat, lon)` (K).
    /// Gas amounts start at zero; set them with
    /// [`RadiativeHeating::with_gases`].
    pub fn new(
        radiation: ColumnRadiation<L, S>,
        epoch_julian_date: f64,
        averaging: f64,
        surface: Surface,
        t_surface: impl Fn(f64, f64) -> f64 + Send + Sync + 'static,
    ) -> Self {
        assert!(averaging > 0.0, "averaging interval must be positive");
        Self {
            radiation,
            epoch_julian_date,
            averaging,
            surface,
            well_mixed: [0.0; 3],
            surface_temperature: Box::new(t_surface),
            ozone: None,
            clouds: None,
        }
    }

    /// Sets CO₂, CH₄, N₂O (mol mol⁻¹) and the ozone profile
    /// `o3(p, lat)` (mol mol⁻¹ at pressure p in Pa).
    pub fn with_gases(
        mut self,
        co2: f64,
        ch4: f64,
        n2o: f64,
        o3: impl Fn(f64, f64) -> f64 + Send + Sync + 'static,
    ) -> Self {
        self.well_mixed = [co2, ch4, n2o];
        self.ozone = Some(Box::new(o3));
        self
    }

    /// Lets the model's clouds (cloud water and ice, [`XuRandall`] cover)
    /// shade and trap radiation. Droplet effective radii need where the
    /// droplets form: `land_fraction(lat, lon)` (0–1) if given; otherwise
    /// the coupled surface's roughness (open water counts as sea, any other
    /// surface as land), and sea without a surface. `ccn` (cm⁻³) overrides
    /// the IFS defaults (50 over sea, 900 over land).
    pub fn with_clouds(
        mut self,
        cover: XuRandall,
        land_fraction: Option<Box<dyn Fn(f64, f64) -> f64 + Send + Sync>>,
        ccn: Option<f64>,
    ) -> Self {
        self.clouds = Some(CloudRadiation {
            cover,
            land_fraction,
            ccn,
        });
        self
    }

    /// Fluxes and heating rates of one model column (diagnostics).
    pub fn column_output(&self, col: &ColumnState) -> ColumnOutput {
        let nk = col.sigma.len();
        let p_half: Vec<f64> = col.sigma_half.iter().map(|s| s * col.ps).collect();
        let o3: Vec<f64> = match &self.ozone {
            Some(f) => col.sigma.iter().map(|s| f(s * col.ps, col.lat)).collect(),
            None => Vec::new(),
        };
        let jd1 = self.epoch_julian_date + col.time / 86_400.0;
        let jd2 = jd1 + self.averaging / 86_400.0;
        let sun = solar::mean_cos_zenith(jd1, jd2, col.lat, col.lon);
        let column = Column {
            p_half: &p_half,
            t_layer: col.t,
            t_half: None,
            t_surface: match col.surface {
                Some(s) => s.t_skin,
                None => (self.surface_temperature)(col.lat, col.lon),
            },
            cp: col.cp,
            gravity: col.gravity,
            q_vapour: col.q,
            gases: Gases {
                co2: self.well_mixed[0],
                ch4: self.well_mixed[1],
                n2o: self.well_mixed[2],
                o3: &o3,
            },
            surface: match col.surface {
                Some(s) => Surface {
                    albedo_direct: s.albedo_direct,
                    albedo_diffuse: s.albedo_diffuse,
                    emissivity: s.emissivity,
                },
                None => self.surface,
            },
            cos_zenith: sun.cos_zenith_sunlit,
            toa_solar_flux: sun.normal_flux * sun.sunlit_fraction,
        };
        let mut ws = Workspace::new(nk);
        let mut out = ColumnOutput::new(nk);
        let cloudy = self.clouds.as_ref().and_then(|c| {
            let layers = c.cover.column(col);
            layers
                .fraction
                .iter()
                .any(|f| *f > 0.0)
                .then_some((c, layers))
        });
        match cloudy {
            None => self.radiation.compute(&column, &mut ws, &mut out),
            Some((c, layers)) => {
                let land = match (&c.land_fraction, col.surface) {
                    (Some(f), _) => f(col.lat, col.lon),
                    (None, Some(s)) => match s.roughness {
                        Roughness::Ocean { .. } => 0.0,
                        Roughness::Fixed { .. } => 1.0,
                    },
                    (None, None) => 0.0,
                };
                let source = DropletSource {
                    land_fraction: land,
                    ccn: c.ccn,
                };
                let (re_liquid, re_ice) = effective_radius::diagnose(
                    &column,
                    &layers.fraction,
                    &layers.liquid_water_path,
                    &layers.ice_water_path,
                    &source,
                    col.lat.sin(),
                );
                let clouds = Clouds {
                    fraction: &layers.fraction,
                    liquid_water_path: &layers.liquid_water_path,
                    ice_water_path: &layers.ice_water_path,
                    liquid_effective_radius: &re_liquid,
                    ice_effective_radius: &re_ice,
                    fractional_std: CLOUD_FRACTIONAL_STD,
                    decorrelation_length: decorrelation_length(col.lat),
                };
                self.radiation
                    .compute_all_sky(&column, &clouds, &mut ws, &mut out);
            }
        }
        out
    }
}

impl<L: LongwaveOptics, S: ShortwaveOptics> ColumnForcing for RadiativeHeating<L, S> {
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency) {
        let r = self.column_output(col);
        for k in 0..col.sigma.len() {
            out.dt[k] += r.dtdt_sw[k] + r.dtdt_lw[k];
        }
        let k = col.sigma.len();
        out.surface.sw_down += r.sw_down[k];
        out.surface.sw_up += r.sw_up[k];
        out.surface.lw_down += r.lw_down[k];
        out.surface.lw_up += r.lw_up[k];
        out.surface.toa_sw_down += r.sw_down[0];
        out.surface.toa_sw_up += r.sw_up[0];
        out.surface.toa_lw_down += r.lw_down[0];
        out.surface.toa_lw_up += r.lw_up[0];
    }
}

/// Net downward flux absorbed by the atmosphere of a column, W m⁻²: net
/// downward (shortwave + longwave) at the top minus that at the surface.
pub fn atmospheric_absorption(out: &ColumnOutput) -> f64 {
    let k = out.sw_up.len() - 1;
    let down = |i: usize| out.sw_down[i] - out.sw_up[i] + out.lw_down[i] - out.lw_up[i];
    down(0) - down(k)
}
