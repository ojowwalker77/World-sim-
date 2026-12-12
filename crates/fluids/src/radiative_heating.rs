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
//! Model card: `docs/models/primitive-equations.md` (radiation section).

use crate::primitive::{ColumnForcing, ColumnState, ColumnTendency};
use worldsim_radiation::column::{
    Column, ColumnOutput, ColumnRadiation, Gases, LongwaveOptics, ShortwaveOptics, Surface,
    Workspace,
};
use worldsim_radiation::solar;

type SurfaceTemperature = Box<dyn Fn(f64, f64) -> f64 + Send + Sync>;
type OzoneProfile = Box<dyn Fn(f64, f64) -> f64 + Send + Sync>;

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
        self.radiation.compute(&column, &mut ws, &mut out);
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
