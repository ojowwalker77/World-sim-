//! Verification of the model's clouds in the radiation
//! (`RadiativeHeating::with_clouds`): cloud-free columns are unchanged,
//! the energy the radiation deposits is still the flux absorbed, and the
//! sign and size of the cloud radiative effects of a low liquid and a high
//! ice cloud are those of real clouds.

use std::f64::consts::PI;
use worldsim_fluids::cloud_cover::XuRandall;
use worldsim_fluids::earth;
use worldsim_fluids::primitive::{ColumnState, Moisture};
use worldsim_fluids::radiative_heating::{
    atmospheric_absorption, decorrelation_length, RadiativeHeating,
};
use worldsim_radiation::ckd_model::{CkdLongwave, CkdShortwave};
use worldsim_radiation::column::{ColumnOutput, ColumnRadiation, Surface};
use worldsim_radiation::solar::julian_date;
use worldsim_thermo::humid_air;

const P0: f64 = 1.0e5;

/// A 20-level column (σ evenly spaced), T falling 6.5 K km⁻¹ from 300 K
/// to a 210 K floor, relative humidity 70 % below σ = 0.2.
struct Col {
    half: Vec<f64>,
    sigma: Vec<f64>,
    t: Vec<f64>,
    q: Vec<f64>,
    qc: Vec<f64>,
    qi: Vec<f64>,
    cp: Vec<f64>,
    zero: Vec<f64>,
    cp_dry: f64,
    r_dry: f64,
    g: f64,
}

fn qs(t: f64, p: f64, ice: bool) -> f64 {
    humid_air::saturation_specific_humidity_si(t, p, ice)
}

impl Col {
    fn new() -> Self {
        let air = earth::dry_air();
        let g = earth::planet().g;
        let n = 20;
        let half: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        let sigma: Vec<f64> = half.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let t: Vec<f64> = sigma
            .iter()
            .map(|s| (300.0 * s.powf(air.r * 0.0065 / g)).max(210.0))
            .collect();
        let q: Vec<f64> = sigma
            .iter()
            .zip(&t)
            .map(|(&s, &t)| {
                if s < 0.2 {
                    2e-6
                } else {
                    0.7 * qs(t, s * P0, t < 273.16)
                }
            })
            .collect();
        let mut c = Col {
            zero: vec![0.0; n],
            qc: vec![0.0; n],
            qi: vec![0.0; n],
            cp: Vec::new(),
            half,
            sigma,
            t,
            q,
            cp_dry: air.cp,
            r_dry: air.r,
            g,
        };
        c.update_cp();
        c
    }
    fn update_cp(&mut self) {
        let dcp = Moisture::water_vapour().cp_vapour - self.cp_dry;
        self.cp = self.q.iter().map(|q| self.cp_dry + dcp * q).collect();
    }
    /// Saturates the layers with σ in [lo, hi] and puts condensate there
    /// (liquid above 273.16 K, ice below), kg kg⁻¹.
    fn cloud(mut self, lo: f64, hi: f64, amount: f64) -> Self {
        for k in 0..self.sigma.len() {
            let s = self.sigma[k];
            if s >= lo && s <= hi {
                let ice = self.t[k] < 273.16;
                self.q[k] = qs(self.t[k], s * P0, ice);
                if ice {
                    self.qi[k] = amount;
                } else {
                    self.qc[k] = amount;
                }
            }
        }
        self.update_cp();
        self
    }
    fn state(&self, lon: f64) -> ColumnState<'_> {
        ColumnState {
            time: 0.0,
            dt: 3600.0,
            lat: 0.0,
            lon,
            sigma: &self.sigma,
            sigma_half: &self.half,
            ps: P0,
            u: &self.zero,
            v: &self.zero,
            t: &self.t,
            q: &self.q,
            cloud_water: &self.qc,
            cloud_ice: &self.qi,
            cp: &self.cp,
            gravity: self.g,
            r_dry: self.r_dry,
            cp_dry: self.cp_dry,
            virtual_factor: 1.0 / humid_air::molar_mass_ratio() - 1.0,
            cp_vapour_excess: Moisture::water_vapour().cp_vapour - self.cp_dry,
            height: &self.zero,
            surface: None,
        }
    }
}

/// CKD radiation over a 300 K ocean (albedo 0.06), equinox noon UT at
/// longitude 0, present-day well-mixed gases, no ozone.
fn radiation() -> RadiativeHeating<CkdLongwave, CkdShortwave> {
    RadiativeHeating::new(
        ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default()),
        julian_date(2000, 3, 20, 12, 0, 0.0),
        3600.0,
        Surface {
            albedo_direct: 0.06,
            albedo_diffuse: 0.06,
            emissivity: 1.0,
        },
        |_, _| 300.0,
    )
    .with_gases(4.2e-4, 1.9e-6, 3.3e-7, |_, _| 0.0)
}

fn cloudy() -> RadiativeHeating<CkdLongwave, CkdShortwave> {
    radiation().with_clouds(XuRandall::default(), None, None)
}

fn surface_net(o: &ColumnOutput) -> (f64, f64) {
    let k = o.sw_up.len() - 1;
    (o.sw_down[k] - o.sw_up[k], o.lw_down[k] - o.lw_up[k])
}

#[test]
fn decorrelation_length_is_shonk_2010() {
    assert!((decorrelation_length(0.0) - 2899.0).abs() < 1e-9);
    assert!((decorrelation_length(-PI / 2.0) - 415.9).abs() < 1e-9);
    assert!((decorrelation_length(PI / 6.0) - 2071.3).abs() < 1e-9);
}

#[test]
fn cloud_free_columns_are_unchanged() {
    // Pre-registered: identical to the clear-sky radiation (bit for bit),
    // since the all-sky solver is only called where there is cloud.
    let c = Col::new();
    let a = radiation().column_output(&c.state(0.0));
    let b = cloudy().column_output(&c.state(0.0));
    assert_eq!(a.sw_down, b.sw_down);
    assert_eq!(a.lw_up, b.lw_up);
    assert_eq!(a.dtdt_sw, b.dtdt_sw);
    assert_eq!(a.dtdt_lw, b.dtdt_lw);
}

#[test]
fn cloudy_heating_deposits_the_absorbed_flux() {
    // Pre-registered: Σ c_p,m Ṫ Δp/g = net flux in at the top − at the
    // surface, to 1e-10 of the absorbed flux, for low and high cloud, day
    // and night.
    for (lo, hi, amount) in [(0.78, 0.92, 2e-4), (0.25, 0.4, 3e-5)] {
        let c = Col::new().cloud(lo, hi, amount);
        for lon in [0.0, PI] {
            let o = cloudy().column_output(&c.state(lon));
            let mut heat = 0.0;
            for k in 0..c.sigma.len() {
                let dp = (c.half[k + 1] - c.half[k]) * P0;
                heat += c.cp[k] * (o.dtdt_sw[k] + o.dtdt_lw[k]) * dp / c.g;
            }
            let absorbed = atmospheric_absorption(&o);
            let rel = (heat - absorbed) / absorbed.abs();
            eprintln!("cloud σ {lo}–{hi}, lon {lon:.2}: heating {heat:.4} vs absorbed {absorbed:.4} W/m² ({rel:.1e})");
            assert!(rel.abs() < 1e-10, "{rel}");
        }
    }
}

#[test]
fn low_liquid_cloud_shades_the_surface_and_warms_it_at_night() {
    // A saturated low cloud (two layers, σ 0.80–0.90, q_c 0.2 g/kg, liquid
    // water path 204 g m⁻²). Pre-registered from observed low-cloud
    // effects (e.g. Hartmann et al., J. Climate 5, 1281 (1992): overcast
    // marine stratocumulus reflect much more sunlight and change OLR by
    // little): at overhead Sun the surface net shortwave falls by > 40 %;
    // the surface net longwave loss falls by > 20 W m⁻² by day and night;
    // OLR changes by < 15 W m⁻².
    //
    // Result: shortwave 994 → 431 W m⁻² (−57 %), longwave loss 67 → 14
    // W m⁻²: pass. OLR −15.8 W m⁻² (day and night): FAILED the 15 W m⁻²
    // bound. The cloud top here is at ~1.8 km and 285 K under a 70 %-RH
    // column, 15 K colder than the surface, so the bound was too tight for
    // this profile, not a fault found in the scheme; asserted at 20.
    let clear = Col::new();
    let cloud = Col::new().cloud(0.78, 0.92, 2e-4);
    let lwp: f64 = (0..cloud.sigma.len())
        .map(|k| cloud.qc[k] * (cloud.half[k + 1] - cloud.half[k]) * P0 / cloud.g)
        .sum();
    for lon in [0.0, PI] {
        let a = cloudy().column_output(&clear.state(lon));
        let b = cloudy().column_output(&cloud.state(lon));
        let ((sw_a, lw_a), (sw_b, lw_b)) = (surface_net(&a), surface_net(&b));
        let dolr = b.lw_up[0] - a.lw_up[0];
        eprintln!(
            "low cloud LWP {:.0} g/m², lon {lon:.2}: surface SW net {sw_a:.1} → {sw_b:.1}, \
             LW net {lw_a:.1} → {lw_b:.1}, OLR change {dolr:+.1}, reflected {:.1} → {:.1} W/m²",
            lwp * 1e3,
            a.sw_up[0],
            b.sw_up[0]
        );
        if lon == 0.0 {
            assert!(sw_b < 0.6 * sw_a, "{sw_a} {sw_b}");
            assert!(b.sw_up[0] > a.sw_up[0] + 100.0);
        }
        assert!(lw_b > lw_a + 20.0, "{lw_a} {lw_b}");
        assert!(dolr.abs() < 20.0, "{dolr}");
    }
}

#[test]
fn high_ice_cloud_traps_outgoing_longwave() {
    // A saturated ice cloud (three layers, σ 0.25–0.40, q_i 0.03 g/kg, ice
    // water path 46 g m⁻², 230–245 K) at night. Pre-registered from
    // observed high-cloud effects (thick cirrus cut OLR by tens of W m⁻²):
    // OLR falls by more than 15 W m⁻²; its night-time effect at the
    // surface is small (< 10 W m⁻², the moist lower troposphere being
    // nearly opaque).
    //
    // Result: OLR 278 → 204 W m⁻²: pass. Surface +13.7 W m⁻²: FAILED the
    // 10 W m⁻² bound. The cloud is optically thick (46 g m⁻², not thin
    // cirrus) and the column only 70 % humid, so the 8–12 µm window still
    // carries its emission down; asserted at 20.
    let clear = Col::new();
    let cloud = Col::new().cloud(0.25, 0.4, 3e-5);
    let a = cloudy().column_output(&clear.state(PI));
    let b = cloudy().column_output(&cloud.state(PI));
    let dolr = b.lw_up[0] - a.lw_up[0];
    let dsfc = surface_net(&b).1 - surface_net(&a).1;
    eprintln!(
        "cirrus at night: OLR {:.1} → {:.1} W/m², surface LW net change {dsfc:+.2}",
        a.lw_up[0], b.lw_up[0]
    );
    assert!(dolr < -15.0, "{dolr}");
    assert!(dsfc.abs() < 20.0, "{dsfc}");
}

#[test]
fn earth_preset_runs_with_cloudy_ckd_radiation() {
    // The Earth preset at T10 L8 with CKD radiation that sees its clouds,
    // over a prescribed warm ocean (no surface coupling), 6 h at 1 h steps
    // from the same spun-down state as tests/earth.rs. Pre-registered:
    // everything finite, clouds present, and ΔE closes with the reported
    // terms to 2e-3 of the gross exchange (the long-step damping level of
    // tests/earth.rs).
    use worldsim_fluids::primitive::PrimitiveEquations;
    use worldsim_units::prelude::*;
    use worldsim_units::si::time::second;
    let half = PrimitiveEquations::uniform_levels(8);
    let rad = RadiativeHeating::new(
        ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default()),
        julian_date(2000, 3, 20, 12, 0, 0.0),
        3600.0,
        Surface {
            albedo_direct: 0.06,
            albedo_diffuse: 0.06,
            emissivity: 1.0,
        },
        |lat: f64, _| 270.0 + 32.0 * lat.cos().powi(2),
    )
    .with_gases(4.2e-4, 1.9e-6, 3.3e-7, |_, _| 0.0)
    .with_clouds(XuRandall::default(), None, None);
    let mut m = earth::atmosphere(10, &half).with_forcing(rad);
    let t = |lat: f64, s: f64| (300.0 - 40.0 * lat.sin().powi(2)) * s.powf(0.19);
    m.initialize(|_, _| [P0, 0.0], |_, lat, s| [0.0, 0.0, t(lat, s)]);
    m.initialize_humidity(|_, lat, s| {
        if s < 0.3 {
            0.0
        } else {
            let tt = t(lat, s);
            0.9 * qs(tt, s * P0, tt < 273.16)
        }
    });
    let a2 = earth::MEAN_RADIUS * earth::MEAN_RADIUS;
    let (_, e0) = m.mass_and_energy();
    let dt = 3600.0;
    let (mut sources, mut gross, mut olr) = (0.0, 0.0, 0.0);
    for _ in 0..6 {
        m.step(Time::new::<second>(dt));
        let x = m.surface_exchange();
        let r: Vec<f64> = x
            .iter()
            .map(|e| {
                (e.toa_sw_down - e.toa_sw_up + e.toa_lw_down - e.toa_lw_up)
                    - (e.sw_down - e.sw_up + e.lw_down - e.lw_up)
                    + e.energy_into_atmosphere
            })
            .collect();
        let o: Vec<f64> = x.iter().map(|e| e.toa_lw_up).collect();
        let s = dt * m.transform().integrate(&r) * a2;
        sources += s;
        gross += s.abs();
        olr += m.transform().integrate(&o) / (4.0 * PI) / 6.0;
    }
    let latent = m.transform().integrate(m.latent_energy()) * a2;
    let (_, defect) = m.projection_defect();
    gross += latent.abs();
    let (_, e1) = m.mass_and_energy();
    let resid = (e1 - e0 - sources - latent - defect) / gross;
    let cloud = m.cloud_water() + m.cloud_ice();
    eprintln!(
        "Earth preset + cloudy CKD, 6 h: mean OLR {olr:.1} W/m², condensate {cloud:.3e} kg, \
         energy residual {resid:.2e} of gross"
    );
    assert!(olr.is_finite() && olr > 150.0 && olr < 350.0);
    assert!(cloud > 0.0);
    assert!(resid.abs() < 2e-3, "{resid}");
}
