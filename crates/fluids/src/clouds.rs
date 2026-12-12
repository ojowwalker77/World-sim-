//! Cloud water and precipitation for the atmosphere core: warm-rain bulk
//! microphysics after Kessler (1969), in the form of Klemp & Wilhelmson
//! (J. Atmos. Sci. 35, 1070–1096 (1978), eqs. 2.11–2.15; KW78), with the
//! constants of the DCMIP-2016 reference implementation (Klemp,
//! Skamarock & Park, J. Adv. Model. Earth Syst. 7, 1155–1177 (2015)).
//!
//! Cloud liquid water q_c is prognostic (carried and advected by the
//! dynamical core). Rain is diagnostic: within a time step it falls
//! through the column from top to bottom as a flux P (kg m⁻² s⁻¹), as in
//! the large-scale precipitation of global models (Sundqvist 1978;
//! Tiedtke 1993), with the rain content in each layer the one that carries
//! P at the KW78 terminal velocity. In each layer, in mixing ratios r
//! (per kg of dry air) and with ρ in g cm⁻³, p in hPa as in KW78:
//!
//! ```text
//! autoconversion  A_r = k₁ (r_c − a),          k₁ = 10⁻³ s⁻¹, a = 10⁻³
//! accretion       C_r = k₂ r_c r_r^0.875,      k₂ = 2.2 s⁻¹
//! fall speed      V   = 36.34 (ρ r_r)^0.1364 (ρ₀/ρ)^½  m s⁻¹
//! evaporation     E_r = (1/ρ)(1 − r_v/r_vs) C (ρ r_r)^0.525
//!                       / (5.4·10⁵ + 2.55·10⁶/(p r_vs)),
//!                 C   = 1.6 + 124.9 (ρ r_r)^0.2046
//! ```
//!
//! Autoconversion and accretion are integrated exactly over the step (they
//! are linear in r_c for the given rain). Condensation and evaporation of
//! cloud water are an isobaric saturation adjustment over liquid water
//! (supercooled below 273.16 K) with the saturation humidity of
//! [`humid_air`] (IAPWS, with enhancement factor) instead of KW78's Tetens
//! formula. Vapour supersaturated over ice below 273.16 K deposits as ice
//! and falls out at once as snow (no ice microphysics yet); snow falling
//! into layers above 273.16 K melts, cooling them. Rain evaporating below
//! cloud is limited by the rain available and by saturation.
//!
//! Model card: `docs/models/clouds.md`.

use crate::primitive::saturation_adjustment;
use worldsim_thermo::humid_air;
use worldsim_thermo::ice::TRIPLE_POINT_TEMPERATURE;

/// Constants of the Kessler warm-rain scheme (KW78 eqs. 2.13–2.15).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WarmRain {
    /// Autoconversion rate k₁, s⁻¹.
    pub autoconversion_rate: f64,
    /// Autoconversion threshold a (cloud-water mixing ratio), kg kg⁻¹.
    pub autoconversion_threshold: f64,
    /// Accretion rate k₂, s⁻¹.
    pub accretion_rate: f64,
}

impl Default for WarmRain {
    /// KW78 / DCMIP-2016: k₁ = 10⁻³ s⁻¹, a = 10⁻³, k₂ = 2.2 s⁻¹.
    fn default() -> Self {
        Self {
            autoconversion_rate: 1e-3,
            autoconversion_threshold: 1e-3,
            accretion_rate: 2.2,
        }
    }
}

/// Terminal velocity of rain (KW78 eq. 2.15), m s⁻¹, for rain water
/// content `content` = ρ r_r (kg m⁻³) in air of density `rho`, with
/// `rho0` the density at the surface.
pub fn terminal_velocity(content: f64, rho: f64, rho0: f64) -> f64 {
    if content <= 0.0 {
        return 0.0;
    }
    36.34 * (1e-3 * content).powf(0.1364) * (rho0 / rho).sqrt()
}

/// Rain water content ρ r_r (kg m⁻³) that carries the rain flux `flux`
/// (kg m⁻² s⁻¹) at the terminal velocity: the inverse of
/// P = ρ r_r V(ρ r_r).
pub fn rain_content(flux: f64, rho: f64, rho0: f64) -> f64 {
    if flux <= 0.0 {
        return 0.0;
    }
    let c = 36.34 * 1e-3_f64.powf(0.1364) * (rho0 / rho).sqrt();
    (flux / c).powf(1.0 / 1.1364)
}

/// Evaporation rate of rain (KW78 eq. 2.14), s⁻¹ (of the rain mixing
/// ratio), for rain content ρ r_r (kg m⁻³), air density ρ (kg m⁻³),
/// pressure p (Pa), vapour and saturation mixing ratios r_v, r_vs.
pub fn evaporation_rate(content: f64, rho: f64, p: f64, rv: f64, rvs: f64) -> f64 {
    if content <= 0.0 || rv >= rvs {
        return 0.0;
    }
    let x = 1e-3 * content; // g cm⁻³
    let vent = 1.6 + 124.9 * x.powf(0.2046);
    (1.0 - rv / rvs) * vent * x.powf(0.525) / (1e-3 * rho * (5.4e5 + 2.55e6 / (1e-2 * p * rvs)))
}

impl WarmRain {
    /// Cloud-water mixing ratio after `dt` of autoconversion and accretion
    /// by rain of mixing ratio `rr`, exact for constant `rr`:
    /// dr_c/dt = −k₁ max(r_c − a, 0) − k₂ r_r^0.875 r_c.
    pub fn convert(&self, rc: f64, rr: f64, dt: f64) -> f64 {
        if rc <= 0.0 {
            return rc;
        }
        let (k1, a) = (self.autoconversion_rate, self.autoconversion_threshold);
        let b = self.accretion_rate * rr.max(0.0).powf(0.875);
        if rc <= a {
            return rc * (-b * dt).exp();
        }
        let lam = k1 + b;
        let rinf = k1 * a / lam;
        // Time to fall to the threshold (never when b = 0: r_c → a).
        let ta = if b > 0.0 {
            ((rc - rinf) / (a - rinf)).ln() / lam
        } else {
            f64::INFINITY
        };
        if ta >= dt {
            rinf + (rc - rinf) * (-lam * dt).exp()
        } else {
            a * (-b * (dt - ta)).exp()
        }
    }
}

/// Saturation specific humidity over liquid water.
fn qs_liquid(t: f64, p: f64) -> f64 {
    humid_air::saturation_specific_humidity_si(t, p, false)
}

/// Temperature after `e` kg kg⁻¹ of liquid water evaporates (condenses
/// if negative) isobarically: c_p,m (T′ − T) = −L_v(T′) e.
fn after_phase_change(t: f64, cpm: f64, e: f64) -> f64 {
    let mut x = t;
    for _ in 0..50 {
        let next = t - humid_air::latent_heat_vaporization_si(x) * e / cpm;
        let done = (next - x).abs() <= 1e-13 * x;
        x = next;
        if done {
            break;
        }
    }
    x
}

/// Liquid saturation equilibrium: the root of
/// c_p,m (T′ − T) = L_v(T′)(q − q_s,l(T′)) (Newton, centred slope).
fn liquid_equilibrium(t: f64, p: f64, q: f64, cpm: f64) -> (f64, f64) {
    let f =
        |x: f64| cpm * (x - t) - humid_air::latent_heat_vaporization_si(x) * (q - qs_liquid(x, p));
    let mut x = t;
    for _ in 0..50 {
        let h = 1e-4;
        let d = (f(x + h) - f(x - h)) / (2.0 * h);
        let dx = f(x) / d;
        x -= dx;
        if dx.abs() < 1e-12 * x {
            break;
        }
    }
    (x, qs_liquid(x, p))
}

/// Evaporates up to `available` kg kg⁻¹ of liquid water into air (T, p, q)
/// isobarically, stopping at liquid saturation. Returns (T′, q′).
pub fn evaporate_liquid(
    t: f64,
    p: f64,
    q: f64,
    available: f64,
    cp_dry: f64,
    cp_vapour: f64,
) -> (f64, f64) {
    if available <= 0.0 || q >= qs_liquid(t, p) {
        return (t, q);
    }
    let cpm = (1.0 - q) * cp_dry + q * cp_vapour;
    let x = after_phase_change(t, cpm, available);
    if q + available <= qs_liquid(x, p) {
        return (x, q + available);
    }
    liquid_equilibrium(t, p, q, cpm)
}

/// Saturation adjustment of vapour and cloud liquid: supersaturated
/// vapour at or above 273.16 K condenses into cloud; cloud in subsaturated
/// air evaporates until saturation or until it is gone. Negative cloud
/// water (from transport) is filled from the vapour, conserving water and
/// energy. Returns (T′, q′, q_c′).
pub fn cloud_adjustment(
    t: f64,
    p: f64,
    q: f64,
    qc: f64,
    cp_dry: f64,
    cp_vapour: f64,
) -> (f64, f64, f64) {
    let (mut t, mut q, mut qc) = (t, q, qc);
    if qc < 0.0 {
        let cpm = (1.0 - q) * cp_dry + q * cp_vapour;
        t = after_phase_change(t, cpm, qc);
        q += qc;
        qc = 0.0;
    }
    let qs = qs_liquid(t, p);
    if q > qs && t >= TRIPLE_POINT_TEMPERATURE {
        let cpm = (1.0 - q) * cp_dry + q * cp_vapour;
        let (x, q1) = liquid_equilibrium(t, p, q, cpm);
        qc += q - q1;
        return (x, q1, qc);
    }
    if q < qs && qc > 0.0 {
        let (x, q1) = evaporate_liquid(t, p, q, qc, cp_dry, cp_vapour);
        // All of it, or down to saturation.
        let gone = q1 - q;
        let left = if gone >= qc { 0.0 } else { qc - gone };
        return (x, q1, left);
    }
    (t, q, qc)
}

/// One model column for [`WarmRain::column`], top to bottom, SI units.
#[derive(Debug, Clone, Copy)]
pub struct MicrophysicsColumn<'a> {
    /// Full-level pressure, Pa.
    pub p: &'a [f64],
    /// Layer thickness Δp, Pa.
    pub dp: &'a [f64],
    /// Gravitational acceleration, m s⁻².
    pub gravity: f64,
    /// Dry-air gas constant, J kg⁻¹ K⁻¹.
    pub r_dry: f64,
    /// 1/ε − 1 of the virtual temperature.
    pub virtual_factor: f64,
    /// Dry-air isobaric heat capacity, J kg⁻¹ K⁻¹.
    pub cp_dry: f64,
    /// Water-vapour isobaric heat capacity, J kg⁻¹ K⁻¹.
    pub cp_vapour: f64,
    /// Time step, s.
    pub dt: f64,
}

/// Precipitation leaving the bottom of a column, kg m⁻² s⁻¹ (downward).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Precipitation {
    /// Rain (liquid).
    pub rain: f64,
    /// Snow (ice).
    pub snow: f64,
}

impl WarmRain {
    /// Microphysics of one column over one step: cloud adjustment, ice
    /// deposition to snow, then a top-to-bottom sweep of the rain and snow
    /// fluxes (melting, autoconversion, accretion, evaporation). Updates
    /// T (K), q and q_c (kg per kg of air, i.e. dry air plus vapour) in
    /// place; returns the precipitation at the surface. Water is conserved
    /// exactly: Σ (Δq + Δq_c) Δp/g = −(rain + snow) Δt.
    pub fn column(
        &self,
        col: &MicrophysicsColumn,
        t: &mut [f64],
        q: &mut [f64],
        qc: &mut [f64],
    ) -> Precipitation {
        let nk = t.len();
        let (cpd, cpv, g, h) = (col.cp_dry, col.cp_vapour, col.gravity, col.dt);
        let cpm = |q: f64| (1.0 - q) * cpd + q * cpv;
        let rho = |k: usize, t: &[f64], q: &[f64]| {
            col.p[k] / (col.r_dry * t[k] * (1.0 + col.virtual_factor * q[k]))
        };
        // 1. Cloud adjustment; 2. ice deposition (falls out as snow).
        let mut snow_made = vec![0.0; nk];
        for k in 0..nk {
            let (t1, q1, c1) = cloud_adjustment(t[k], col.p[k], q[k], qc[k], cpd, cpv);
            t[k] = t1;
            q[k] = q1;
            qc[k] = c1;
            if t[k] < TRIPLE_POINT_TEMPERATURE {
                let (t2, q2) = saturation_adjustment(t[k], col.p[k], q[k], cpd, cpv);
                snow_made[k] = (q[k] - q2) * col.dp[k] / g;
                t[k] = t2;
                q[k] = q2;
            }
        }
        // 3. Precipitation sweep.
        let rho0 = rho(nk - 1, t, q);
        let lf = humid_air::latent_heat_sublimation_si(TRIPLE_POINT_TEMPERATURE)
            - humid_air::latent_heat_vaporization_si(TRIPLE_POINT_TEMPERATURE);
        let (mut rain, mut snow) = (0.0, 0.0);
        for k in 0..nk {
            let mass = col.dp[k] / g;
            snow += snow_made[k] / h;
            // Melting of snow in layers above the triple point.
            if snow > 0.0 && t[k] > TRIPLE_POINT_TEMPERATURE {
                let c = cpm(q[k]);
                let most = c * (t[k] - TRIPLE_POINT_TEMPERATURE) * mass / lf;
                let melt = (snow * h).min(most);
                t[k] -= lf * melt / (c * mass);
                snow -= melt / h;
                rain += melt / h;
            }
            let r = rho(k, t, q);
            let dry = 1.0 - q[k];
            // Autoconversion and accretion by the rain from above.
            let rr = rain_content(rain, r, rho0) / (r * dry);
            let rc0 = qc[k] / dry;
            let rc1 = self.convert(rc0, rr, h);
            let made = (rc0 - rc1) * dry; // kg per kg of air
            qc[k] -= made;
            rain += made * mass / h;
            // Evaporation of rain below saturation.
            if rain > 0.0 {
                let qs = qs_liquid(t[k], col.p[k]);
                if q[k] < qs {
                    let content = rain_content(rain, r, rho0);
                    let rv = q[k] / dry;
                    let rvs = qs / (1.0 - qs);
                    let rate = evaporation_rate(content, r, col.p[k], rv, rvs);
                    let want = (rate * h * dry).min(rain * h / mass);
                    let (t1, q1) = evaporate_liquid(t[k], col.p[k], q[k], want, cpd, cpv);
                    rain -= (q1 - q[k]) * mass / h;
                    t[k] = t1;
                    q[k] = q1;
                }
            }
        }
        Precipitation { rain, snow }
    }
}
