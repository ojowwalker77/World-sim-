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
    /// Ice-phase microphysics (prognostic cloud ice and snow); without it,
    /// vapour deposited below 273.16 K falls out at once as snow.
    pub ice: Option<SimpleIce>,
}

impl Default for WarmRain {
    /// KW78 / DCMIP-2016: k₁ = 10⁻³ s⁻¹, a = 10⁻³, k₂ = 2.2 s⁻¹.
    fn default() -> Self {
        Self {
            autoconversion_rate: 1e-3,
            autoconversion_threshold: 1e-3,
            accretion_rate: 2.2,
            ice: None,
        }
    }
}

impl WarmRain {
    /// The same scheme with prognostic cloud ice and snow ([`SimpleIce`]).
    pub fn with_ice(self, ice: SimpleIce) -> Self {
        Self {
            ice: Some(ice),
            ..self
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
/// vapour at or above 273.16 K (at any temperature if `supercooled`)
/// condenses into cloud; cloud in subsaturated air evaporates until
/// saturation or until it is gone. Negative cloud water (from transport)
/// is filled from the vapour, conserving water and energy. Returns
/// (T′, q′, q_c′).
pub fn cloud_adjustment(
    t: f64,
    p: f64,
    q: f64,
    qc: f64,
    cp_dry: f64,
    cp_vapour: f64,
    supercooled: bool,
) -> (f64, f64, f64) {
    let (mut t, mut q, mut qc) = (t, q, qc);
    if qc < 0.0 {
        let cpm = (1.0 - q) * cp_dry + q * cp_vapour;
        t = after_phase_change(t, cpm, qc);
        q += qc;
        qc = 0.0;
    }
    let qs = qs_liquid(t, p);
    if q > qs && (supercooled || t >= TRIPLE_POINT_TEMPERATURE) {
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
    /// processes, then a top-to-bottom sweep of the rain and snow fluxes
    /// (melting, autoconversion, accretion, evaporation, and with
    /// [`SimpleIce`] deposition, aggregation and riming). Updates T (K), q,
    /// q_c and q_i (kg per kg of air, i.e. dry air plus vapour) in place;
    /// `qi` is empty without ice. Returns the precipitation at the surface.
    /// Water is conserved exactly:
    /// Σ (Δq + Δq_c + Δq_i) Δp/g = −(rain + snow) Δt.
    pub fn column(
        &self,
        col: &MicrophysicsColumn,
        t: &mut [f64],
        q: &mut [f64],
        qc: &mut [f64],
        qi: &mut [f64],
    ) -> Precipitation {
        let nk = t.len();
        let (cpd, cpv, g, h) = (col.cp_dry, col.cp_vapour, col.gravity, col.dt);
        let cpm = |q: f64| (1.0 - q) * cpd + q * cpv;
        let rho = |k: usize, t: &[f64], q: &[f64]| {
            col.p[k] / (col.r_dry * t[k] * (1.0 + col.virtual_factor * q[k]))
        };
        let ice = self.ice.filter(|_| !qi.is_empty());
        let mut snow_made = vec![0.0; nk];
        let mut ice_fall = 0.0;
        if let Some(ice) = ice {
            ice.prepare(col, t, q, qc, qi);
            ice_fall = ice.sediment(col, t, q, qi);
        }
        // 1. Cloud adjustment; 2. without ice, deposition falls out as snow.
        for k in 0..nk {
            let (t1, q1, c1) =
                cloud_adjustment(t[k], col.p[k], q[k], qc[k], cpd, cpv, ice.is_some());
            t[k] = t1;
            q[k] = q1;
            qc[k] = c1;
            if ice.is_none() && t[k] < TRIPLE_POINT_TEMPERATURE {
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
            // Cold processes: deposition, nucleation, aggregation, riming,
            // snow deposition and sublimation.
            if let Some(ice) = ice {
                if t[k] < TRIPLE_POINT_TEMPERATURE {
                    let r = rho(k, t, q);
                    snow += ice.cold_layer(col, k, r, snow, t, q, qc, qi);
                }
            }
        }
        Precipitation {
            rain,
            snow: snow + ice_fall,
        }
    }
}

/// Γ(x) for x > 0 (Lanczos, g = 7, nine terms; relative error < 10⁻¹⁴).
pub fn gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return std::f64::consts::PI / ((std::f64::consts::PI * x).sin() * gamma(1.0 - x));
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    (2.0 * std::f64::consts::PI).sqrt() * t.powf(x + 0.5) * (-t).exp() * a
}

/// Ice-phase bulk microphysics after the WRF single-moment schemes of Hong,
/// Dudhia & Chen (Mon. Weather Rev. 132, 103–120 (2004); HDC04), with the
/// constants and process forms of the WSM3 reference code
/// (`module_mp_wsm3.F`): cloud ice q_i (number from its mass, HDC04 eq.
/// 5c), snow with an exponential size distribution whose intercept grows
/// with supercooling, ice deposition (P_idep), nucleation (P_igen),
/// aggregation to snow (P_saut), collection of ice by snow (P_saci), snow
/// deposition and sublimation (P_sdep), and cloud-ice sedimentation at
/// V = 1.49 × 10⁴ D^1.31. Snow is diagnostic like rain (a flux through the
/// column). Cloud liquid may be supercooled; it freezes homogeneously
/// below 233.15 K, and snow collects it (riming, P_sacw). Cloud ice in
/// layers above 273.16 K melts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SimpleIce {
    /// Snow intercept at 0 °C, n₀ₛ, m⁻⁴.
    pub snow_intercept: f64,
    /// Temperature factor α of the intercept, n₀ₛ exp(α(T₀ − T)), K⁻¹.
    pub intercept_slope: f64,
    /// Maximum intercept, m⁻⁴.
    pub max_intercept: f64,
    /// Snow fall-speed coefficient a (V = a D^b), m^(1−b) s⁻¹.
    pub snow_speed_a: f64,
    /// Snow fall-speed exponent b.
    pub snow_speed_b: f64,
    /// Bulk density of snow, kg m⁻³.
    pub snow_density: f64,
    /// Reference air density of the fall speeds, kg m⁻³.
    pub reference_density: f64,
    /// Ice diameter coefficient D = c √m, m kg^(−1/2).
    pub diameter_coefficient: f64,
    /// Maximum cloud-ice diameter, m.
    pub max_diameter: f64,
    /// Largest snow slope λ, m⁻¹.
    pub max_slope: f64,
}

impl Default for SimpleIce {
    /// WSM3 constants: n₀ₛ = 2 × 10⁶ m⁻⁴, α = 0.12 K⁻¹, n₀ₛ,max = 10¹¹,
    /// a = 11.72, b = 0.41, ρ_s = 100 kg m⁻³, ρ₀ = 1.28 kg m⁻³, c = 11.9,
    /// D_max = 500 μm, λ_max = 10⁵ m⁻¹.
    fn default() -> Self {
        Self {
            snow_intercept: 2e6,
            intercept_slope: 0.12,
            max_intercept: 1e11,
            snow_speed_a: 11.72,
            snow_speed_b: 0.41,
            snow_density: 100.0,
            reference_density: 1.28,
            diameter_coefficient: 11.9,
            max_diameter: 500e-6,
            max_slope: 1e5,
        }
    }
}

/// Homogeneous freezing temperature of cloud droplets, K (−40 °C).
pub const HOMOGENEOUS_FREEZING: f64 = 233.15;
/// Smallest mixing ratio treated as non-zero (WSM `qmin`).
const QMIN: f64 = 1e-15;
/// Smallest snow content treated as non-zero (WSM `qcrmin`).
const QCRMIN: f64 = 1e-9;

/// Diffusivity of water vapour in air (WSM3 `diffus`), m² s⁻¹.
fn diffusivity(t: f64, p: f64) -> f64 {
    8.794e-5 * t.powf(1.81) / p
}
/// Kinematic viscosity of air (WSM3 `viscos`), m² s⁻¹.
fn viscosity(t: f64, rho: f64) -> f64 {
    1.496e-6 * (t * t.sqrt()) / (t + 120.0) / rho
}
/// Thermal conductivity of air (WSM3 `xka`), W m⁻¹ K⁻¹.
fn conductivity(t: f64, rho: f64) -> f64 {
    1.414e3 * viscosity(t, rho) * rho
}

impl SimpleIce {
    fn r_vap(col: &MicrophysicsColumn) -> f64 {
        col.r_dry * (1.0 + col.virtual_factor)
    }

    /// Snow intercept factor max(min(exp(α(T₀ − T)), n₀ₛ,max/n₀ₛ), 1).
    fn intercept_factor(&self, t: f64) -> f64 {
        (self.intercept_slope * (TRIPLE_POINT_TEMPERATURE - t))
            .exp()
            .min(self.max_intercept / self.snow_intercept)
            .max(1.0)
    }

    /// Mass-weighted snow fall-speed coefficient a Γ(4 + b)/6.
    fn pvts(&self) -> f64 {
        self.snow_speed_a * gamma(4.0 + self.snow_speed_b) / 6.0
    }

    /// Snow content ρq_s (kg m⁻³) carrying the snow flux `flux` at the
    /// mass-weighted fall speed V = a Γ(4 + b)/6 λ^(−b) (ρ₀/ρ)^½ of an
    /// exponential distribution with λ = (π ρ_s N₀/(ρq_s))^¼.
    pub fn snow_content(&self, flux: f64, rho: f64, t: f64) -> f64 {
        if flux <= 0.0 {
            return 0.0;
        }
        let b = self.snow_speed_b;
        let n = std::f64::consts::PI
            * self.snow_density
            * self.snow_intercept
            * self.intercept_factor(t);
        let c = self.pvts() * (self.reference_density / rho).sqrt() * n.powf(-b / 4.0);
        (flux / c).powf(1.0 / (1.0 + b / 4.0))
    }

    /// Snow fall speed (mass-weighted), m s⁻¹, for content ρq_s.
    pub fn snow_speed(&self, content: f64, rho: f64, t: f64) -> f64 {
        self.pvts()
            * self.slope_inverse(content, t).powf(self.snow_speed_b)
            * (self.reference_density / rho).sqrt()
    }

    /// 1/λ of the snow distribution (1/λ_max for vanishing snow).
    fn slope_inverse(&self, content: f64, t: f64) -> f64 {
        if content <= 0.0 {
            return 1.0 / self.max_slope;
        }
        let n = std::f64::consts::PI
            * self.snow_density
            * self.snow_intercept
            * self.intercept_factor(t);
        (content / n).powf(0.25)
    }

    /// Cloud-ice number concentration (HDC04 eq. 5c), m⁻³.
    pub fn ice_number(rho_qi: f64) -> f64 {
        (5.38e7 * rho_qi.max(QMIN).powf(0.75)).clamp(1e3, 1e6)
    }

    /// Cloud-ice terminal velocity 1.49 × 10⁴ D^1.31 (D in m), m s⁻¹.
    fn ice_speed(&self, rho: f64, qi: f64) -> f64 {
        if qi <= 0.0 {
            return 0.0;
        }
        let xni = Self::ice_number(rho * qi);
        let d = (self.diameter_coefficient * (rho * qi / xni).sqrt()).max(1e-25);
        1.49e4 * d.powf(1.31)
    }

    /// Fills negative cloud ice from the vapour, freezes cloud liquid below
    /// 233.15 K, and melts cloud ice above 273.16 K (limited so the layer
    /// does not cool below 273.16 K).
    fn prepare(
        &self,
        col: &MicrophysicsColumn,
        t: &mut [f64],
        q: &mut [f64],
        qc: &mut [f64],
        qi: &mut [f64],
    ) {
        let cpm = |q: f64| (1.0 - q) * col.cp_dry + q * col.cp_vapour;
        for k in 0..t.len() {
            if qi[k] < 0.0 {
                let ls = humid_air::latent_heat_sublimation_si(t[k]);
                t[k] -= ls * qi[k] / cpm(q[k]);
                q[k] += qi[k];
                qi[k] = 0.0;
            }
            let lf = humid_air::latent_heat_sublimation_si(t[k])
                - humid_air::latent_heat_vaporization_si(t[k]);
            if t[k] < HOMOGENEOUS_FREEZING && qc[k] > 0.0 {
                t[k] += lf * qc[k] / cpm(q[k]);
                qi[k] += qc[k];
                qc[k] = 0.0;
            }
            if t[k] > TRIPLE_POINT_TEMPERATURE && qi[k] > 0.0 {
                let c = cpm(q[k]);
                let melt = qi[k].min(c * (t[k] - TRIPLE_POINT_TEMPERATURE) / lf);
                t[k] -= lf * melt / c;
                qi[k] -= melt;
                qc[k] += melt;
            }
        }
    }

    /// Sedimentation of cloud ice over the step (upwind, sub-stepped so
    /// that V Δt/Δz ≤ 1); returns the ice flux leaving the bottom, kg m⁻²
    /// s⁻¹, averaged over the step.
    fn sediment(&self, col: &MicrophysicsColumn, t: &[f64], q: &[f64], qi: &mut [f64]) -> f64 {
        let nk = t.len();
        let g = col.gravity;
        let rho: Vec<f64> = (0..nk)
            .map(|k| col.p[k] / (col.r_dry * t[k] * (1.0 + col.virtual_factor * q[k])))
            .collect();
        let dz: Vec<f64> = (0..nk).map(|k| col.dp[k] / (rho[k] * g)).collect();
        let cfl = (0..nk)
            .map(|k| self.ice_speed(rho[k], qi[k]) * col.dt / dz[k])
            .fold(0.0, f64::max);
        let n = (cfl.ceil() as usize).max(1);
        let h = col.dt / n as f64;
        let mut out = 0.0;
        for _ in 0..n {
            // Flux out of the bottom of each layer, kg m⁻² s⁻¹.
            let flux: Vec<f64> = (0..nk)
                .map(|k| rho[k] * qi[k].max(0.0) * self.ice_speed(rho[k], qi[k]))
                .collect();
            for k in 0..nk {
                let inflow = if k == 0 { 0.0 } else { flux[k - 1] };
                qi[k] += (inflow - flux[k]) * h * g / col.dp[k];
            }
            out += flux[nk - 1] * h;
        }
        out / col.dt
    }

    /// Ice processes of one layer below 273.16 K with the snow flux `snow`
    /// from above (kg m⁻² s⁻¹). Updates T, q, q_c, q_i; returns the change
    /// of the snow flux (kg m⁻² s⁻¹).
    #[allow(clippy::too_many_arguments)]
    fn cold_layer(
        &self,
        col: &MicrophysicsColumn,
        k: usize,
        rho: f64,
        snow: f64,
        t: &mut [f64],
        q: &mut [f64],
        qc: &mut [f64],
        qi: &mut [f64],
    ) -> f64 {
        let pi = std::f64::consts::PI;
        let (h, p, tk) = (col.dt, col.p[k], t[k]);
        let mass = col.dp[k] / col.gravity;
        let dry = 1.0 - q[k];
        let md = mass * dry; // dry air, kg m⁻²
        let (rv, ri, rc) = (q[k] / dry, qi[k] / dry, qc[k] / dry);
        let qsi = humid_air::saturation_specific_humidity_si(tk, p, true);
        let rsi = qsi / (1.0 - qsi);
        let rh = (rv / rsi).max(QMIN);
        let ls = humid_air::latent_heat_sublimation_si(tk);
        let lf = ls - humid_air::latent_heat_vaporization_si(tk);
        let rvap = Self::r_vap(col);
        let supcol = TRIPLE_POINT_TEMPERATURE - tk;
        let n0sfac = self.intercept_factor(tk);
        let n0s = self.snow_intercept;
        let b = self.snow_speed_b;
        let denfac = (self.reference_density / rho).sqrt();
        // WSM3 diffac and venfac.
        let work1 = rho * ls * ls / (conductivity(tk, rho) * rvap * tk * tk)
            + 1.0 / (rsi * diffusivity(tk, p));
        let work2 = (viscosity(tk, rho) / diffusivity(tk, p)).powf(1.0 / 3.0)
            / viscosity(tk, rho).sqrt()
            * (self.reference_density / rho).powf(0.25);
        let content = self.snow_content(snow, rho, tk);
        let rs = content / rho; // snow mixing ratio as in WSM (ρ q_s = content)
        let rslope = self.slope_inverse(content, tk);
        let rslopeb = rslope.powf(b);
        let (rslope2, rslope3) = (rslope * rslope, rslope * rslope * rslope);
        let precs1 = 4.0 * n0s * 0.65;
        let precs2 = 4.0 * n0s * 0.44 * self.snow_speed_a.sqrt() * gamma(2.5 + 0.5 * b);
        let satdt = (rv - rsi) / h;
        let supsat = rv - rsi;
        let mut ifsat = false;
        let (mut pisd, mut pres, mut pgen, mut paut, mut pacr, mut prim) =
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        // Ice deposition / sublimation (P_idep).
        if ri > 0.0 {
            let xni = Self::ice_number(rho * ri);
            let d = self.diameter_coefficient * (rho * ri / xni).sqrt();
            pisd = 4.0 * d * xni * (rh - 1.0) / work1;
            if pisd < 0.0 {
                pisd = pisd.max(satdt / 2.0).max(-ri / h);
            } else {
                pisd = pisd.min(satdt / 2.0);
            }
            if pisd.abs() >= satdt.abs() {
                ifsat = true;
            }
        }
        // Snow deposition / sublimation (P_sdep).
        if rs > QCRMIN && !ifsat {
            let coeres = rslope2 * (rslope * rslopeb).sqrt();
            pres = (rh - 1.0) * n0sfac * (precs1 * rslope2 + precs2 * work2 * coeres) / work1;
            let supice = satdt - pisd;
            if pres < 0.0 {
                // Sublimation limited by the snow passing through.
                let avail = snow * h / md;
                pres = pres.max(-avail / h).max(satdt / 2.0).max(supice);
            } else {
                pres = pres.min(satdt / 2.0).min(supice);
            }
            if (pisd + pres).abs() >= satdt.abs() {
                ifsat = true;
            }
        }
        // Nucleation (P_igen).
        if supsat > 0.0 && !ifsat {
            let supice = satdt - pisd - pres;
            let xni0 = 1e3 * (0.1 * supcol).exp();
            let roqi0 = 4.92e-11 * xni0.powf(1.33);
            pgen = ((roqi0 / rho - ri.max(0.0)) / h).max(0.0);
            pgen = pgen.min(satdt).min(supice);
        }
        // Aggregation to snow (P_saut).
        if ri > 0.0 {
            let qimax = 2.08e22 * self.max_diameter.powi(8) / rho;
            paut = ((ri - qimax) / h).max(0.0);
        }
        // Collection of ice and of supercooled droplets by snow.
        if rs > QCRMIN {
            let vt2s = self.pvts() * rslopeb * denfac;
            if ri > QMIN {
                let eacrs = (0.07 * (-supcol)).exp();
                let xni = Self::ice_number(rho * ri);
                let d =
                    (self.diameter_coefficient * (rho * ri / xni).sqrt()).min(self.max_diameter);
                let vt2i = 1.49e4 * d.powf(1.31);
                let acrfac = 2.0 * rslope3 + 2.0 * d * rslope2 + d * d * rslope;
                pacr = (pi * ri * eacrs * n0s * n0sfac * (vt2s - vt2i).abs() * acrfac / 4.0)
                    .min(ri / h);
            }
            if rc > QMIN {
                // Riming: the same sweep-out with droplet size and speed
                // neglected and unit efficiency.
                prim = (pi * rc * n0s * n0sfac * vt2s * 2.0 * rslope3 / 4.0).min(rc / h);
            }
        }
        // Mass limiters (WSM3).
        let del_i = (paut + pacr - pgen - pisd) * h;
        if del_i >= ri.max(QMIN) {
            let f = ri.max(QMIN) / del_i;
            paut *= f;
            pacr *= f;
            pgen *= f;
            pisd *= f;
        }
        let del_v = (pres + pgen + pisd) * h;
        if del_v >= rv.max(QMIN) {
            let f = rv.max(QMIN) / del_v;
            pres *= f;
            pgen *= f;
            pisd *= f;
        }
        // Updates (mixing ratios → contents per kg of air with the same
        // dry fraction for every species: exact water conservation).
        let dv = -(pres + pgen + pisd) * h * dry;
        let di = (pgen + pisd - paut - pacr) * h * dry;
        let dc = -prim * h * dry;
        let ds = -(dv + di + dc); // to snow
        let cp = (1.0 - q[k]) * col.cp_dry + q[k] * col.cp_vapour;
        t[k] += (-ls * dv + lf * prim * h * dry) / cp;
        q[k] += dv;
        qi[k] += di;
        qc[k] += dc;
        ds * mass / h
    }
}
