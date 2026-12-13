//! Radiative heating of one atmospheric column: the interface used by the
//! atmosphere core.
//!
//! A column has K layers between K+1 half levels, numbered from the top
//! (k = 0) down; half level k is the top of layer k. The driver
//! ([`ColumnRadiation::compute`]) sums shortwave and longwave fluxes over the
//! spectral points of an optics model and returns the heating rate of each
//! layer from flux convergence,
//!
//! ```text
//! (∂T/∂t)_k = (g / c_p,k) (F_net,k+1 − F_net,k) / (p_k+1 − p_k),   F_net = F↑ − F↓,
//! ```
//!
//! which is exactly the energy a hydrostatic layer of mass (p_k+1 − p_k)/g
//! per unit area gains: Σ_k c_p,k (∂T/∂t)_k Δp_k / g = F_net(surface) −
//! F_net(top) to rounding.
//!
//! Model card: `docs/models/radiative-transfer.md`.

use crate::aerosol_optics::{relative_humidity, AerosolOptics};
use crate::longwave::{fluxes_no_scattering, AngularQuadrature};
use crate::shortwave::{adding, delta_scale, layer_response, LayerResponse};
pub use crate::tripleclouds::Optics;
use crate::tripleclouds::{self, CloudGeometry, Settings};

/// State of one column, SI units, top to bottom.
#[derive(Debug, Clone, Copy)]
pub struct Column<'a> {
    /// Pressure at half levels, Pa (K+1, increasing downward).
    pub p_half: &'a [f64],
    /// Layer temperatures, K (K).
    pub t_layer: &'a [f64],
    /// Half-level temperatures, K (K+1); `None` interpolates in ln p
    /// between layer midpoints, with the surface temperature at the bottom.
    pub t_half: Option<&'a [f64]>,
    /// Surface skin temperature, K.
    pub t_surface: f64,
    /// Specific heat at constant pressure of each layer, J kg⁻¹ K⁻¹ (K).
    pub cp: &'a [f64],
    /// Gravitational acceleration, m s⁻².
    pub gravity: f64,
    /// Specific humidity, kg kg⁻¹ (K).
    pub q_vapour: &'a [f64],
    /// Well-mixed and profile gases.
    pub gases: Gases<'a>,
    /// Surface radiative properties.
    pub surface: Surface,
    /// Cosine of the solar zenith angle (≤ 0: no sunlight).
    pub cos_zenith: f64,
    /// Solar flux at the top of the atmosphere normal to the beam, W m⁻²
    /// (multiply by the sunlit fraction when time-averaging).
    pub toa_solar_flux: f64,
}

/// Gas amounts as volume (mole) mixing ratios in dry air, mol mol⁻¹.
#[derive(Debug, Clone, Copy, Default)]
pub struct Gases<'a> {
    /// CO₂, constant through the column.
    pub co2: f64,
    /// CH₄, constant through the column.
    pub ch4: f64,
    /// N₂O, constant through the column.
    pub n2o: f64,
    /// O₃ per layer (K), or empty for none.
    pub o3: &'a [f64],
}

/// Broadband surface radiative properties.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Surface {
    /// Albedo for the direct solar beam.
    pub albedo_direct: f64,
    /// Albedo for diffuse sunlight.
    pub albedo_diffuse: f64,
    /// Thermal emissivity (1 − Lambertian thermal reflectance).
    pub emissivity: f64,
}

/// Clouds of a column, per layer (K values each), for
/// [`ColumnRadiation::compute_all_sky`].
#[derive(Debug, Clone, Copy)]
pub struct Clouds<'a> {
    /// Cloud fraction (0–1).
    pub fraction: &'a [f64],
    /// Liquid water path, grid-box mean, kg m⁻².
    pub liquid_water_path: &'a [f64],
    /// Ice water path, grid-box mean, kg m⁻².
    pub ice_water_path: &'a [f64],
    /// Effective radius of the droplets, m.
    pub liquid_effective_radius: &'a [f64],
    /// Effective radius of the ice particles, m.
    pub ice_effective_radius: &'a [f64],
    /// Fractional standard deviation of the in-cloud water content
    /// (horizontal inhomogeneity; 1.0 in the ECMWF model up to cycle 45R1).
    pub fractional_std: f64,
    /// Overlap decorrelation length, m: adjacent layers overlap with
    /// α = exp(−Δz/L), Δz between layer midpoints (Hogan & Illingworth
    /// 2000). Shonk et al. (Q. J. R. Meteorol. Soc. 136, 1191 (2010)) fit
    /// L = 2.899 − 0.02759 |latitude/°| km.
    pub decorrelation_length: f64,
}

/// Aerosols of a column for [`ColumnRadiation::compute_tripleclouds`]:
/// mass mixing ratio (kg kg⁻¹) per layer of each of the 13 IFS aerosol
/// classes, in the order of [`crate::aerosol_optics::IFS_CLASSES`].
#[derive(Debug, Clone, Copy)]
pub struct Aerosols<'a> {
    /// `mass_mixing_ratio[class][k]`.
    pub mass_mixing_ratio: &'a [Vec<f64>],
}

/// Longwave optical properties, one spectral point at a time.
pub trait LongwaveOptics: Send + Sync {
    /// Number of spectral points (bands × g-points).
    fn n_points(&self) -> usize;
    /// For point `i`, fills `tau` (K) with layer absorption optical depths,
    /// `b_layer` (K) with the band Planck radiance of the layer temperatures
    /// and `b_half` (K+1) with that of the half-level temperatures,
    /// W m⁻² sr⁻¹; returns the surface Planck radiance.
    fn point(
        &self,
        col: &Column,
        t_half: &[f64],
        i: usize,
        tau: &mut [f64],
        b_layer: &mut [f64],
        b_half: &mut [f64],
    ) -> f64;
    /// In-cloud optical properties at point `i` (delta-Eddington scaled)
    /// for in-cloud liquid and ice water paths (kg m⁻²) and effective
    /// radii (m); `None` if the model has no cloud optics.
    fn cloud(&self, _i: usize, _liquid: (f64, f64), _ice: (f64, f64)) -> Option<Optics> {
        None
    }
    /// Aerosol optics on this model's spectral points, if it has them.
    fn aerosol(&self) -> Option<&AerosolOptics> {
        None
    }
}

/// Shortwave optical properties, one spectral point at a time.
pub trait ShortwaveOptics: Send + Sync {
    /// Number of spectral points.
    fn n_points(&self) -> usize;
    /// Fills extinction optical depth `tau`, single-scattering albedo `ssa`
    /// and asymmetry parameter `asym` (each K) for point `i`; returns the
    /// fraction of the top-of-atmosphere solar flux in this point (the
    /// fractions sum to 1).
    fn point(
        &self,
        col: &Column,
        i: usize,
        tau: &mut [f64],
        ssa: &mut [f64],
        asym: &mut [f64],
    ) -> f64;
    /// As [`LongwaveOptics::cloud`].
    fn cloud(&self, _i: usize, _liquid: (f64, f64), _ice: (f64, f64)) -> Option<Optics> {
        None
    }
    /// Aerosol optics on this model's spectral points, if it has them.
    fn aerosol(&self) -> Option<&AerosolOptics> {
        None
    }
}

/// Fluxes and heating rates of one column.
#[derive(Debug, Clone, PartialEq)]
pub struct ColumnOutput {
    /// Shortwave heating rate, K s⁻¹ (K).
    pub dtdt_sw: Vec<f64>,
    /// Longwave heating rate, K s⁻¹ (K).
    pub dtdt_lw: Vec<f64>,
    /// Upward shortwave flux at half levels, W m⁻² (K+1).
    pub sw_up: Vec<f64>,
    /// Downward shortwave flux (direct + diffuse), W m⁻² (K+1).
    pub sw_down: Vec<f64>,
    /// Downward direct-beam shortwave flux, W m⁻² (K+1).
    pub sw_down_direct: Vec<f64>,
    /// Upward longwave flux, W m⁻² (K+1).
    pub lw_up: Vec<f64>,
    /// Downward longwave flux, W m⁻² (K+1).
    pub lw_down: Vec<f64>,
    /// Shortwave flux absorbed by the surface, W m⁻².
    pub surface_sw_absorbed: f64,
    /// Longwave flux reaching the surface, W m⁻².
    pub surface_lw_down: f64,
}

impl ColumnOutput {
    /// Output buffers for `nk` layers.
    pub fn new(nk: usize) -> Self {
        Self {
            dtdt_sw: vec![0.0; nk],
            dtdt_lw: vec![0.0; nk],
            sw_up: vec![0.0; nk + 1],
            sw_down: vec![0.0; nk + 1],
            sw_down_direct: vec![0.0; nk + 1],
            lw_up: vec![0.0; nk + 1],
            lw_down: vec![0.0; nk + 1],
            surface_sw_absorbed: 0.0,
            surface_lw_down: 0.0,
        }
    }
}

/// Scratch space for one column size; allocate one per thread.
#[derive(Debug, Clone)]
pub struct Workspace {
    t_half: Vec<f64>,
    tau: Vec<f64>,
    ssa: Vec<f64>,
    asym: Vec<f64>,
    b_half: Vec<f64>,
    b_layer: Vec<f64>,
    layers: Vec<LayerResponse>,
    s1: Vec<f64>,
    s2: Vec<f64>,
}

impl Workspace {
    /// Scratch for `nk` layers.
    pub fn new(nk: usize) -> Self {
        Self {
            t_half: vec![0.0; nk + 1],
            tau: vec![0.0; nk],
            ssa: vec![0.0; nk],
            asym: vec![0.0; nk],
            b_half: vec![0.0; nk + 1],
            b_layer: vec![0.0; nk],
            layers: vec![LayerResponse::default(); nk],
            s1: vec![0.0; nk + 1],
            s2: vec![0.0; nk + 1],
        }
    }
}

/// Column radiation driver: an optics model for each spectral range plus
/// solver settings. `Send + Sync`, so one instance serves all threads.
pub struct ColumnRadiation<L: LongwaveOptics, S: ShortwaveOptics> {
    /// Longwave optics.
    pub longwave: L,
    /// Shortwave optics.
    pub shortwave: S,
    /// Angular quadrature for longwave fluxes.
    pub quadrature: AngularQuadrature,
    /// Apply delta-Eddington scaling to shortwave optics (Joseph et al. 1976).
    pub delta_scaling: bool,
}

impl<L: LongwaveOptics, S: ShortwaveOptics> ColumnRadiation<L, S> {
    /// Driver with default settings: three Gauss angles, delta scaling on.
    pub fn new(longwave: L, shortwave: S) -> Self {
        Self {
            longwave,
            shortwave,
            quadrature: AngularQuadrature::default(),
            delta_scaling: true,
        }
    }

    /// Computes fluxes and heating rates of `col` into `out`.
    pub fn compute(&self, col: &Column, ws: &mut Workspace, out: &mut ColumnOutput) {
        let nk = col.t_layer.len();
        assert!(nk >= 1, "column needs at least one layer");
        assert_eq!(col.p_half.len(), nk + 1, "p_half must have K+1 values");
        assert_eq!(col.cp.len(), nk, "cp must have K values");
        assert_eq!(ws.tau.len(), nk, "workspace size does not match the column");
        assert_eq!(
            out.dtdt_sw.len(),
            nk,
            "output size does not match the column"
        );
        for k in 0..nk {
            assert!(
                col.p_half[k + 1] > col.p_half[k],
                "p_half must increase downward"
            );
        }
        resolve_half_temperatures(col, &mut ws.t_half);

        // Longwave.
        out.lw_up.fill(0.0);
        out.lw_down.fill(0.0);
        for i in 0..self.longwave.n_points() {
            let b_s = self.longwave.point(
                col,
                &ws.t_half,
                i,
                &mut ws.tau,
                &mut ws.b_layer,
                &mut ws.b_half,
            );
            fluxes_no_scattering(
                &self.quadrature,
                &ws.tau,
                &ws.b_layer,
                &ws.b_half,
                b_s,
                col.surface.emissivity,
                0.0,
                &mut out.lw_up,
                &mut out.lw_down,
                &mut ws.s1,
            );
        }

        // Shortwave.
        out.sw_up.fill(0.0);
        out.sw_down.fill(0.0);
        out.sw_down_direct.fill(0.0);
        if col.cos_zenith > 0.0 && col.toa_solar_flux > 0.0 {
            let mu0 = col.cos_zenith;
            for i in 0..self.shortwave.n_points() {
                let frac = self
                    .shortwave
                    .point(col, i, &mut ws.tau, &mut ws.ssa, &mut ws.asym);
                for k in 0..nk {
                    let (t, w, g) = if self.delta_scaling {
                        delta_scale(ws.tau[k], ws.ssa[k], ws.asym[k])
                    } else {
                        (ws.tau[k], ws.ssa[k], ws.asym[k])
                    };
                    ws.layers[k] = layer_response(t, w, g, mu0);
                }
                adding(
                    &ws.layers,
                    frac * col.toa_solar_flux * mu0,
                    col.surface.albedo_direct,
                    col.surface.albedo_diffuse,
                    &mut out.sw_up,
                    &mut out.sw_down,
                    &mut out.sw_down_direct,
                    &mut ws.s1,
                    &mut ws.s2,
                );
            }
        }

        // Heating rates from flux convergence.
        heating_rates(col, out);
    }
}

impl<L: LongwaveOptics, S: ShortwaveOptics> ColumnRadiation<L, S> {
    /// Like [`compute`](Self::compute) with clouds, using the Tripleclouds
    /// solver (`tripleclouds`) for both spectral ranges: clear sky and two
    /// cloudy regions per layer, exponential–random overlap, longwave
    /// scattering by clouds, Planck source linear in optical depth between
    /// half levels with diffusivity 1.66 (ecRad's scheme). Clear-sky
    /// fluxes of the same calculation are not returned. The quadrature and
    /// delta-scaling settings of the driver do not apply (cloud optics are
    /// delta-Eddington scaled, gases are not, as ecRad).
    pub fn compute_all_sky(
        &self,
        col: &Column,
        clouds: &Clouds,
        ws: &mut Workspace,
        out: &mut ColumnOutput,
    ) {
        self.compute_tripleclouds(col, Some(clouds), None, ws, out);
    }

    /// [`compute_all_sky`](Self::compute_all_sky) with optional clouds and
    /// aerosols. Aerosols (IFS classes, ecRad general aerosol optics)
    /// absorb in the longwave (no longwave aerosol scattering, as the IFS)
    /// and absorb and scatter in the shortwave, delta-Eddington scaled and
    /// added to the clear-sky gas optics. Hydrophilic aerosols use the
    /// relative-humidity bin of each layer
    /// ([`relative_humidity`](crate::aerosol_optics::relative_humidity) at
    /// the layer's midpoint pressure and mean half-level temperature).
    pub fn compute_tripleclouds(
        &self,
        col: &Column,
        clouds: Option<&Clouds>,
        aerosols: Option<&Aerosols>,
        ws: &mut Workspace,
        out: &mut ColumnOutput,
    ) {
        let nk = col.t_layer.len();
        assert!(nk >= 2, "column needs at least two layers");
        assert_eq!(col.p_half.len(), nk + 1, "p_half must have K+1 values");
        assert_eq!(col.cp.len(), nk, "cp must have K values");
        let zeros = vec![0.0; nk];
        let clear = Clouds {
            fraction: &zeros,
            liquid_water_path: &zeros,
            ice_water_path: &zeros,
            liquid_effective_radius: &zeros,
            ice_effective_radius: &zeros,
            fractional_std: 0.0,
            decorrelation_length: 1.0,
        };
        let clouds = clouds.unwrap_or(&clear);
        for a in [
            clouds.fraction,
            clouds.liquid_water_path,
            clouds.ice_water_path,
            clouds.liquid_effective_radius,
            clouds.ice_effective_radius,
        ] {
            assert_eq!(a.len(), nk, "cloud fields must have K values");
        }
        assert!(clouds.decorrelation_length > 0.0);
        for k in 0..nk {
            assert!(
                col.p_half[k + 1] > col.p_half[k],
                "p_half must increase downward"
            );
        }
        resolve_half_temperatures(col, &mut ws.t_half);
        // Aerosol layer inputs: RH bin and air mass per area.
        let aerosol_layers: Option<(&Aerosols, Vec<usize>, Vec<f64>)> = aerosols.map(|a| {
            assert_eq!(
                a.mass_mixing_ratio.len(),
                crate::aerosol_optics::IFS_CLASSES.len(),
                "aerosols need the 13 IFS classes"
            );
            for m in a.mass_mixing_ratio {
                assert_eq!(m.len(), nk, "aerosol fields must have K values");
            }
            let opt = self
                .shortwave
                .aerosol()
                .or(self.longwave.aerosol())
                .expect("optics model without aerosol optics");
            let irh = (0..nk)
                .map(|k| {
                    let p = 0.5 * (col.p_half[k] + col.p_half[k + 1]);
                    let t = 0.5 * (ws.t_half[k] + ws.t_half[k + 1]);
                    opt.rh_index(relative_humidity(col.q_vapour[k], p, t))
                })
                .collect();
            let air = (0..nk)
                .map(|k| (col.p_half[k + 1] - col.p_half[k]) / col.gravity)
                .collect();
            (a, irh, air)
        });
        let aerosol_at = |opt: &AerosolOptics, i: usize, k: usize| -> [f64; 3] {
            let (a, irh, air) = aerosol_layers.as_ref().unwrap();
            let m: Vec<f64> = a.mass_mixing_ratio.iter().map(|c| c[k]).collect();
            opt.layer(i, &m, irh[k], air[k])
        };
        let settings = Settings::default();
        // Overlap parameter between layers k and k+1 from the hydrostatic
        // distance between their midpoints (ecRad set_overlap_param).
        let r_over_g = worldsim_constants::si::K * worldsim_constants::si::N_A
            / (crate::rayleigh::dry_air_molar_mass(col.gases.co2) * col.gravity);
        let op: Vec<f64> = (0..nk - 1)
            .map(|k| {
                let dz = if col.p_half[k] > 0.0 {
                    0.5 * r_over_g * ws.t_half[k + 1] * (col.p_half[k + 2] / col.p_half[k]).ln()
                } else {
                    r_over_g * ws.t_half[k + 1] * (col.p_half[k + 2] / col.p_half[k + 1]).ln()
                };
                (-dz / clouds.decorrelation_length).exp()
            })
            .collect();
        let fsd = vec![clouds.fractional_std; nk];
        let geometry = CloudGeometry {
            fraction: clouds.fraction,
            fractional_std: &fsd,
            overlap_param: &op,
        };
        let in_cloud = |k: usize| {
            let c = clouds.fraction[k].max(settings.cloud_fraction_threshold);
            (
                (
                    clouds.liquid_water_path[k] / c,
                    clouds.liquid_effective_radius[k],
                ),
                (clouds.ice_water_path[k] / c, clouds.ice_effective_radius[k]),
            )
        };
        let cloud_optics = |i: usize, lw: bool| -> Vec<Optics> {
            (0..nk)
                .map(|k| {
                    if clouds.fraction[k] <= 0.0 {
                        return Optics::default();
                    }
                    let (l, ic) = in_cloud(k);
                    if lw {
                        self.longwave.cloud(i, l, ic)
                    } else {
                        self.shortwave.cloud(i, l, ic)
                    }
                    .expect("optics model without cloud optics")
                })
                .collect()
        };

        // Longwave.
        let ng = self.longwave.n_points();
        let pi = std::f64::consts::PI;
        let (mut gas, mut cl, mut planck) = (vec![], vec![], vec![]);
        let (mut emission, mut albedo) = (vec![0.0; ng], vec![0.0; ng]);
        for i in 0..ng {
            let b_s = self.longwave.point(
                col,
                &ws.t_half,
                i,
                &mut ws.tau,
                &mut ws.b_layer,
                &mut ws.b_half,
            );
            if aerosol_layers.is_some() {
                let opt = self
                    .longwave
                    .aerosol()
                    .expect("longwave model without aerosol optics");
                for k in 0..nk {
                    let [od, scat, _] = aerosol_at(opt, i, k);
                    ws.tau[k] += od - scat;
                }
            }
            gas.push(ws.tau.clone());
            planck.push(ws.b_half.iter().map(|b| pi * b).collect::<Vec<f64>>());
            emission[i] = col.surface.emissivity * pi * b_s;
            albedo[i] = 1.0 - col.surface.emissivity;
            cl.push(cloud_optics(i, true));
        }
        let f =
            tripleclouds::longwave(&gas, &cl, &planck, &emission, &albedo, &geometry, &settings);
        out.lw_up.copy_from_slice(&f.up);
        out.lw_down.copy_from_slice(&f.dn);

        // Shortwave.
        out.sw_up.fill(0.0);
        out.sw_down.fill(0.0);
        out.sw_down_direct.fill(0.0);
        if col.cos_zenith > 0.0 && col.toa_solar_flux > 0.0 {
            let ng = self.shortwave.n_points();
            let (mut gas, mut cl, mut incoming) = (vec![], vec![], vec![0.0; ng]);
            for i in 0..ng {
                let frac = self
                    .shortwave
                    .point(col, i, &mut ws.tau, &mut ws.ssa, &mut ws.asym);
                incoming[i] = frac * col.toa_solar_flux;
                let aer = aerosol_layers.as_ref().map(|_| {
                    self.shortwave
                        .aerosol()
                        .expect("shortwave model without aerosol optics")
                });
                gas.push(
                    (0..nk)
                        .map(|k| {
                            let (od, ssa, asym) = (ws.tau[k], ws.ssa[k], ws.asym[k]);
                            let Some(opt) = aer else {
                                return Optics { od, ssa, asym };
                            };
                            // Aerosol delta-Eddington scaled (ecRad
                            // `delta_eddington_extensive`), then added.
                            let [a_od, a_scat, a_scat_g] = aerosol_at(opt, i, k);
                            let g = if a_scat > 0.0 { a_scat_g / a_scat } else { 0.0 };
                            let f = g * g;
                            let a_od = a_od - a_scat * f;
                            let a_scat_g = a_scat_g - a_scat * f;
                            let a_scat = a_scat * (1.0 - f);
                            let scat = ssa * od + a_scat;
                            let total = od + a_od;
                            Optics {
                                od: total,
                                ssa: (scat / total.max(1e-24)).min(1.0),
                                asym: (asym * ssa * od + a_scat_g) / scat.max(1e-24),
                            }
                        })
                        .collect::<Vec<_>>(),
                );
                cl.push(cloud_optics(i, false));
            }
            let f = tripleclouds::shortwave(
                &gas,
                &cl,
                &incoming,
                col.cos_zenith,
                &vec![col.surface.albedo_direct; ng],
                &vec![col.surface.albedo_diffuse; ng],
                &geometry,
                &settings,
            );
            out.sw_up.copy_from_slice(&f.up);
            out.sw_down.copy_from_slice(&f.dn);
            out.sw_down_direct.copy_from_slice(&f.dn_direct);
        }
        heating_rates(col, out);
    }
}

fn heating_rates(col: &Column, out: &mut ColumnOutput) {
    let nk = col.t_layer.len();
    for k in 0..nk {
        let dp = col.p_half[k + 1] - col.p_half[k];
        let c = col.gravity / (col.cp[k] * dp);
        let net_sw_top = out.sw_up[k] - out.sw_down[k];
        let net_sw_bot = out.sw_up[k + 1] - out.sw_down[k + 1];
        let net_lw_top = out.lw_up[k] - out.lw_down[k];
        let net_lw_bot = out.lw_up[k + 1] - out.lw_down[k + 1];
        out.dtdt_sw[k] = c * (net_sw_bot - net_sw_top);
        out.dtdt_lw[k] = c * (net_lw_bot - net_lw_top);
    }
    out.surface_sw_absorbed = out.sw_down[nk] - out.sw_up[nk];
    out.surface_lw_down = out.lw_down[nk];
}

/// Half-level temperatures: given, or interpolated linearly in ln p between
/// layer midpoints (midpoint pressure (p_k + p_k+1)/2), extrapolated to the top half level, and the surface
/// temperature at the bottom half level.
pub fn resolve_half_temperatures(col: &Column, t_half: &mut [f64]) {
    let nk = col.t_layer.len();
    if let Some(t) = col.t_half {
        assert_eq!(t.len(), nk + 1, "t_half must have K+1 values");
        t_half.copy_from_slice(t);
        return;
    }
    // Layer midpoint pressure (p_k + p_k+1)/2, finite also for a top layer
    // that reaches p = 0.
    let lnp_mid = |k: usize| (0.5 * (col.p_half[k] + col.p_half[k + 1])).ln();
    for k in 1..nk {
        let (a, b) = (lnp_mid(k - 1), lnp_mid(k));
        let x = col.p_half[k].ln();
        let w = (x - a) / (b - a);
        t_half[k] = col.t_layer[k - 1] + w * (col.t_layer[k] - col.t_layer[k - 1]);
    }
    // Top: the layer temperature (no information above; an isothermal
    // extrapolation avoids overshoot at p → 0).
    t_half[0] = col.t_layer[0];
    t_half[nk] = col.t_surface;
}

/// A grey absorber: one spectral point with optical depth κ Δp / g and
/// source B = σT⁴/π. An idealisation (no real gas is grey) used for
/// analytic verification and idealised climate experiments.
#[derive(Debug, Clone, Copy)]
pub struct GreyLongwave {
    /// Mass absorption coefficient κ, m² kg⁻¹.
    pub mass_absorption: f64,
}

impl LongwaveOptics for GreyLongwave {
    fn n_points(&self) -> usize {
        1
    }
    fn point(
        &self,
        col: &Column,
        t_half: &[f64],
        _i: usize,
        tau: &mut [f64],
        b_layer: &mut [f64],
        b_half: &mut [f64],
    ) -> f64 {
        let sigma_pi = worldsim_constants::exact::stefan_boltzmann() / std::f64::consts::PI;
        for k in 0..tau.len() {
            tau[k] = self.mass_absorption * (col.p_half[k + 1] - col.p_half[k]) / col.gravity;
            b_layer[k] = sigma_pi * col.t_layer[k].powi(4);
        }
        for (b, t) in b_half.iter_mut().zip(t_half) {
            *b = sigma_pi * t.powi(4);
        }
        sigma_pi * col.t_surface.powi(4)
    }
}

/// Grey shortwave optics: one spectral point with uniform mass extinction,
/// single-scattering albedo and asymmetry. An idealisation for verification.
#[derive(Debug, Clone, Copy)]
pub struct GreyShortwave {
    /// Mass extinction coefficient, m² kg⁻¹.
    pub mass_extinction: f64,
    /// Single-scattering albedo.
    pub ssa: f64,
    /// Asymmetry parameter.
    pub asymmetry: f64,
}

impl ShortwaveOptics for GreyShortwave {
    fn n_points(&self) -> usize {
        1
    }
    fn point(
        &self,
        col: &Column,
        _i: usize,
        tau: &mut [f64],
        ssa: &mut [f64],
        asym: &mut [f64],
    ) -> f64 {
        for k in 0..tau.len() {
            tau[k] = self.mass_extinction * (col.p_half[k + 1] - col.p_half[k]) / col.gravity;
            ssa[k] = self.ssa;
            asym[k] = self.asymmetry;
        }
        1.0
    }
}
