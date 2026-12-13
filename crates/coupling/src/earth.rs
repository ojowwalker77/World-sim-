//! Present-day Earth for the climate loop: where the land and the ice
//! sheets are, what the air holds besides water, and a surface to start
//! from.
//!
//! - Land and glaciated fractions on a 1° grid, rasterised from the
//!   Natural Earth 1:110m land and glaciated-area polygons (public domain;
//!   `data/land_fraction_1deg.txt`, `tools/coupling/gen_land_fraction.py`),
//!   averaged over each model column's cell.
//! - CO₂, CH₄, N₂O and a zonal-mean ozone climatology from the RFMIP-IRF
//!   present-day experiment (Pincus, Forster & Stevens 2016, GMD 9, 3447;
//!   `data/ozone_rfmip_zonal.txt`, `tools/coupling/gen_ozone.py`).
//! - [`present_day_surface`]: a tile per column — land (loam ground,
//!   CLM5 soil albedo and bare-soil roughness, ice sheets under fresh
//!   snow) where the cell is mostly land, slab ocean elsewhere.
//!
//! Model card: `docs/models/climate-loop.md` ("Present-day Earth").

use std::f64::consts::PI;
use std::sync::OnceLock;

use worldsim_fluids::sphere::SphericalHarmonics;
use worldsim_thermo::seawater::{freezing_temperature_si, STANDARD_PRESSURE};

use crate::atmosphere_surface::{PlanetSurface, SurfaceTile};
use crate::ground::{Ground, GroundError, GroundLayer};
use crate::sea_ice::SeaIceSlab;
use crate::snow::{self, SnowPack};
use crate::soil::SoilTexture;
use crate::surface::{LandColumn, SurfaceError};

const FRACTIONS: &str = include_str!("../data/land_fraction_1deg.txt");
const OZONE: &str = include_str!("../data/ozone_rfmip_zonal.txt");
const AIR: &str = include_str!("../data/air_rfmip_zonal.txt");

/// Sub-points per 1° cell in the fraction file.
const SUB_POINTS: f64 = 400.0;

/// Land and glaciated fractions, 180 × 360, row 0 at 89.5° S, column 0 at
/// 179.5° W.
struct Fractions {
    land: Vec<f64>,
    glaciated: Vec<f64>,
}

fn fractions() -> &'static Fractions {
    static F: OnceLock<Fractions> = OnceLock::new();
    F.get_or_init(|| {
        let mut land = Vec::with_capacity(180 * 360);
        let mut glaciated = Vec::with_capacity(180 * 360);
        let mut block = "";
        for line in FRACTIONS.lines().filter(|l| !l.starts_with('#')) {
            if let Some(name) = line.strip_prefix("block ") {
                block = if name == "land" { "land" } else { "glaciated" };
                continue;
            }
            let row = line
                .split_whitespace()
                .map(|x| x.parse::<f64>().expect("fraction file") / SUB_POINTS);
            match block {
                "land" => land.extend(row),
                _ => glaciated.extend(row),
            }
        }
        assert_eq!(land.len(), 180 * 360);
        assert_eq!(glaciated.len(), 180 * 360);
        Fractions { land, glaciated }
    })
}

/// Land fraction of the 1° cell holding the point (`lat`, `lon`, rad).
pub fn land_fraction_at(lat: f64, lon: f64) -> f64 {
    let r = ((lat.to_degrees() + 90.0).floor() as isize).clamp(0, 179) as usize;
    let c = ((lon.to_degrees() + 180.0).rem_euclid(360.0).floor() as usize).min(359);
    fractions().land[r * 360 + c]
}

/// Land and glaciated fractions of every model column (latitude-major,
/// the grid order of `t`): the area-weighted mean of the 1° cells whose
/// centres fall in the column's cell. Cell edges lie halfway (in
/// latitude) between Gaussian latitudes and at the poles, and halfway
/// between longitudes.
pub fn surface_fractions(t: &SphericalHarmonics) -> (Vec<f64>, Vec<f64>) {
    let f = fractions();
    let lats: Vec<f64> = t.sin_latitudes().iter().map(|m| m.asin()).collect();
    let nlon = t.nlon();
    let dlon = 2.0 * PI / nlon as f64;
    let mut land = Vec::with_capacity(lats.len() * nlon);
    let mut ice = Vec::with_capacity(lats.len() * nlon);
    for (j, &lat) in lats.iter().enumerate() {
        let south = if j == 0 {
            -0.5 * PI
        } else {
            0.5 * (lats[j - 1] + lat)
        };
        let north = if j + 1 == lats.len() {
            0.5 * PI
        } else {
            0.5 * (lats[j + 1] + lat)
        };
        for i in 0..nlon {
            let lon = t.longitude(i);
            let (mut a, mut l, mut g) = (0.0, 0.0, 0.0);
            for r in 0..180 {
                let phi = (-89.5 + r as f64).to_radians();
                if phi < south || phi >= north {
                    continue;
                }
                let w = phi.cos();
                for c in 0..360 {
                    // Signed distance in longitude from the column centre.
                    let lam = (-179.5 + c as f64).to_radians();
                    let d = (lam - lon + 3.0 * PI).rem_euclid(2.0 * PI) - PI;
                    if d < -0.5 * dlon || d >= 0.5 * dlon {
                        continue;
                    }
                    a += w;
                    l += w * f.land[r * 360 + c];
                    g += w * f.glaciated[r * 360 + c];
                }
            }
            assert!(a > 0.0, "model cell holds no 1° cell centre");
            land.push(l / a);
            ice.push(g / a);
        }
    }
    (land, ice)
}

/// Present-day gases and ozone (RFMIP-IRF experiment 0).
#[derive(Debug, Clone)]
pub struct PresentDayGases {
    /// CO₂, CH₄, N₂O volume mixing ratios, mol mol⁻¹.
    pub well_mixed: [f64; 3],
    /// Pressures of the ozone table, Pa (ascending).
    pressure: Vec<f64>,
    /// Ozone, mol mol⁻¹, per 10° band (85° S first) at `pressure`.
    bands: Vec<Vec<f64>>,
}

impl PresentDayGases {
    /// The vendored table.
    pub fn new() -> Self {
        let mut well_mixed = [0.0; 3];
        let mut pressure = Vec::new();
        let mut bands = Vec::new();
        for line in OZONE.lines().filter(|l| !l.starts_with('#')) {
            let w: Vec<&str> = line.split_whitespace().collect();
            let nums = |s: &[&str]| -> Vec<f64> {
                s.iter().map(|x| x.parse().expect("ozone file")).collect()
            };
            match w[0] {
                "gases" => {
                    for (k, name) in ["co2", "ch4", "n2o"].iter().enumerate() {
                        let i = w.iter().position(|x| x == name).expect("gas");
                        well_mixed[k] = w[i + 1].parse().expect("gas value");
                    }
                }
                "pressure_pa" => pressure = nums(&w[1..]),
                "band" => bands.push(nums(&w[2..])),
                _ => panic!("ozone file: unknown line"),
            }
        }
        assert_eq!(bands.len(), 18);
        Self {
            well_mixed,
            pressure,
            bands,
        }
    }

    /// Ozone volume mixing ratio at pressure `p` Pa and latitude `lat`
    /// rad: linear in latitude between band centres (held beyond 85°) and
    /// in ln p between table pressures (held beyond the table).
    pub fn ozone(&self, p: f64, lat: f64) -> f64 {
        zonal_profile(&self.pressure, &self.bands, p, lat)
    }
}

/// A zonal table (18 bands of 10°, 85° S first, at ascending `pressure`)
/// at pressure `p` Pa and latitude `lat` rad: linear in latitude between
/// band centres (held beyond 85°) and in ln p between table pressures
/// (held beyond the table).
fn zonal_profile(pressure: &[f64], bands: &[Vec<f64>], p: f64, lat: f64) -> f64 {
    let (b, fb) = band_weights(lat);
    let lp = p.max(pressure[0]).ln();
    let n = pressure.len();
    let k = pressure.partition_point(|&q| q.ln() <= lp).clamp(1, n - 1);
    let (l0, l1) = (pressure[k - 1].ln(), pressure[k].ln());
    let fk = ((lp - l0) / (l1 - l0)).clamp(0.0, 1.0);
    let at = |band: &[f64]| band[k - 1] + fk * (band[k] - band[k - 1]);
    (1.0 - fb) * at(&bands[b]) + fb * at(&bands[b + 1])
}

/// The lower band index and the weight of the upper one at `lat` rad.
fn band_weights(lat: f64) -> (usize, f64) {
    let x = ((lat.to_degrees() + 85.0) / 10.0).clamp(0.0, 17.0);
    let b = (x.floor() as usize).min(16);
    (b, x - b as f64)
}

/// Zonal-mean present-day air temperature, water vapour and surface
/// temperature from the 100 RFMIP-IRF present-day profiles (Pincus,
/// Forster & Stevens 2016, GMD 9, 3447), weighted by their site weights in
/// 10° bands (`tools/coupling/gen_present_day_air.py`). A start for the
/// Earth run closer to the real atmosphere than an idealised formula: the
/// sites are snapshots of reanalysis states, about six per band, so the
/// table is a sample of the present climate, not a climatology.
#[derive(Debug, Clone)]
pub struct PresentDayAir {
    pressure: Vec<f64>,
    temperature: Vec<Vec<f64>>,
    water_vapour: Vec<Vec<f64>>,
    surface: Vec<f64>,
}

impl PresentDayAir {
    /// The vendored table.
    pub fn new() -> Self {
        let mut a = Self {
            pressure: Vec::new(),
            temperature: Vec::new(),
            water_vapour: Vec::new(),
            surface: Vec::new(),
        };
        for line in AIR.lines().filter(|l| !l.starts_with('#')) {
            let w: Vec<&str> = line.split_whitespace().collect();
            let nums = |s: &[&str]| -> Vec<f64> {
                s.iter().map(|x| x.parse().expect("air file")).collect()
            };
            match w[0] {
                "pressure_pa" => a.pressure = nums(&w[1..]),
                "surface" => a.surface.push(w[2].parse().expect("air file")),
                "temperature" => a.temperature.push(nums(&w[2..])),
                "water_vapour" => a.water_vapour.push(nums(&w[2..])),
                _ => panic!("air file: unknown line"),
            }
        }
        assert!(a.surface.len() == 18 && a.temperature.len() == 18 && a.water_vapour.len() == 18);
        a
    }

    /// Air temperature, K, at pressure `p` Pa and latitude `lat` rad.
    pub fn temperature(&self, p: f64, lat: f64) -> f64 {
        zonal_profile(&self.pressure, &self.temperature, p, lat)
    }

    /// Water vapour amount fraction, mol mol⁻¹ (moist-air basis, as RFMIP).
    pub fn water_vapour(&self, p: f64, lat: f64) -> f64 {
        zonal_profile(&self.pressure, &self.water_vapour, p, lat)
    }

    /// Specific humidity, kg kg⁻¹: x M_w / (x M_w + (1 − x) M_a), with the
    /// IAPWS-95 water and CIPM-2007 dry-air molar masses.
    pub fn specific_humidity(&self, p: f64, lat: f64) -> f64 {
        let x = self.water_vapour(p, lat);
        let mw = worldsim_thermo::iapws95::WATER.molar_mass;
        let ma = worldsim_thermo::humid_air::DRY_AIR_MOLAR_MASS;
        x * mw / (x * mw + (1.0 - x) * ma)
    }

    /// Surface (skin) temperature, K, at latitude `lat` rad.
    pub fn surface_temperature(&self, lat: f64) -> f64 {
        let (b, fb) = band_weights(lat);
        (1.0 - fb) * self.surface[b] + fb * self.surface[b + 1]
    }
}

impl Default for PresentDayAir {
    fn default() -> Self {
        Self::new()
    }
}

impl Default for PresentDayGases {
    fn default() -> Self {
        Self::new()
    }
}

/// The aqua-planet experiment's control sea-surface temperature, K:
/// 27 °C (1 − sin²(3φ/2)) within 60° of the equator, 0 °C poleward
/// (Zappa, Lucarini & Navarra 2011, arXiv:1110.2522, §2, after the APE
/// protocol). Used only as a start.
pub fn ape_control_sst(lat: f64) -> f64 {
    let c = if lat.abs() < PI / 3.0 {
        27.0 * (1.0 - (1.5 * lat).sin().powi(2))
    } else {
        0.0
    };
    273.15 + c
}

/// Choices for [`present_day_surface`].
#[derive(Debug, Clone)]
pub struct SurfaceSetup {
    /// Mixed-layer depth of the slab ocean, m.
    pub ocean_depth: f64,
    /// Absolute Salinity of the slab, kg kg⁻¹.
    pub salinity: f64,
    /// Snow-free land albedo.
    pub land_albedo: f64,
    /// Land emissivity.
    pub land_emissivity: f64,
    /// Roughness lengths z₀ₘ, z₀ₕ, z₀q of bare soil, m.
    pub soil_roughness: [f64; 3],
    /// Roughness lengths of glaciers, m.
    pub glacier_roughness: [f64; 3],
    /// Roughness lengths of sea ice, m.
    pub sea_ice_roughness: [f64; 3],
    /// Water equivalent of the fresh snow put on ice sheets at the start,
    /// kg m⁻².
    pub ice_sheet_snow: f64,
    /// Ground layers: (thickness m, cells).
    pub ground_layers: Vec<(f64, usize)>,
    /// Initial soil water pressure head, m.
    pub soil_head: f64,
    /// Soil texture (sand %, clay %, organic matter kg m⁻³).
    pub soil: SoilTexture,
}

impl Default for SurfaceSetup {
    /// See the model card for the sources of these values.
    fn default() -> Self {
        Self {
            ocean_depth: 50.0,
            salinity: 0.035,
            // CLM5 soil colour class 10, mean of dry and saturated, visible
            // and near-infrared weighted equally (CLM5 Tech. Note, Table
            // "Dry and saturated soil albedos").
            land_albedo: 0.265,
            land_emissivity: 0.95,
            // CLM5 bare-soil and glacier z₀ₘ (Meier et al. 2022, via the
            // CLM5 Tech. Note §5); scalar lengths held equal to z₀ₘ.
            soil_roughness: [0.00085, 0.00085, 0.00085],
            glacier_roughness: [0.0023, 0.0023, 0.0023],
            sea_ice_roughness: [1e-3, 1e-4, 1e-4],
            ice_sheet_snow: 1000.0,
            ground_layers: vec![(0.3, 4), (1.7, 4)],
            soil_head: -1.0,
            soil: SoilTexture::new(40.0, 20.0, 0.0),
        }
    }
}

/// The present-day surface under the atmosphere's grid `t`: a land tile
/// where the land fraction is at least ½ (an ice sheet, under
/// `ice_sheet_snow` of fresh snow, where the glaciated fraction is at
/// least half the land), a slab ocean elsewhere. Every tile starts at the
/// skin temperature `t_start(lat, lon)` K (the ocean no colder than its
/// freezing point; ground and snow at that temperature throughout, snow
/// at most 0 °C).
pub fn present_day_surface(
    t: &SphericalHarmonics,
    setup: &SurfaceSetup,
    t_start: impl Fn(f64, f64) -> f64,
) -> Result<PlanetSurface, GroundError> {
    let t_freeze =
        freezing_temperature_si(setup.salinity, STANDARD_PRESSURE).map_err(SurfaceError::from)?;
    let (land, glaciated) = surface_fractions(t);
    let nlon = t.nlon();
    let mut tiles = Vec::with_capacity(land.len());
    for (j, &mu) in t.sin_latitudes().iter().enumerate() {
        let lat = mu.asin();
        for i in 0..nlon {
            let lon = t.longitude(i);
            let q = j * nlon + i;
            let t0 = t_start(lat, lon);
            if land[q] >= 0.5 {
                let layers: Vec<GroundLayer> = setup
                    .ground_layers
                    .iter()
                    .map(|&(thickness, cells)| GroundLayer {
                        thickness,
                        cells,
                        retention: setup.soil.hydraulics(0.0).into(),
                        thermal: setup.soil.thermal(0.0),
                    })
                    .collect();
                let ground = Ground::new(&layers, |_| setup.soil_head, |_| t0)?;
                let mut column =
                    LandColumn::with_ground(ground, setup.land_albedo, setup.land_emissivity);
                let ice_sheet = glaciated[q] >= 0.5 * land[q];
                if ice_sheet {
                    let ts = t0.min(273.15);
                    let rho = snow::fresh_snow_density(ts, 0.0);
                    column.snow = SnowPack::uniform(
                        setup.ice_sheet_snow,
                        10,
                        rho,
                        snow::FRESH_OPTICAL_DIAMETER,
                        |_| ts,
                    )?;
                }
                tiles.push(SurfaceTile::Land {
                    column,
                    roughness: if ice_sheet {
                        setup.glacier_roughness
                    } else {
                        setup.soil_roughness
                    },
                });
            } else {
                tiles.push(SurfaceTile::Ocean {
                    slab: SeaIceSlab::new(setup.ocean_depth, setup.salinity, t0.max(t_freeze))?,
                    ice_roughness: setup.sea_ice_roughness,
                });
            }
        }
    }
    Ok(PlanetSurface::new(tiles))
}
