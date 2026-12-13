//! Couples the surface models ([`crate::surface::LandColumn`],
//! [`crate::sea_ice::SeaIceSlab`]) to the global atmosphere
//! (`worldsim_fluids::primitive::PrimitiveEquations`) through its surface
//! interface:
//!
//! 1. before an atmosphere step, every grid column's surface shows its
//!    skin state (`set_surface`);
//! 2. the atmosphere steps, computing radiation and turbulent fluxes at
//!    those skin states (`surface_exchange`: step means, exactly what it
//!    took);
//! 3. each surface solves its energy balance implicitly against those
//!    fluxes and their derivatives, and the differences between the
//!    fluxes it used and those the atmosphere took go back as corrections
//!    the atmosphere applies in its next step (`add_surface_correction`),
//!    so energy and water balance exactly across the interface, lagged by
//!    one step.
//!
//! Over open water the roughness follows from the friction velocity and
//! the kinematic viscosity of the air, ν = μ/ρ, with μ from
//! Chapman–Enskog mixture-averaged transport (`worldsim_chemistry::
//! transport`, GRI-Mech 3.0 data) of dry air of the CIPM-2007 composition
//! (Picard, Davis, Gläser, Fujii, Metrologia 45, 149 (2008), Table 1: N₂,
//! O₂, Ar and CO₂, which make up all but 2.9 × 10⁻⁵ of it) and ρ from the
//! ideal-gas law with the CIPM-2007 molar mass. Model card:
//! `docs/models/surface-energy-balance.md`.

use crate::snow::AirState;
use rayon::prelude::*;
use worldsim_chemistry::transport::MixtureAveraged;
use worldsim_chemistry::Mechanism;
use worldsim_constants::exact;
use worldsim_fluids::primitive::{PrimitiveEquations, Roughness, SurfaceColumn, SurfaceExchange};
use worldsim_thermo::humid_air::DRY_AIR_MOLAR_MASS;
use worldsim_units::prelude::*;
use worldsim_units::si::time::second;

use crate::sea_ice::SeaIceSlab;
use crate::surface::{LandColumn, SurfaceError, SurfaceExchange as Exchange, SurfaceForcing};

/// Dry air of the CIPM-2007 reference composition (mole fractions of its
/// four main constituents, Picard et al. 2008, Table 1).
const AIR: [(&str, f64); 4] = [
    ("N2", 0.780_848),
    ("O2", 0.209_390),
    ("AR", 0.009_332),
    ("CO2", 0.000_40),
];

/// Viscosity of dry air from kinetic theory.
pub struct AirViscosity {
    transport: MixtureAveraged,
    x: Vec<f64>,
}

impl AirViscosity {
    /// Builds the mixture from the GRI-Mech 3.0 transport data.
    pub fn new() -> Self {
        let mech = Mechanism::gri30().restrict_to_elements(&["N", "O", "AR", "C"]);
        let transport = MixtureAveraged::gri30(&mech).expect("GRI-Mech 3.0 transport data");
        let mut x = vec![0.0; mech.n_species()];
        let total: f64 = AIR.iter().map(|(_, v)| v).sum();
        for (name, v) in AIR {
            x[mech
                .species_index(name)
                .expect("air species in GRI-Mech 3.0")] = v / total;
        }
        Self { transport, x }
    }

    /// Dynamic viscosity μ at `t` K, Pa s.
    pub fn dynamic(&self, t: f64) -> f64 {
        self.transport.viscosity(t, &self.x)
    }

    /// Kinematic viscosity ν = μ/ρ at `t` K and `p` Pa, m² s⁻¹ (dry ideal
    /// gas, ρ = p M_a/(R T)).
    pub fn kinematic(&self, t: f64, p: f64) -> f64 {
        let rho = p * DRY_AIR_MOLAR_MASS / (exact::molar_gas_constant() * t);
        self.dynamic(t) / rho
    }
}

impl Default for AirViscosity {
    fn default() -> Self {
        Self::new()
    }
}

/// The surface under one atmosphere column.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceTile {
    /// Land with fixed roughness lengths (momentum, heat, moisture), m.
    Land {
        /// The soil column.
        column: LandColumn,
        /// Roughness lengths z₀ₘ, z₀ₕ, z₀q, m.
        roughness: [f64; 3],
    },
    /// Ocean, open or ice-covered; `ice_roughness` (z₀ₘ, z₀ₕ, z₀q, m)
    /// applies while ice covers it.
    Ocean {
        /// The slab and its ice.
        slab: SeaIceSlab,
        /// Roughness lengths of the ice surface, m.
        ice_roughness: [f64; 3],
    },
}

/// The planet's surface, one tile per atmosphere grid column (in the
/// atmosphere's grid order).
pub struct PlanetSurface {
    /// Tiles in grid order.
    pub tiles: Vec<SurfaceTile>,
    air: AirViscosity,
    /// Exchange of the last step, per tile.
    last: Vec<Option<Exchange>>,
}

impl PlanetSurface {
    /// A surface of `tiles`, in the atmosphere's grid order.
    pub fn new(tiles: Vec<SurfaceTile>) -> Self {
        let n = tiles.len();
        Self {
            tiles,
            air: AirViscosity::new(),
            last: vec![None; n],
        }
    }

    /// What the last step exchanged at each tile.
    pub fn last_exchange(&self) -> &[Option<Exchange>] {
        &self.last
    }

    /// Skin states for the atmosphere, under surface pressures `ps` (Pa).
    pub fn columns(&self, ps: &[f64]) -> Result<Vec<SurfaceColumn>, SurfaceError> {
        assert_eq!(ps.len(), self.tiles.len());
        self.tiles
            .iter()
            .zip(ps)
            .map(|(tile, &p)| {
                let fixed = |r: [f64; 3]| Roughness::Fixed {
                    z0m: r[0],
                    z0h: r[1],
                    z0q: r[2],
                };
                let (v, roughness) = match tile {
                    SurfaceTile::Land { column, roughness } => (column.view(p), fixed(*roughness)),
                    SurfaceTile::Ocean {
                        slab,
                        ice_roughness,
                    } => {
                        let v = slab.view(p)?;
                        let r = if slab.ice_covered() {
                            fixed(*ice_roughness)
                        } else {
                            Roughness::Ocean {
                                air_kinematic_viscosity: self.air.kinematic(v.t_skin, p),
                            }
                        };
                        (v, r)
                    }
                };
                Ok(SurfaceColumn {
                    t_skin: v.t_skin,
                    q_surface: v.q_surface,
                    roughness,
                    albedo_direct: v.albedo,
                    albedo_diffuse: v.albedo,
                    emissivity: v.emissivity,
                })
            })
            .collect()
    }

    /// Advances every tile by `dt` s against the atmosphere's exchange of
    /// its last step, with the air of its lowest level `air` (for the
    /// density of new snow); returns the corrections [ΔH, ΔE] for the
    /// atmosphere.
    pub fn step(
        &mut self,
        dt: f64,
        exchange: &[SurfaceExchange],
        ps: &[f64],
        air: &[AirState],
    ) -> Result<Vec<[f64; 2]>, SurfaceError> {
        assert_eq!(exchange.len(), self.tiles.len());
        assert_eq!(air.len(), self.tiles.len());
        // Tiles are independent: step them in parallel.
        let outs: Vec<Exchange> = self
            .tiles
            .par_iter_mut()
            .zip(exchange.par_iter())
            .enumerate()
            .map(|(i, (tile, x))| {
                let f = SurfaceForcing {
                    pressure: ps[i],
                    shortwave_down: x.sw_down,
                    longwave_down: x.lw_down,
                    sensible: x.sensible_heat,
                    evaporation: x.evaporation,
                    dsensible_dts: x.dsensible_dtskin,
                    devaporation_dqs: x.devaporation_dqsurface,
                    rain: x.rain,
                    snow: x.snow,
                    air_temperature: air[i].temperature,
                    wind_speed: air[i].wind_speed,
                };
                let mut out = match tile {
                    SurfaceTile::Land { column, .. } => column.step(dt, &f)?,
                    SurfaceTile::Ocean { slab, .. } => slab.step(dt, &f)?,
                };
                // The atmosphere radiated with the skin it was shown; the
                // surface emitted from its new skin. The difference goes to
                // the atmosphere with the sensible-heat correction, so the
                // energy that crossed the interface is the same on both
                // sides.
                out.correction[0] += out.longwave_up - x.lw_up;
                Ok(out)
            })
            .collect::<Result<_, SurfaceError>>()?;
        let corrections = outs.iter().map(|o| o.correction).collect();
        for (last, out) in self.last.iter_mut().zip(outs) {
            *last = Some(out);
        }
        Ok(corrections)
    }

    /// One coupled step: shows the atmosphere the surface, steps it by
    /// `dt` s, steps the surface against what it took, and queues the
    /// corrections for the atmosphere's next step.
    pub fn couple(&mut self, model: &mut PrimitiveEquations, dt: f64) -> Result<(), SurfaceError> {
        let ps = model.surface_pressure();
        model.set_surface(self.columns(&ps)?);
        model.step(Time::new::<second>(dt));
        let ps = model.surface_pressure();
        let air = model.map_columns(|c| {
            let k = c.t.len() - 1;
            AirState {
                temperature: c.t[k],
                wind_speed: c.u[k].hypot(c.v[k]),
            }
        });
        let corrections = self.step(dt, model.surface_exchange(), &ps, &air)?;
        model.add_surface_correction(corrections);
        Ok(())
    }

    /// Heat held by each tile, J m⁻²: soil (or conduction column) and
    /// snow on land; slab, ice and snow at sea.
    pub fn heat(&self) -> Vec<f64> {
        self.tiles
            .iter()
            .map(|t| match t {
                SurfaceTile::Land { column, .. } => column.heat_content() + column.snow.enthalpy(),
                SurfaceTile::Ocean { slab, .. } => slab.enthalpy(),
            })
            .collect()
    }

    /// Enthalpy fresh water has carried into each tile so far, J m⁻².
    pub fn water_enthalpy(&self) -> Vec<f64> {
        self.tiles
            .iter()
            .map(|t| match t {
                SurfaceTile::Land { column, .. } => column.water_enthalpy(),
                SurfaceTile::Ocean { slab, .. } => slab.water_enthalpy(),
            })
            .collect()
    }

    /// Water held by each tile (land: snow and the running total handed
    /// to the ground), kg m⁻².
    pub fn water(&self) -> Vec<f64> {
        self.tiles
            .iter()
            .map(|t| match t {
                SurfaceTile::Land { column, .. } => column.water(),
                SurfaceTile::Ocean { slab, .. } => slab.total_mass() - slab.salt(),
            })
            .collect()
    }
}
