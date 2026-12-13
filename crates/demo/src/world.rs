//! The demo's world: a river valley with a reservoir and a dam upstream
//! and the riverside town of the reference renders downstream.
//!
//! The landscape is invented (it is not a real place) and is defined once,
//! as a height function, so the flow solver's bed and the picture's ground
//! are the same surface. Buildings and bridge piers stand in the flow as
//! solid obstacles; trees and the bridge deck do not touch the water.
//!
//! Coordinates follow the renderer: metres, +x east, +y up, +z south. The
//! flow solver's plane (x, y) is the scene's (x, z).

use worldsim_render::diorama::TownLayout;
use worldsim_render::math::Rng;

/// West edge of the simulated area, m.
pub const X_WEST: f64 = -1300.0;
/// East edge of the simulated area, m.
pub const X_EAST: f64 = 700.0;
/// North edge (−z) of the simulated area, m.
pub const Z_NORTH: f64 = -260.0;
/// South edge (+z) of the simulated area, m.
pub const Z_SOUTH: f64 = 260.0;

/// Upstream face of the dam, m.
pub const DAM_WEST: f64 = -704.0;
/// Downstream face of the dam, m.
pub const DAM_EAST: f64 = -688.0;
/// Crest of the dam, m above the town's streets.
pub const DAM_CREST: f64 = 14.0;
/// Reservoir level with the dam standing, m: 2 m of freeboard below the
/// crest, kept there by the outlet (see `sim`).
pub const RESERVOIR_LEVEL: f64 = 12.0;

/// Height the hills level off at, m.
pub const HILL_TOP: f64 = 120.0;

/// West end of the town (houses and paved streets), m.
pub const TOWN_WEST: f64 = -380.0;

/// A house: footprint, heights and look.
#[derive(Debug, Clone, Copy)]
pub struct House {
    /// Centre x, m.
    pub x: f64,
    /// Centre z, m.
    pub z: f64,
    /// Half extent of the walls along x, m.
    pub hx: f64,
    /// Half extent of the walls along z, m.
    pub hz: f64,
    /// Storeys.
    pub floors: usize,
    /// Roof pitch, rad.
    pub pitch: f64,
    /// Whether the ridge runs along x.
    pub ridge_along_x: bool,
    /// Wall material (0 or 1).
    pub wall: u8,
    /// Roof material (0 or 1).
    pub roof: u8,
    /// Whether it has a chimney.
    pub chimney: bool,
}

impl House {
    /// Eave height, m (3.2 m storeys).
    pub fn eave(&self) -> f64 {
        3.2 * self.floors as f64
    }
}

/// The whole landscape.
#[derive(Debug, Clone)]
pub struct World {
    /// River, bridge and town hall of the reference scene.
    pub layout: TownLayout,
    /// The houses.
    pub houses: Vec<House>,
}

fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

impl Default for World {
    fn default() -> Self {
        Self::new(TownLayout::default())
    }
}

impl World {
    /// The world around a town layout.
    pub fn new(layout: TownLayout) -> Self {
        let mut w = Self {
            layout,
            houses: Vec::new(),
        };
        w.houses = w.place_houses();
        w
    }

    /// River centre line z(x): the reference town's meander, run straight
    /// out of the box's west and east ends. The flow solver extrapolates
    /// the bed into its boundary ghost cells along each grid line; a quay
    /// wall crossing the last cells of a line at a slant would extrapolate
    /// to a bed far below the real one and pour water in.
    pub fn river_z(&self, x: f64) -> f64 {
        let l = &self.layout;
        let run = 80.0;
        let ends = [(X_EAST - 140.0, 1.0), (X_WEST + 140.0, -1.0)];
        for (x0, dir) in ends {
            let s = (x - x0) * dir;
            if s > 0.0 {
                let z0 = l.river_z(x0);
                let slope = 30.0 / 180.0 * (x0 / 180.0).cos() * dir;
                let s = s.min(run);
                return z0 + slope * (s - s * s / (2.0 * run));
            }
        }
        l.river_z(x)
    }

    /// Half width of the river between the quay walls, m.
    pub fn half_river(&self) -> f64 {
        0.5 * self.layout.river_width
    }

    /// Distance from the nearer quay edge, m (negative inside the channel).
    pub fn bank_distance(&self, x: f64, z: f64) -> f64 {
        (z - self.river_z(x)).abs() - self.half_river()
    }

    /// Half width of the flat valley floor beyond each quay, m: wide where
    /// the town stands, a gorge at the dam, a basin for the reservoir and a
    /// narrow inlet at the west edge.
    pub fn floor_width(&self, x: f64) -> f64 {
        let town = 170.0;
        let gorge = 30.0;
        let basin = 150.0;
        let inlet = 12.0;
        if x >= -350.0 {
            town
        } else if x >= -600.0 {
            gorge + (town - gorge) * smoothstep(-600.0, -350.0, x)
        } else if x >= -760.0 {
            gorge
        } else if x >= -950.0 {
            gorge + (basin - gorge) * (1.0 - smoothstep(-950.0, -760.0, x))
        } else if x >= -1150.0 {
            basin
        } else {
            inlet + (basin - inlet) * smoothstep(-1300.0, -1150.0, x)
        }
    }

    /// Steepness of the valley sides, m per m.
    pub fn hill_slope(&self, x: f64) -> f64 {
        0.12 + 0.3 * (1.0 - smoothstep(-600.0, -350.0, x))
    }

    /// Natural ground (no dam, no buildings): the river bed inside the
    /// quays, flat valley floor at 0 m, rising hills beyond, m.
    pub fn ground(&self, x: f64, z: f64) -> f64 {
        let d = self.bank_distance(x, z);
        if d < 0.0 {
            return self.layout.bed_level;
        }
        let t = d - self.floor_width(x);
        if t <= 0.0 {
            return 0.0;
        }
        // Rounded toe over the first 20 m, then a constant slope.
        let s = self.hill_slope(x);
        let r = 20.0;
        let rise = if t < r {
            s * t * t / (2.0 * r)
        } else {
            s * (t - 0.5 * r)
        };
        // Hills level off into uplands HILL_TOP m high.
        HILL_TOP * (1.0 - (-rise / HILL_TOP).exp())
    }

    /// Whether (x, z) lies in the dam's footprint.
    pub fn in_dam(&self, x: f64, _z: f64) -> bool {
        (DAM_WEST..=DAM_EAST).contains(&x)
    }

    /// Height of the dam's top at (x, z) inside its footprint, m.
    pub fn dam_top(&self, _x: f64, _z: f64) -> f64 {
        DAM_CREST
    }

    /// The obstacle standing at (x, z), if any: its top height, m.
    pub fn obstacle_top(&self, x: f64, z: f64) -> Option<f64> {
        let l = &self.layout;
        if l.in_pier(x, z) {
            return Some(3.6);
        }
        let (hx, hz) = l.hall;
        if (x - hx).abs() < 44.0 && (z - hz).abs() < 26.0 {
            return Some(17.2);
        }
        self.houses
            .iter()
            .find(|h| (x - h.x).abs() < h.hx && (z - h.z).abs() < h.hz)
            .map(House::eave)
    }

    /// Bed of the flow solver at (x, z): ground, raised to the dam's top
    /// while the dam stands and to the top of buildings and piers.
    pub fn bed(&self, x: f64, z: f64, dam_standing: bool) -> f64 {
        let g = self.ground(x, z);
        let mut b = g;
        if dam_standing && self.in_dam(x, z) {
            b = b.max(self.dam_top(x, z));
        }
        if let Some(top) = self.obstacle_top(x, z) {
            b = b.max(g + top);
        }
        b
    }

    /// Manning roughness at (x, z), s m⁻¹ᐟ³ (Chow, *Open-Channel
    /// Hydraulics*, 1959, Table 5-6): 0.030 for the river (clean natural
    /// channel, normal value; the value of the reference renders), 0.016
    /// for the town's paved streets (asphalt, maximum), 0.035 for the
    /// pasture of the valley and hills (high grass, normal).
    pub fn manning(&self, x: f64, z: f64) -> f64 {
        let d = self.bank_distance(x, z);
        if d < 0.0 {
            0.030
        } else if x >= TOWN_WEST && d <= self.floor_width(x) {
            0.016
        } else {
            0.035
        }
    }

    /// Whether the ground at (x, z) is the town's paving (else grass,
    /// river bed or dam).
    pub fn is_paved(&self, x: f64, z: f64) -> bool {
        let d = self.bank_distance(x, z);
        d >= 0.0 && x >= TOWN_WEST && d <= self.floor_width(x) + 4.0
    }

    fn lot_free(&self, x: f64, z: f64) -> bool {
        let l = &self.layout;
        let d = self.bank_distance(x, z);
        if d < 16.0 || d > self.floor_width(x) - 12.0 || !(TOWN_WEST..=X_EAST - 30.0).contains(&x) {
            return false;
        }
        if (x - l.bridge_x).abs() < 16.0 && d < 56.0 {
            return false;
        }
        let (hx, hz) = l.hall;
        (x - hx).abs() >= 70.0 || (z - hz).abs() >= 50.0
    }

    /// Houses on 46 m blocks between 9 m streets, three by two lots a
    /// block, on the flat valley floor of the town (same rules and random
    /// sizes as the reference diorama's houses).
    fn place_houses(&self) -> Vec<House> {
        let mut rng = Rng::new(self.layout.seed, 1);
        let block = 46.0;
        let street = 9.0;
        let mut out = Vec::new();
        let mut bz = Z_NORTH;
        while bz < Z_SOUTH {
            let mut bx = TOWN_WEST;
            while bx < X_EAST {
                for i in 0..3 {
                    for j in 0..2 {
                        let lot_w = block / 3.0;
                        let lot_d = block / 2.0;
                        let cx = bx + lot_w * (i as f64 + 0.5);
                        let cz = bz + lot_d * (j as f64 + 0.5);
                        // Draw every lot's numbers so the layout does not
                        // shift when the free-lot rules change.
                        let r: [f64; 6] = std::array::from_fn(|_| rng.uniform());
                        let chimney = rng.uniform() < 0.35;
                        if !self.lot_free(cx, cz) {
                            continue;
                        }
                        let hx = 0.5 * lot_w * (0.78 + 0.18 * r[0]);
                        let hz = 0.5 * lot_d * (0.72 + 0.2 * r[1]);
                        let along_x = r[4] < 0.5;
                        out.push(House {
                            x: cx,
                            z: cz,
                            hx,
                            hz,
                            floors: 2 + (r[2] * 3.0) as usize,
                            pitch: (38.0 + 14.0 * r[3]).to_radians(),
                            ridge_along_x: along_x,
                            wall: u8::from(r[5] >= 0.55),
                            roof: u8::from(r[5] * 7.3 % 1.0 >= 0.7),
                            chimney,
                        });
                    }
                }
                bx += block + street;
            }
            bz += block + street;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ground_is_continuous_away_from_the_quays() {
        let w = World::default();
        for i in 0..2000 {
            let x = X_WEST + (X_EAST - X_WEST) * i as f64 / 2000.0;
            for k in 0..200 {
                let z = Z_NORTH + (Z_SOUTH - Z_NORTH) * k as f64 / 200.0;
                if w.bank_distance(x, z).abs() < 0.5 {
                    continue;
                }
                let a = w.ground(x, z);
                let b = w.ground(x + 0.01, z + 0.01);
                assert!((a - b).abs() < 0.02, "jump at ({x}, {z}): {a} vs {b}");
            }
        }
    }

    #[test]
    fn houses_stand_on_the_flat_town_floor() {
        let w = World::default();
        assert!(w.houses.len() > 100, "{} houses", w.houses.len());
        for h in &w.houses {
            for (sx, sz) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
                let (x, z) = (h.x + sx * h.hx, h.z + sz * h.hz);
                assert_eq!(w.ground(x, z), 0.0, "house corner ({x}, {z}) off the floor");
            }
        }
    }

    #[test]
    fn dam_closes_the_valley_above_the_reservoir_level() {
        let w = World::default();
        let x = 0.5 * (DAM_WEST + DAM_EAST);
        // Across the whole valley the dam (or the hillside) stands above
        // the reservoir.
        for k in 0..=520 {
            let z = Z_NORTH + k as f64;
            let top = w.bed(x, z, true);
            assert!(top >= DAM_CREST, "gap at z = {z}: {top}");
            assert!(top > RESERVOIR_LEVEL);
        }
    }
}
