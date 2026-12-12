//! A procedural riverside town, the first scene for the miniature look.
//!
//! The layout (blocks of houses, a quay-walled river, a stone bridge and a
//! town hall with a clock tower) is generated from a seed; it is an invented town, not a
//! model of a real place. Every surface uses measured optical data: walls,
//! roofs, stone and earth are ColorChecker paints (BabelColor), the spire,
//! clock faces and finials are gold (Johnson & Christy 1972), trees use the
//! ColorChecker "foliage" patch, and the river is liquid water at the
//! given temperature (IAPWS-95 + R9-97, Pope & Fry absorption).
//!
//! The river surface carries wind waves (Elfouhaily et al. 1997 spectrum,
//! capillary–gravity dispersion) but no current: the engine's river-flow
//! solver is not connected yet (see the model cards).
//!
//! Coordinates: metres, +x east, +y up, +z south.

use crate::geometry::{Bvh, MeshBuilder};
use crate::material::Material;
use crate::math::{Rng, Vec3};
use crate::optics::{bk7_refractive_index, gold, Water};
use crate::spectrum::{colorchecker, Tabulated};
use crate::waves::{water_surface_tension, WaveField, WindSea};
use worldsim_units::prelude::{Pressure, ThermodynamicTemperature};
use worldsim_units::si::{pressure::pascal, thermodynamic_temperature::kelvin};

/// Material slots of the town.
pub mod mat {
    /// Streets and squares.
    pub const GROUND: u32 = 0;
    /// Pale plaster walls.
    pub const WALL_A: u32 = 1;
    /// Warm plaster walls.
    pub const WALL_B: u32 = 2;
    /// Dark roofs.
    pub const ROOF_A: u32 = 3;
    /// Grey roofs.
    pub const ROOF_B: u32 = 4;
    /// Gold leaf.
    pub const GOLD: u32 = 5;
    /// Stone of quays and the bridge.
    pub const STONE: u32 = 6;
    /// The river.
    pub const WATER: u32 = 7;
    /// River bed.
    pub const BED: u32 = 8;
    /// Tree foliage.
    pub const FOLIAGE: u32 = 9;
    /// White walls of the town hall.
    pub const WHITE: u32 = 10;
    /// Window glass.
    pub const GLASS: u32 = 11;
}

/// Town geometry parameters, m.
#[derive(Debug, Clone, Copy)]
pub struct TownLayout {
    /// Seed of the house layout.
    pub seed: u64,
    /// River width between quay walls.
    pub river_width: f64,
    /// Water surface height (ground is at 0).
    pub water_level: f64,
    /// River bed height.
    pub bed_level: f64,
    /// Bridge position along x.
    pub bridge_x: f64,
    /// Town hall centre (x, z).
    pub hall: (f64, f64),
}

impl Default for TownLayout {
    fn default() -> Self {
        Self {
            seed: 7,
            river_width: 60.0,
            water_level: -2.5,
            bed_level: -6.0,
            bridge_x: -60.0,
            hall: (110.0, -95.0),
        }
    }
}

impl TownLayout {
    /// River centre line z(x).
    pub fn river_z(&self, x: f64) -> f64 {
        30.0 * (x / 180.0).sin()
    }
}

/// Materials of the town; the river at `water_temperature` (K) and 1 atm,
/// with wind waves `waves` on it (flat if `None`).
pub fn materials(water_temperature: f64, waves: Option<WaveField>) -> Vec<Material> {
    let water = Water::new(
        ThermodynamicTemperature::new::<kelvin>(water_temperature),
        Pressure::new::<pascal>(101_325.0),
    );
    vec![
        Material::Diffuse(colorchecker("neutral 5 (.70 D)")),
        Material::Diffuse(colorchecker("neutral 8 (.23 D)")),
        Material::Diffuse(colorchecker("light skin")),
        Material::Diffuse(colorchecker("black 2 (1.5 D)")),
        Material::Diffuse(colorchecker("neutral 3.5 (1.05 D)")),
        Material::Metal {
            index: gold().clone(),
            // Burnished gold leaf: RMS slope ≈ 0.28 (α = 0.2). A material
            // property of the finish, chosen, not fitted to an image.
            alpha: 0.2,
        },
        Material::Diffuse(colorchecker("neutral 6.5 (.44 D)")),
        Material::Water {
            water: Box::new(water),
            waves: waves.map(std::sync::Arc::new),
        },
        Material::Diffuse(colorchecker("dark skin")),
        Material::Diffuse(colorchecker("foliage")),
        Material::Diffuse(colorchecker("white 9.5 (.05 D)")),
        Material::Glass(Tabulated::sample(5.0, bk7_refractive_index)),
    ]
}

/// Builds the town's geometry.
pub fn build(layout: &TownLayout) -> Bvh {
    let mut m = MeshBuilder::default();
    let half = layout.river_width / 2.0;
    let far = 6000.0;
    // Ground, quay walls, water and bed in strips along x.
    let dx = 5.0;
    let n = (2.0 * far / dx) as i64;
    for i in 0..n {
        let x0 = -far + dx * i as f64;
        let x1 = x0 + dx;
        let (c0, c1) = (layout.river_z(x0), layout.river_z(x1));
        let (nz0, nz1) = (c0 - half, c1 - half); // north quay edge
        let (sz0, sz1) = (c0 + half, c1 + half); // south quay edge
        let v = Vec3::new;
        // North ground (z from −far to the quay), facing up.
        m.quad(
            v(x0, 0.0, -far),
            v(x0, 0.0, nz0),
            v(x1, 0.0, nz1),
            v(x1, 0.0, -far),
            mat::GROUND,
        );
        m.quad(
            v(x0, 0.0, sz0),
            v(x0, 0.0, far),
            v(x1, 0.0, far),
            v(x1, 0.0, sz1),
            mat::GROUND,
        );
        // Quay walls down to the bed.
        let b = layout.bed_level;
        m.quad(
            v(x0, 0.0, nz0),
            v(x0, b, nz0),
            v(x1, b, nz1),
            v(x1, 0.0, nz1),
            mat::STONE,
        );
        m.quad(
            v(x1, 0.0, sz1),
            v(x1, b, sz1),
            v(x0, b, sz0),
            v(x0, 0.0, sz0),
            mat::STONE,
        );
        // Water surface (normal +y) and bed.
        let wl = layout.water_level;
        m.quad(
            v(x0, wl, nz0),
            v(x0, wl, sz0),
            v(x1, wl, sz1),
            v(x1, wl, nz1),
            mat::WATER,
        );
        m.quad(
            v(x0, b, nz0),
            v(x0, b, sz0),
            v(x1, b, sz1),
            v(x1, b, nz1),
            mat::BED,
        );
    }
    bridge(&mut m, layout);
    hall(&mut m, layout);
    houses(&mut m, layout);
    trees(&mut m, layout);
    Bvh::new(m.triangles)
}

fn bridge(m: &mut MeshBuilder, l: &TownLayout) {
    let x = l.bridge_x;
    let zc = l.river_z(x);
    let half_len = l.river_width / 2.0 + 14.0;
    // Deck with parapets, ramping from the banks to 5 m over the water.
    let segs = 12;
    for i in 0..segs {
        let z0 = zc - half_len + 2.0 * half_len * i as f64 / segs as f64;
        let z1 = z0 + 2.0 * half_len / segs as f64;
        let h = |z: f64| 1.2 + 4.0 * (1.0 - ((z - zc) / half_len).powi(2));
        let zm = 0.5 * (z0 + z1);
        let top = h(zm);
        m.cuboid(
            x,
            zm,
            7.0,
            0.5 * (z1 - z0) + 0.05,
            top - 1.6,
            top,
            0.0,
            mat::STONE,
        );
        m.cuboid(
            x - 6.6,
            zm,
            0.4,
            0.5 * (z1 - z0) + 0.05,
            top,
            top + 1.1,
            0.0,
            mat::STONE,
        );
        m.cuboid(
            x + 6.6,
            zm,
            0.4,
            0.5 * (z1 - z0) + 0.05,
            top,
            top + 1.1,
            0.0,
            mat::STONE,
        );
    }
    for k in [-1.0, 0.0, 1.0] {
        let zp = zc + k * l.river_width / 3.2;
        m.cuboid(x, zp, 6.0, 2.2, l.bed_level, 3.6, 0.0, mat::STONE);
    }
    // Gilded lamp finials on the parapets.
    for k in -3..=3 {
        let zp = zc + k as f64 * half_len / 3.5;
        for side in [-6.6, 6.6] {
            m.sphere(
                Vec3::new(x + side, 6.6 - 0.6 * (k as f64).abs(), zp),
                0.5,
                6,
                mat::GOLD,
            );
        }
    }
}

fn hall(m: &mut MeshBuilder, l: &TownLayout) {
    let (cx, cz) = l.hall;
    // Town hall: a two-storey block with a hipped roof and corner
    // pavilions, and a square clock tower with a gilded spire.
    m.cuboid(cx, cz, 42.0, 24.0, 0.0, 16.0, 0.0, mat::WHITE);
    m.cuboid(cx, cz, 44.0, 26.0, 16.0, 17.2, 0.0, mat::WHITE); // cornice
    windows(m, cx, cz, 42.0, 24.0, 0.0, 2, 8.0, 2.2, 4.6, 5.0);
    m.hip_roof(cx, cz, 43.0, 25.0, 17.2, 24.0, 0.0, mat::ROOF_A);
    for (sx, sz) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
        let (px, pz) = (cx + sx * 38.0, cz + sz * 20.0);
        m.cuboid(px, pz, 6.0, 6.0, 0.0, 20.0, 0.0, mat::WHITE);
        m.hip_roof(px, pz, 6.6, 6.6, 20.0, 27.0, 0.0, mat::ROOF_A);
        m.lathe(px, pz, &[(0.5, 27.0), (0.0, 29.5)], 8, mat::GOLD);
    }
    // Clock tower on the south front.
    let (tx, tz) = (cx, cz + 18.0);
    m.cuboid(tx, tz, 6.0, 6.0, 0.0, 44.0, 0.0, mat::WHITE);
    windows(m, tx, tz, 6.0, 6.0, 0.0, 4, 8.0, 1.6, 4.0, 4.0);
    m.cuboid(tx, tz, 6.8, 6.8, 44.0, 45.5, 0.0, mat::WHITE);
    // Belfry: four corner piers around an open stage.
    for (sx, sz) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
        m.cuboid(
            tx + sx * 5.0,
            tz + sz * 5.0,
            1.2,
            1.2,
            45.5,
            53.0,
            0.0,
            mat::WHITE,
        );
    }
    m.cuboid(tx, tz, 3.0, 3.0, 45.5, 51.0, 0.0, mat::ROOF_A); // bell chamber
    m.cuboid(tx, tz, 6.8, 6.8, 53.0, 54.2, 0.0, mat::WHITE);
    // Gilded clock faces on the four sides, just below the belfry.
    for k in 0..4 {
        let a = std::f64::consts::FRAC_PI_2 * k as f64;
        let (s, c) = a.sin_cos();
        let centre = Vec3::new(tx + 6.08 * c, 40.0, tz - 6.08 * s);
        let t = Vec3::new(s, 0.0, c);
        let up = Vec3::UP;
        let r = 2.4;
        for i in 0..24 {
            let p0 = std::f64::consts::TAU * i as f64 / 24.0;
            let p1 = std::f64::consts::TAU * (i + 1) as f64 / 24.0;
            m.tri(
                centre,
                centre + (t * p0.cos() + up * p0.sin()) * r,
                centre + (t * p1.cos() + up * p1.sin()) * r,
                mat::GOLD,
            );
        }
    }
    // Gilded pyramidal spire and finial.
    m.hip_roof(tx, tz, 6.6, 6.6, 54.2, 66.0, 0.0, mat::GOLD);
    m.lathe(tx, tz, &[(0.6, 65.5), (0.0, 70.0)], 8, mat::GOLD);
}

fn houses(m: &mut MeshBuilder, l: &TownLayout) {
    let mut rng = Rng::new(l.seed, 1);
    let block = 46.0;
    let street = 9.0;
    let extent = 700.0;
    let mut bz = -extent;
    while bz < extent {
        let mut bx = -extent;
        while bx < extent {
            // Lots: a 3 x 2 grid in each block.
            for i in 0..3 {
                for j in 0..2 {
                    let lot_w = block / 3.0;
                    let lot_d = block / 2.0;
                    let cx = bx + lot_w * (i as f64 + 0.5);
                    let cz = bz + lot_d * (j as f64 + 0.5);
                    if !lot_free(l, cx, cz) {
                        continue;
                    }
                    let hx = 0.5 * lot_w * (0.78 + 0.18 * rng.uniform());
                    let hz = 0.5 * lot_d * (0.72 + 0.2 * rng.uniform());
                    let floors = 2 + (rng.uniform() * 3.0) as usize;
                    let eave = 3.2 * floors as f64;
                    let pitch = (38.0 + 14.0 * rng.uniform()).to_radians();
                    let along_x = rng.uniform() < 0.5;
                    let (ax, az, yaw) = if along_x {
                        (hx, hz, 0.0)
                    } else {
                        (hz, hx, std::f64::consts::FRAC_PI_2)
                    };
                    let ridge = eave + az * pitch.tan();
                    let wall = if rng.uniform() < 0.55 {
                        mat::WALL_A
                    } else {
                        mat::WALL_B
                    };
                    let roof = if rng.uniform() < 0.7 {
                        mat::ROOF_A
                    } else {
                        mat::ROOF_B
                    };
                    m.cuboid(cx, cz, ax, az, 0.0, eave, yaw, wall);
                    windows(m, cx, cz, ax, az, yaw, floors, 3.2, 1.1, 1.5, 3.0);
                    m.gable_roof(cx, cz, ax, az, eave, ridge, yaw, 0.5, roof, wall);
                    if rng.uniform() < 0.35 {
                        // Chimney.
                        m.cuboid(
                            cx + 0.4 * hx,
                            cz,
                            0.6,
                            0.6,
                            eave,
                            ridge + 1.2,
                            0.0,
                            mat::STONE,
                        );
                    }
                }
            }
            bx += block + street;
        }
        bz += block + street;
    }
}

/// Glass panes on the four walls of a box (as in [`MeshBuilder::cuboid`]),
/// `floors` rows of windows `w` × `h` m every `pitch` m, sills 1 m above
/// each floor of height `storey`.
#[allow(clippy::too_many_arguments)]
fn windows(
    m: &mut MeshBuilder,
    cx: f64,
    cz: f64,
    hx: f64,
    hz: f64,
    yaw: f64,
    floors: usize,
    storey: f64,
    w: f64,
    h: f64,
    pitch: f64,
) {
    let (s, c) = yaw.sin_cos();
    let p = |x: f64, y: f64, z: f64| Vec3::new(cx + c * x + s * z, y, cz - s * x + c * z);
    let off = 0.06;
    for f in 0..floors {
        let y0 = storey * f as f64 + 1.0;
        let y1 = y0 + h;
        // Walls at z = ±hz run along x; walls at x = ±hx run along z.
        for (len, fixed, along_x) in [(hx, hz, true), (hz, hx, false)] {
            let n = ((2.0 * len - 1.0) / pitch).floor().max(0.0) as usize;
            for i in 0..n {
                let u = -len + (2.0 * len - pitch * (n as f64 - 1.0)) / 2.0 + pitch * i as f64;
                for side in [-1.0, 1.0] {
                    let d = side * (fixed + off);
                    let (a, b) = if along_x {
                        ((u - w / 2.0, d), (u + w / 2.0, d))
                    } else {
                        ((d, u - w / 2.0), (d, u + w / 2.0))
                    };
                    m.quad(
                        p(a.0, y0, a.1),
                        p(b.0, y0, b.1),
                        p(b.0, y1, b.1),
                        p(a.0, y1, a.1),
                        mat::GLASS,
                    );
                }
            }
        }
    }
}

/// Whether a house may stand at (x, z): off the quays, the bridge
/// approaches and the hall's square.
fn lot_free(l: &TownLayout, x: f64, z: f64) -> bool {
    let quay = l.river_width / 2.0 + 16.0;
    if (z - l.river_z(x)).abs() < quay {
        return false;
    }
    if (x - l.bridge_x).abs() < 16.0 && (z - l.river_z(x)).abs() < quay + 40.0 {
        return false;
    }
    let (hx, hz) = l.hall;
    (x - hx).abs() >= 70.0 || (z - hz).abs() >= 50.0
}

fn trees(m: &mut MeshBuilder, l: &TownLayout) {
    let mut rng = Rng::new(l.seed, 2);
    let mut x = -700.0;
    while x < 700.0 {
        if (x - l.bridge_x).abs() > 14.0 {
            for side in [-1.0, 1.0] {
                let z = l.river_z(x) + side * (l.river_width / 2.0 + 8.0);
                let r = 2.6 + 1.0 * rng.uniform();
                m.cuboid(x, z, 0.3, 0.3, 0.0, 3.0, 0.0, mat::BED);
                m.sphere(Vec3::new(x, 3.0 + r, z), r, 6, mat::FOLIAGE);
            }
        }
        x += 14.0;
    }
}

/// The wind sea on the river: wind `u10` (m s⁻¹) blowing over `fetch` m of
/// water at `water_temperature` (K), the river's depth from the layout,
/// density from IAPWS-95, surface tension from IAPWS R1-76, standard gravity.
pub fn river_sea(layout: &TownLayout, water_temperature: f64, u10: f64, fetch: f64) -> WindSea {
    use worldsim_units::si::{
        acceleration::meter_per_second_squared, mass_density::kilogram_per_cubic_meter,
    };
    let water = Water::new(
        ThermodynamicTemperature::new::<kelvin>(water_temperature),
        Pressure::new::<pascal>(101_325.0),
    );
    WindSea {
        u10,
        fetch,
        gravity: worldsim_constants::typed::standard_gravity().get::<meter_per_second_squared>(),
        density: water.density.get::<kilogram_per_cubic_meter>(),
        surface_tension: water_surface_tension(water_temperature),
        depth: layout.water_level - layout.bed_level,
    }
}
