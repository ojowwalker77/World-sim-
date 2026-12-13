//! Static geometry of the live view, as flat-shaded triangle lists:
//! terrain (from [`World::ground`], the flow solver's bed), houses, the
//! town hall and bridge of the reference diorama, trees, and the dam.
//!
//! Vertex layout: x, y, z, normal x, y, z, material slot (7 × f32).

use worldsim_render::diorama;
use worldsim_render::geometry::MeshBuilder;
use worldsim_render::math::{Rng, Vec3};

use crate::light::mat;
use crate::world::{World, DAM_EAST, DAM_WEST, TOWN_WEST, X_EAST, X_WEST, Z_NORTH, Z_SOUTH};

/// Floats per vertex.
pub const STRIDE: usize = 7;

/// Appends the builder's triangles to a vertex list.
pub fn push_builder(out: &mut Vec<f32>, m: &MeshBuilder) {
    for t in &m.triangles {
        for v in t.vertices() {
            out.extend_from_slice(&[
                v.x as f32,
                v.y as f32,
                v.z as f32,
                t.normal.x as f32,
                t.normal.y as f32,
                t.normal.z as f32,
                t.material as f32,
            ]);
        }
    }
}

/// Window panes stand 6 cm in front of their wall; the live view draws a
/// pane as glass over that wall, so its slot carries the wall's:
/// `GLASS + GLASS_WALL * wall`.
pub const GLASS_WALL: u32 = 16;

fn mark_glass(m: &mut MeshBuilder, from: usize, wall: u32) {
    for t in &mut m.triangles[from..] {
        if t.material == mat::GLASS {
            t.material = mat::GLASS + GLASS_WALL * wall;
        }
    }
}

/// x positions of terrain strips: every 8 m across the box.
fn strip_xs() -> Vec<f64> {
    let n = ((X_EAST - X_WEST) / 8.0).round() as usize;
    (0..=n)
        .map(|i| X_WEST + (X_EAST - X_WEST) * i as f64 / n as f64)
        .collect()
}

/// Height of the box's base below the streets, m (the model's thickness
/// under the river bed).
pub const BASE: f64 = -20.0;

/// The ground inside the box: valley floor, hills, quay walls and river
/// bed, cut off at the box's edges.
pub fn terrain(world: &World) -> MeshBuilder {
    let mut m = MeshBuilder::default();
    let l = &world.layout;
    let half = world.half_river();
    let xs = strip_xs();
    let v = Vec3::new;
    // Samples per bank: one every ≤ 8 m out to the box's edge.
    let widest = (Z_SOUTH - Z_NORTH) / 2.0 + 30.0;
    let k = (widest / 8.0).ceil() as usize;
    for w in xs.windows(2) {
        let (x0, x1) = (w[0], w[1]);
        let (c0, c1) = (world.river_z(x0), world.river_z(x1));
        for side in [-1.0, 1.0] {
            let edge = if side < 0.0 { Z_NORTH } else { Z_SOUTH };
            let dmax = |c: f64| (edge - c).abs() - half;
            let p = |x: f64, c: f64, i: usize| {
                let z = c + side * (half + dmax(c) * i as f64 / k as f64);
                v(x, world.ground(x, z), z)
            };
            for i in 0..k {
                let (a, b) = (p(x0, c0, i), p(x0, c0, i + 1));
                let (c, e) = (p(x1, c1, i + 1), p(x1, c1, i));
                let mid = (a + c) * 0.5;
                let slot = if world.is_paved(mid.x, mid.z) {
                    mat::GROUND
                } else {
                    mat::GRASS
                };
                if side < 0.0 {
                    m.quad(a, e, c, b, slot);
                } else {
                    m.quad(a, b, c, e, slot);
                }
            }
            // Quay wall.
            let zq0 = c0 + side * half;
            let zq1 = c1 + side * half;
            let bed = l.bed_level;
            if side < 0.0 {
                m.quad(
                    v(x0, 0.0, zq0),
                    v(x0, bed, zq0),
                    v(x1, bed, zq1),
                    v(x1, 0.0, zq1),
                    mat::STONE,
                );
            } else {
                m.quad(
                    v(x1, 0.0, zq1),
                    v(x1, bed, zq1),
                    v(x0, bed, zq0),
                    v(x0, 0.0, zq0),
                    mat::STONE,
                );
            }
            // The box's side under this strip.
            let (g0, g1) = (world.ground(x0, edge), world.ground(x1, edge));
            if side < 0.0 {
                m.quad(
                    v(x1, g1, edge),
                    v(x1, BASE, edge),
                    v(x0, BASE, edge),
                    v(x0, g0, edge),
                    mat::BED,
                );
            } else {
                m.quad(
                    v(x0, g0, edge),
                    v(x0, BASE, edge),
                    v(x1, BASE, edge),
                    v(x1, g1, edge),
                    mat::BED,
                );
            }
        }
        let bed = l.bed_level;
        m.quad(
            v(x0, bed, c0 - half),
            v(x0, bed, c0 + half),
            v(x1, bed, c1 + half),
            v(x1, bed, c1 - half),
            mat::BED,
        );
    }
    // West and east ends of the box: the valley's cross-section.
    for (x, facing) in [(X_WEST, -1.0), (X_EAST, 1.0)] {
        let c = world.river_z(x);
        let mut zs: Vec<f64> = Vec::new();
        let n = ((Z_SOUTH - Z_NORTH) / 4.0).round() as usize;
        for i in 0..=n {
            zs.push(Z_NORTH + (Z_SOUTH - Z_NORTH) * i as f64 / n as f64);
        }
        // Exact quay edges, sampled on both sides of the wall.
        for e in [c - half, c + half] {
            zs.push(e - 1e-6);
            zs.push(e + 1e-6);
        }
        zs.sort_by(f64::total_cmp);
        for w in zs.windows(2) {
            let (za, zb) = (w[0], w[1]);
            let (ga, gb) = (world.ground(x, za), world.ground(x, zb));
            if facing > 0.0 {
                m.quad(
                    v(x, ga, za),
                    v(x, BASE, za),
                    v(x, BASE, zb),
                    v(x, gb, zb),
                    mat::BED,
                );
            } else {
                m.quad(
                    v(x, gb, zb),
                    v(x, BASE, zb),
                    v(x, BASE, za),
                    v(x, ga, za),
                    mat::BED,
                );
            }
        }
    }
    // The table the box stands on.
    let t = 6000.0;
    let y = BASE;
    m.quad(
        v(-t, y, -t),
        v(-t, y, t),
        v(t, y, t),
        v(t, y, -t),
        mat::STONE,
    );
    m
}

/// Houses of the world.
pub fn houses(world: &World) -> MeshBuilder {
    let mut m = MeshBuilder::default();
    for h in &world.houses {
        let eave = h.eave();
        let (ax, az, yaw) = if h.ridge_along_x {
            (h.hx, h.hz, 0.0)
        } else {
            (h.hz, h.hx, std::f64::consts::FRAC_PI_2)
        };
        let ridge = eave + az * h.pitch.tan();
        let wall = if h.wall == 0 {
            mat::WALL_A
        } else {
            mat::WALL_B
        };
        let roof = if h.roof == 0 {
            mat::ROOF_A
        } else {
            mat::ROOF_B
        };
        m.cuboid(h.x, h.z, ax, az, 0.0, eave, yaw, wall);
        let first = m.triangles.len();
        diorama::windows(&mut m, h.x, h.z, ax, az, yaw, h.floors, 3.2, 1.1, 1.5, 3.0);
        mark_glass(&mut m, first, wall);
        m.gable_roof(h.x, h.z, ax, az, eave, ridge, yaw, 0.5, roof, wall);
        if h.chimney {
            m.cuboid(
                h.x + 0.4 * h.hx,
                h.z,
                0.6,
                0.6,
                eave,
                ridge + 1.2,
                0.0,
                mat::STONE,
            );
        }
    }
    m
}

/// Town hall, bridge and the trees along the quays.
pub fn landmarks(world: &World) -> MeshBuilder {
    let mut m = MeshBuilder::default();
    let l = &world.layout;
    diorama::hall(&mut m, l);
    mark_glass(&mut m, 0, mat::WHITE);
    diorama::bridge(&mut m, l);
    let mut rng = Rng::new(l.seed, 2);
    let mut x = TOWN_WEST;
    while x < X_EAST - 6.0 {
        if (x - l.bridge_x).abs() > 14.0 {
            for side in [-1.0, 1.0] {
                let z = world.river_z(x) + side * (world.half_river() + 8.0);
                let r = 2.6 + 1.0 * rng.uniform();
                m.cuboid(x, z, 0.3, 0.3, 0.0, 3.0, 0.0, mat::BED);
                m.sphere(Vec3::new(x, 3.0 + r, z), r, 6, mat::FOLIAGE);
            }
        }
        x += 14.0;
    }
    m
}

/// The dam: concrete across the valley from its foot to its top
/// ([`World::dam_top`]), in 2 m columns.
pub fn dam(world: &World) -> MeshBuilder {
    let mut m = MeshBuilder::default();
    let hx = 0.5 * (DAM_EAST - DAM_WEST);
    let cx = 0.5 * (DAM_EAST + DAM_WEST);
    let mut z = Z_NORTH;
    while z < Z_SOUTH {
        let zc = z + 1.0;
        let top = world.dam_top(cx, zc);
        let foot = world.ground(cx, zc).min(world.ground(DAM_WEST, zc));
        if foot < top {
            m.cuboid(
                cx,
                zc,
                hx,
                1.0,
                world.layout.bed_level - 0.5,
                top,
                0.0,
                mat::STONE,
            );
        }
        z += 2.0;
    }
    m
}

/// Vertex list of a builder.
pub fn vertices(m: &MeshBuilder) -> Vec<f32> {
    let mut out = Vec::with_capacity(m.triangles.len() * 3 * STRIDE);
    push_builder(&mut out, m);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn terrain_vertices_lie_on_the_ground() {
        let w = World::default();
        let t = terrain(&w);
        let mut checked = 0;
        for tri in &t.triangles {
            if tri.material == mat::STONE {
                continue;
            }
            for p in tri.vertices() {
                // Away from the quay edge and off the box's sides and the table,
                // the mesh is the solver's bed.
                if w.bank_distance(p.x, p.z).abs() > 1e-6 && p.y > BASE && tri.normal.y > 0.0 {
                    let g = w.ground(p.x, p.z);
                    assert!((p.y - g).abs() < 1e-6, "({}, {}): {} vs {g}", p.x, p.z, p.y);
                    checked += 1;
                }
            }
        }
        assert!(checked > 10_000);
    }
}
