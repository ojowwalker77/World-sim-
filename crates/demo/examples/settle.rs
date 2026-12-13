//! Settles the river and reservoir with the dam standing and writes the
//! state the page starts from (`web/settled.bin`):
//! `cargo run --release -p worldsim-demo --example settle [seconds]`.
//!
//! File: nx, ny (u32), cell size (f32), then depth, u, v (f32, row-major,
//! x fastest), little-endian.
use worldsim_demo::sim::Flood;
use worldsim_demo::world::World;

fn main() {
    let total: f64 = std::env::args()
        .nth(1)
        .map_or(3600.0, |s| s.parse().unwrap());
    let cell = 4.0;
    let mut f = Flood::new(World::default(), cell);
    let t0 = std::time::Instant::now();
    let chunk = 300.0;
    let mut v_prev = f.volume();
    while f.time() < total {
        f.advance(chunk).unwrap();
        let v = f.volume();
        let s = f.snapshot();
        let lvl = |x: f64| {
            s.sample(x, f.world.river_z(x))
                .map_or(f64::NAN, |w| w.surface)
        };
        println!(
            "t {:6.0} s: storage change {:8.3} m3/s, reservoir {:.3} m, river at bridge {:.3} m, residual {:.2e} ({:.0} s)",
            f.time(),
            (v - v_prev) / chunk,
            lvl(-900.0),
            lvl(f.world.layout.bridge_x - 30.0),
            f.residual(),
            t0.elapsed().as_secs_f64()
        );
        v_prev = v;
    }
    let s = f.snapshot();
    let mut out = Vec::new();
    out.extend((s.nx as u32).to_le_bytes());
    out.extend((s.ny as u32).to_le_bytes());
    out.extend((cell as f32).to_le_bytes());
    for a in [&s.depth, &s.u, &s.v] {
        for x in a.iter() {
            out.extend((*x as f32).to_le_bytes());
        }
    }
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/web/settled.bin");
    std::fs::write(path, out).unwrap();
    println!("wrote {path}");
}
