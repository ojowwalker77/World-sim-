//! Times the flood solver on the demo valley.
use worldsim_demo::sim::Flood;
use worldsim_demo::world::World;

fn main() {
    let cell: f64 = std::env::args().nth(1).map_or(4.0, |s| s.parse().unwrap());
    let mut f = Flood::new(World::default(), cell);
    println!("cells {:?}", f.cells());
    let t = std::time::Instant::now();
    let v0 = f.volume();
    let mut n = 0;
    for _ in 0..6 {
        n += f.advance(50.0).unwrap();
        let s = f.snapshot();
        let k = s.index(((-60.0 + 1500.0) / cell) as usize, (s.ny / 2) as usize);
        diag(&f);
        println!(
            "t {:.0} s, steps {n}, wall {:.1} s, depth at bridge {:.2}",
            f.time(),
            t.elapsed().as_secs_f64(),
            s.depth[k]
        );
    }
    println!(
        "volume change {:.0} m3 (inflow {:.0})",
        f.volume() - v0,
        f.inflow_volume()
    );
    f.break_dam();
    let t = std::time::Instant::now();
    let mut n = 0;
    for _ in 0..6 {
        n += f.advance(20.0).unwrap();
        let s = f.snapshot();
        let wet_town = (0..s.nx * s.ny)
            .filter(|&k| s.is_wet(k) && s.bed[k] >= 0.0 && s.x0 + (k % s.nx) as f64 * s.dx > -380.0)
            .count();
        diag(&f);
        println!(
            "after break t {:.0}, steps {n}, wall {:.1} s, wet town cells {wet_town}",
            f.since_break().unwrap(),
            t.elapsed().as_secs_f64()
        );
    }
}

#[allow(dead_code)]
fn diag(f: &Flood) {
    let s = f.snapshot();
    let mut best = (0.0, 0, 0.0, 0.0);
    for k in 0..s.nx * s.ny {
        if s.is_wet(k) {
            let sp = s.u[k].hypot(s.v[k]) + (s.gravity * s.depth[k]).sqrt();
            if sp > best.0 {
                best = (sp, k, s.depth[k], s.bed[k]);
            }
        }
    }
    let (i, j) = (best.1 % s.nx, best.1 / s.nx);
    println!(
        "max |u|+c {:.1} at x {:.0} z {:.0} depth {:.2} bed {:.1}",
        best.0,
        s.x0 + i as f64 * s.dx,
        s.y0 + j as f64 * s.dy,
        best.2,
        best.3
    );
}
