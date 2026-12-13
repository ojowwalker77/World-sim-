//! WebAssembly entry points for the page (`web/`), which runs them in a
//! worker. Plain C ABI, numbers in and out; bulk data is left in buffers
//! owned here and read by the page through the module's memory at the
//! returned addresses (valid until the next call that refills them).
//!
//! `#[no_mangle]` is what exports a function from a WebAssembly module;
//! the lint counts it as unsafe because two crates could export the same
//! name. No other unsafe code is used.
#![allow(unsafe_code)]

use std::cell::RefCell;

use worldsim_render::aerosol::AerosolLayer;
use worldsim_render::diorama::{river_sea, TownLayout};
use worldsim_render::waves::WaveField;

use crate::light::{haze, Lighting, Moment, IRR_H, IRR_W, SKY_H, SKY_W, WATER_TABLE};
use crate::mesh;
use crate::sim::Flood;
use crate::world::World;

/// Water temperature of the scene, K (15 °C, as in the reference renders).
const WATER_T: f64 = 288.15;
/// Wave patch size, m, and samples per side.
const WAVE_PATCH: f64 = 16.0;
const WAVE_N: usize = 256;
/// Fetch over which the wind raises the river's waves, m.
const FETCH: f64 = 800.0;

struct State {
    flood: Flood,
    settled: Flood,
    buffer: Vec<f32>,
}

thread_local! {
    static STATE: RefCell<Option<State>> = const { RefCell::new(None) };
    /// Buffer of the light and wave calls, which need no flood.
    static OUT: RefCell<Vec<f32>> = const { RefCell::new(Vec::new()) };
    /// Aerosol layer by optical depth (Mie optics take a while).
    static HAZE: RefCell<Option<(f64, AerosolLayer)>> = const { RefCell::new(None) };
}

fn out(data: impl IntoIterator<Item = f32>) -> usize {
    OUT.with(|b| fill(&mut b.borrow_mut(), data))
}

/// Floats in the light / wave buffer.
#[no_mangle]
pub extern "C" fn out_len() -> u32 {
    OUT.with(|b| b.borrow().len() as u32)
}

fn with<R>(f: impl FnOnce(&mut State) -> R) -> R {
    STATE.with(|s| f(s.borrow_mut().as_mut().expect("init first")))
}

fn fill(buf: &mut Vec<f32>, data: impl IntoIterator<Item = f32>) -> usize {
    buf.clear();
    buf.extend(data);
    buf.as_ptr() as usize
}

/// Builds the world and its flood on `cell` m cells; returns the number of
/// cells.
#[no_mangle]
pub extern "C" fn init(cell: f64) -> u32 {
    let flood = Flood::new(World::default(), cell);
    let [nx, ny] = flood.cells();
    STATE.with(|s| {
        *s.borrow_mut() = Some(State {
            settled: flood.clone(),
            flood,
            buffer: Vec::new(),
        })
    });
    (nx * ny) as u32
}

/// Cells along x.
#[no_mangle]
pub extern "C" fn grid_nx() -> u32 {
    with(|s| s.flood.cells()[0] as u32)
}

/// Cells along z.
#[no_mangle]
pub extern "C" fn grid_nz() -> u32 {
    with(|s| s.flood.cells()[1] as u32)
}

/// Cell size, m.
#[no_mangle]
pub extern "C" fn grid_cell() -> f64 {
    with(|s| s.flood.cell)
}

/// Static mesh `which` (0 terrain, 1 houses, 2 landmarks, 3 dam) into the
/// buffer; returns its address. Length: [`buffer_len`].
#[no_mangle]
pub extern "C" fn build_mesh(which: u32) -> usize {
    with(|s| {
        let w = &s.flood.world;
        let m = match which {
            0 => mesh::terrain(w),
            1 => mesh::houses(w),
            2 => mesh::landmarks(w),
            _ => mesh::dam(w),
        };
        s.buffer = mesh::vertices(&m);
        s.buffer.as_ptr() as usize
    })
}

/// Floats in the buffer.
#[no_mangle]
pub extern "C" fn buffer_len() -> u32 {
    with(|s| s.buffer.len() as u32)
}

thread_local! {
    /// Floats the page writes into (a saved state to restore).
    static STAGE: RefCell<Vec<f32>> = const { RefCell::new(Vec::new()) };
}

/// Room for `n` floats the page will write; returns their address.
#[no_mangle]
pub extern "C" fn alloc_f32(n: u32) -> usize {
    STAGE.with(|b| {
        let mut b = b.borrow_mut();
        *b = vec![0.0; n as usize];
        b.as_ptr() as usize
    })
}

/// Restores the state written by the page (depth, u, v: three blocks of
/// one float per cell) as the settled river, dam standing, clock at 0.
#[no_mangle]
pub extern "C" fn restore_settled() {
    STAGE.with(|b| {
        let b = b.borrow();
        with(|s| {
            let n = s.flood.cells()[0] * s.flood.cells()[1];
            s.flood.restore(&b[..n], &b[n..2 * n], &b[2 * n..3 * n]);
            s.settled = s.flood.clone();
        })
    })
}

/// The settled river this build of the world starts from, written by
/// `examples/settle.rs`: nx, ny (u32), cell (f32), then depth, u, v (f32).
const SETTLED: &[u8] = include_bytes!("../web/settled.bin");

/// Restores the built-in settled river if it matches the grid; returns
/// whether it did.
#[no_mangle]
pub extern "C" fn restore_builtin() -> u32 {
    let word = |i: usize| <[u8; 4]>::try_from(&SETTLED[4 * i..4 * i + 4]).expect("4 bytes");
    with(|s| {
        let [nx, ny] = s.flood.cells();
        if u32::from_le_bytes(word(0)) as usize != nx || u32::from_le_bytes(word(1)) as usize != ny
        {
            return 0;
        }
        let n = nx * ny;
        if SETTLED.len() != 12 + 12 * n {
            return 0;
        }
        let vals: Vec<f32> = (0..3 * n)
            .map(|i| f32::from_le_bytes(word(3 + i)))
            .collect();
        s.flood.restore(&vals[..n], &vals[n..2 * n], &vals[2 * n..]);
        s.settled = s.flood.clone();
        1
    })
}

/// Lets the river settle for `seconds` and keeps that state for resets.
#[no_mangle]
pub extern "C" fn settle(seconds: f64) -> i32 {
    with(|s| match s.flood.settle(seconds) {
        Ok(()) => {
            s.settled = s.flood.clone();
            0
        }
        Err(_) => -1,
    })
}

/// Advances the flow by `seconds`; returns solver steps, or −1 if the
/// solver failed.
#[no_mangle]
pub extern "C" fn advance(seconds: f64) -> i32 {
    with(|s| s.flood.advance(seconds).map_or(-1, |n| n as i32))
}

/// Breaks the dam.
#[no_mangle]
pub extern "C" fn break_dam() {
    with(|s| s.flood.break_dam());
}

/// Back to the settled river with the dam standing.
#[no_mangle]
pub extern "C" fn reset() {
    with(|s| s.flood = s.settled.clone());
}

/// Simulation time, s.
#[no_mangle]
pub extern "C" fn sim_time() -> f64 {
    with(|s| s.flood.time())
}

/// Seconds since the break (−1 while the dam stands).
#[no_mangle]
pub extern "C" fn since_break() -> f64 {
    with(|s| s.flood.since_break().unwrap_or(-1.0))
}

/// Water volume in the valley, m³.
#[no_mangle]
pub extern "C" fn volume() -> f64 {
    with(|s| s.flood.volume())
}

/// Net volume in through the edges since the start, m³.
#[no_mangle]
pub extern "C" fn inflow_volume() -> f64 {
    with(|s| s.flood.inflow_volume())
}

/// Fields for drawing, four floats per cell (row-major, x fastest):
/// surface elevation, depth, velocity x, velocity z. Dry cells next to
/// water take the mean surface of their wet neighbours (so the drawn
/// surface reaches walls and banks, which then hide it) with depth 0; dry
/// cells away from water get surface −1e4.
#[no_mangle]
pub extern "C" fn fields() -> usize {
    with(|s| {
        let f = s.flood.snapshot();
        let (nx, ny) = (f.nx, f.ny);
        let data = (0..nx * ny).flat_map(|k| {
            let (i, j) = (k % nx, k / nx);
            let (eta, h, u, v) = if f.is_wet(k) {
                (f.surface(k), f.depth[k], f.u[k], f.v[k])
            } else {
                let (mut sum, mut n) = (0.0, 0);
                for dj in -1i64..=1 {
                    for di in -1i64..=1 {
                        let (ii, jj) = (i as i64 + di, j as i64 + dj);
                        if ii < 0 || jj < 0 || ii >= nx as i64 || jj >= ny as i64 {
                            continue;
                        }
                        let kk = jj as usize * nx + ii as usize;
                        if f.is_wet(kk) {
                            sum += f.surface(kk);
                            n += 1;
                        }
                    }
                }
                if n > 0 {
                    (sum / n as f64, 0.0, 0.0, 0.0)
                } else {
                    (-1e4, 0.0, 0.0, 0.0)
                }
            };
            [eta as f32, h as f32, u as f32, v as f32]
        });
        let mut buf = std::mem::take(&mut s.buffer);
        let p = fill(&mut buf, data);
        s.buffer = buf;
        p
    })
}

/// Floats in the light buffer before the sky map.
pub const LIGHT_HEADER: usize = 13 + 2 * 3 * crate::light::mat::COUNT + 3 * WATER_TABLE;

/// Light at `local_hours` on day `day` of September 2026 with aerosol
/// optical depth `tau440`. Layout: sun direction (3), sun elevation (deg),
/// EV₁₀₀, illuminance (lx), sun irradiance RGB (3), water n, gold F₀ RGB
/// (3), per slot sun-lit RGB, per slot sky-lit RGB, water transmittance
/// table RGB, sky map RGB (SKY_W × SKY_H), irradiance map (IRR_W × IRR_H).
#[no_mangle]
pub extern "C" fn light(local_hours: f64, day: u32, tau440: f64) -> usize {
    let moment = Moment {
        date: (2026, 9, day.clamp(1, 30)),
        local_hours,
        aerosol_tau440: tau440,
        ..Moment::default()
    };
    let l = HAZE.with(|h| {
        let mut h = h.borrow_mut();
        if tau440 <= 0.0 {
            return Lighting::with_aerosol(&moment, None, WATER_T);
        }
        if !matches!(h.as_ref(), Some((t, _)) if *t == tau440) {
            *h = Some((tau440, haze(tau440)));
        }
        Lighting::with_aerosol(&moment, h.as_ref().map(|(_, a)| a), WATER_T)
    });
    let mut v: Vec<f64> = Vec::with_capacity(LIGHT_HEADER + 3 * SKY_W * SKY_H + IRR_W * IRR_H);
    v.extend([l.sun_dir.x, l.sun_dir.y, l.sun_dir.z]);
    v.extend([l.sun_elevation_deg, l.ev100, l.illuminance]);
    v.extend(l.sun_irradiance);
    v.push(l.water_n);
    v.extend(l.gold_f0);
    v.extend(l.sun_lit.iter().flatten());
    v.extend(l.sky_lit.iter().flatten());
    v.extend(l.water_transmittance.iter().flatten());
    debug_assert_eq!(v.len(), LIGHT_HEADER);
    v.extend(l.sky_map.iter().flatten());
    v.extend(&l.irradiance_map);
    out(v.into_iter().map(|x| x as f32))
}

/// Wind sea on the river at time `t` (s): wind `u10` m s⁻¹ blowing toward
/// `toward_deg` (from north, clockwise), on water moving with `current`
/// (x, z) m s⁻¹. Buffer: unresolved slope variance along and across the
/// wind (2), the wind's unit vector (2), then the slopes (∂h/∂x, ∂h/∂z) on
/// a 256 × 256 grid over a 16 m patch. Returns 0 (no buffer) in calm air.
#[no_mangle]
pub extern "C" fn waves(
    u10: f64,
    toward_deg: f64,
    t: f64,
    current_x: f64,
    current_z: f64,
) -> usize {
    if u10 <= 0.0 {
        return 0;
    }
    let a = toward_deg.to_radians();
    // Scene: +x east, +z south; "toward" from north clockwise.
    let rel = (u10 * a.sin() - current_x, -u10 * a.cos() - current_z);
    let u_rel = rel.0.hypot(rel.1);
    if u_rel < 0.5 {
        return 0;
    }
    let dir = (rel.0 / u_rel, rel.1 / u_rel);
    {
        let sea = river_sea(&TownLayout::default(), WATER_T, u_rel, FETCH);
        let field =
            WaveField::on_current(&sea, WAVE_PATCH, WAVE_N, dir, (current_x, current_z), t, 11);
        let mut v = vec![
            field.unresolved_mss.0 as f32,
            field.unresolved_mss.1 as f32,
            dir.0 as f32,
            dir.1 as f32,
        ];
        let n = WAVE_N;
        for j in 0..n {
            for i in 0..n {
                let x = (i as f64 + 0.5) / n as f64 * WAVE_PATCH;
                let z = (j as f64 + 0.5) / n as f64 * WAVE_PATCH;
                let (sx, sz) = field.slope(x, z);
                v.push(sx as f32);
                v.push(sz as f32);
            }
        }
        out(v)
    }
}
