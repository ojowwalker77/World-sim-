// Engine worker: loads the world-sim WebAssembly module and runs one job.
//   role "sim":   the flood (shallow-water solver), streaming fields
//   role "sky":   light of a moment (spectral sky, exposure, optics)
//   role "waves": wind-sea slope fields at the simulation's clock
// Every number the page draws comes from here.
'use strict';

let ex = null;
let role = null;

const f32 = (ptr, len) => new Float32Array(ex.memory.buffer, ptr, len).slice();

async function load() {
  const res = await fetch('worldsim_demo.wasm');
  if (!res.ok) throw new Error('could not load the engine (' + res.status + ')');
  const total = +res.headers.get('content-length') || 0;
  // Stream with progress so the page can show real bytes received.
  const reader = res.body.getReader();
  const parts = [];
  let got = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    parts.push(value);
    got += value.length;
    if (role === 'sim') postMessage({ type: 'progress', what: 'engine', got, total });
  }
  const bytes = new Uint8Array(got);
  let o = 0;
  for (const p of parts) { bytes.set(p, o); o += p.length; }
  const { instance } = await WebAssembly.instantiate(bytes, {});
  ex = instance.exports;
}

// ---------------------------------------------------------------- sim ---
const sim = {
  running: true,
  speed: 10,         // simulated seconds per real second; 0 = as fast as possible
  anchorReal: 0,
  anchorSim: 0,
  msPerSimSecond: 300,
  ready: true,       // page has drawn the last frame
  nx: 0, nz: 0, cell: 0,
  failed: false,
};

function simStats() {
  return {
    time: ex.sim_time(),
    sinceBreak: ex.since_break(),
    volume: ex.volume(),
    inflow: ex.inflow_volume(),
  };
}

function postFields() {
  const ptr = ex.fields();
  const data = f32(ptr, sim.nx * sim.nz * 4);
  postMessage({ type: 'fields', data, stats: simStats(), achieved: sim.achieved }, [data.buffer]);
  sim.ready = false;
}

function reanchor() {
  sim.anchorReal = performance.now();
  sim.anchorSim = ex.sim_time();
}

function tick() {
  if (sim.failed) return;
  const t0 = performance.now();
  const before = ex.sim_time();
  if (sim.running) {
    const budget = 30; // ms of solver work per tick
    let target;
    if (sim.speed > 0) {
      target = sim.anchorSim + sim.speed * (t0 - sim.anchorReal) / 1000;
      // Falling behind by more than a second: say so, start again from now.
      if (target - ex.sim_time() > sim.speed * 1.0) {
        reanchor();
        target = ex.sim_time() + sim.speed * budget / 1000;
      }
    } else {
      target = Infinity;
    }
    while (performance.now() - t0 < budget) {
      const left = target - ex.sim_time();
      if (left <= 1e-6) break;
      // Chunks of about 8 ms of work.
      const chunk = Math.min(left, Math.max(0.01, 8 / sim.msPerSimSecond));
      const s = performance.now();
      const steps = ex.advance(chunk);
      if (steps < 0) {
        sim.failed = true;
        postMessage({ type: 'error', message: 'The flow solver stopped (negative depth).' });
        return;
      }
      const ms = performance.now() - s;
      sim.msPerSimSecond = 0.8 * sim.msPerSimSecond + 0.2 * (ms / chunk);
    }
  }
  const advanced = ex.sim_time() - before;
  const wall = (performance.now() - t0) / 1000;
  const rate = sim.running && wall > 0 ? advanced / Math.max(wall, 1 / 60) : 0;
  sim.achieved = sim.achieved === undefined ? rate : 0.9 * sim.achieved + 0.1 * rate;
  if (sim.ready) postFields();
  setTimeout(tick, sim.running ? 0 : 50);
}

async function startSim() {
  const cells = ex.init(4.0);
  sim.nx = ex.grid_nx();
  sim.nz = ex.grid_nz();
  sim.cell = ex.grid_cell();
  const meshes = [];
  for (let w = 0; w < 4; w++) {
    const ptr = ex.build_mesh(w);
    meshes.push(f32(ptr, ex.buffer_len()));
  }
  postMessage({ type: 'world', nx: sim.nx, nz: sim.nz, cell: sim.cell, cells, meshes },
    meshes.map(m => m.buffer));
  // Start from the river settled offline by the same engine
  // (examples/settle.rs, built into the module); without it, settle here.
  const restored = ex.restore_builtin() === 1;
  if (!restored) {
    const total = 600;
    for (let t = 0; t < total; t += 20) {
      ex.advance(20);
      postMessage({ type: 'progress', what: 'settle', got: t + 20, total });
    }
    ex.settle(0);
  }
  reanchor();
  postMessage({ type: 'ready', restored });
  tick();
}

// ---------------------------------------------------------------- sky ---
function sky(m) {
  const t = performance.now();
  const ptr = ex.light(m.hours, m.day, m.tau);
  const data = f32(ptr, ex.out_len());
  postMessage({ type: 'light', key: m.key, data, ms: performance.now() - t }, [data.buffer]);
}

// -------------------------------------------------------------- waves ---
function waves(m) {
  const ptr = ex.waves(m.u10, m.toward, m.t, m.cx, m.cz);
  if (!ptr) { postMessage({ type: 'waves', data: null, t: m.t }); return; }
  const data = f32(ptr, ex.out_len());
  postMessage({ type: 'waves', data, t: m.t }, [data.buffer]);
}

onmessage = async ({ data: m }) => {
  try {
    if (m.type === 'start') {
      role = m.role;
      await load();
      if (role === 'sim') await startSim();
      else postMessage({ type: 'loaded' });
      return;
    }
    if (role === 'sim') {
      if (m.type === 'drawn') sim.ready = true;
      else if (m.type === 'break') ex.break_dam();
      else if (m.type === 'reset') { ex.reset(); sim.failed = false; }
      else if (m.type === 'speed') sim.speed = m.speed;
      else if (m.type === 'run') sim.running = m.running;
      if (m.type !== 'drawn') {
        reanchor();
        if (sim.ready) postFields();
      }
    } else if (role === 'sky' && m.type === 'light') sky(m);
    else if (role === 'waves' && m.type === 'waves') waves(m);
  } catch (e) {
    postMessage({ type: 'error', message: String(e && e.message || e) });
  }
};
