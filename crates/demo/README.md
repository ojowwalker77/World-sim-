# worldsim-demo: the What If box

A playable miniature valley: a river, a dam upstream and a small town. Break the
dam, change the time of day, the wind and the haze, and watch the engine's real
models respond. The whole engine runs in the browser as WebAssembly, with a raw
WebGL2 view on top. The model card is `docs/models/what-if-box.md`.

## Run it locally

```sh
rustup target add wasm32-unknown-unknown   # once
./crates/demo/build-web.sh                 # builds web/worldsim_demo.wasm
cd crates/demo/web && python3 -m http.server 8000
```

Then open <http://localhost:8000>. Any static file server works; the page needs
WebGL2 with float render targets (every current desktop browser has both).

## Files

- `src/world.rs`: the valley, dam and town layout, bed elevation and roughness.
- `src/sim.rs`: the flood (shallow-water solver from `worldsim-fluids`) and the
  dam outlet.
- `src/light.rs`: sun, sky and water optics reduced to what the GPU needs.
- `src/mesh.rs`: triangle meshes of the terrain, houses and dam.
- `src/wasm.rs`: the C ABI the page calls.
- `examples/settle.rs`: regenerates `web/settled.bin`, the steady river the page
  starts from (embedded in the wasm at build time).
- `web/`: the page (`index.html`, `app.js`, `worker.js`).
