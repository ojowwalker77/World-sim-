#!/usr/bin/env bash
# Builds the engine for the page: crates/demo/web/worldsim_demo.wasm.
# Needs the WebAssembly target once: rustup target add wasm32-unknown-unknown
set -euo pipefail
cd "$(dirname "$0")/../.."
cargo build --release --target wasm32-unknown-unknown -p worldsim-demo \
  --config 'profile.release.debug=0' --config 'profile.release.strip=true'
cp target/wasm32-unknown-unknown/release/worldsim_demo.wasm crates/demo/web/
echo "built crates/demo/web/worldsim_demo.wasm ($(wc -c < crates/demo/web/worldsim_demo.wasm) bytes)"
