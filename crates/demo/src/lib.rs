//! The "What If" box: an interactive miniature of the riverside town in
//! which a person breaks a dam upstream, changes the wind and the time of
//! day, and watches the engine's physics play out.
//!
//! The crate is the engine side of a web page (`web/`): compiled to
//! WebAssembly it runs the flood ([`sim`]), lights the scene from the
//! engine's Sun and sky ([`light`]), synthesises the wind sea and hands
//! the page meshes and fields to draw ([`mesh`], [`wasm`]). Nothing the
//! page shows moves or changes colour unless the engine says so.
//!
//! Model card: `docs/models/what-if-box.md`.

pub mod light;
pub mod mesh;
pub mod sim;
pub mod wasm;
pub mod world;
