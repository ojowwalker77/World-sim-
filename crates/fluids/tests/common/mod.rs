#![allow(dead_code)]
use worldsim_fluids::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{length::meter, specific_heat_capacity::joule_per_kilogram_kelvin};

pub fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

/// Ideal gas with γ given and R_s = 1 J kg⁻¹ K⁻¹, so T = p/ρ in kelvin.
/// Benchmarks below are stated in this normalisation.
pub fn gas(gamma: f64) -> IdealGas {
    IdealGas::with_specific_gas_constant(
        gamma,
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(1.0),
    )
}

pub fn line(n: usize, a: f64, b: f64) -> Grid {
    Grid::new([n, 1, 1], [m(a), m(0.0), m(0.0)], [m(b), m(1.0), m(1.0)])
}

pub fn square(n: [usize; 2], a: [f64; 2], b: [f64; 2]) -> Grid {
    Grid::new(
        [n[0], n[1], 1],
        [m(a[0]), m(a[1]), m(0.0)],
        [m(b[0]), m(b[1]), m(1.0)],
    )
}

pub fn all(b: Boundary) -> [[Boundary; 2]; 3] {
    [[b; 2]; 3]
}
