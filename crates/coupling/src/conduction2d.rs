//! Two-dimensional heat conduction in a rectangular block by finite
//! volumes, written as a coupling participant.
//!
//! ρ c_p ∂T/∂t = ∇·(k ∇T) (Carslaw & Jaeger, *Conduction of Heat in Solids*,
//! 2nd ed., OUP 1959, §1.6) on a uniform grid of `n[0] × n[1]` cells in the
//! (x, z) plane, per metre of depth. Neighbouring cells exchange heat through
//! the face conductance k/Δ; a prescribed boundary temperature acts through
//! the half-cell conductance 2k/Δ. Time stepping is forward Euler,
//! sub-cycled so that every sub-step satisfies the exact positivity bound
//! Δt Σ G ≤ C of each cell (the update is then a convex combination and
//! obeys the maximum principle).
//!
//! Every face of the boundary reports the heat that crossed it, computed
//! from the same fluxes the update used, so over every call
//!
//! ```text
//! Σ ρ c_p ΔV (Tⁿ⁺¹ − Tⁿ) = Σ boundary heat      (to round-off)
//! ```

use crate::conduction::ConductionMaterial;

/// Condition on one side of the block during a call to
/// [`ConductionBlock::advance`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BlockSide<'a> {
    /// No heat crosses.
    Insulated,
    /// Uniform prescribed temperature, K.
    Temperature(f64),
    /// Prescribed heat flux into the block, per face, W m⁻²; faces ordered
    /// along the other axis.
    Flux(&'a [f64]),
}

/// A rectangle of one conducting material.
#[derive(Debug, Clone)]
pub struct ConductionBlock {
    material: ConductionMaterial,
    n: [usize; 2],
    h: [f64; 2],
    temp: Vec<f64>,
    next: Vec<f64>,
}

impl ConductionBlock {
    /// Block [0, size[0]] × [0, size[1]] (m) with `n` cells and initial
    /// temperature `t0(x, z)` (K) sampled at the cell centres.
    pub fn new(
        material: ConductionMaterial,
        size: [f64; 2],
        n: [usize; 2],
        t0: impl Fn(f64, f64) -> f64,
    ) -> Self {
        assert!(n[0] >= 1 && n[1] >= 1 && size[0] > 0.0 && size[1] > 0.0);
        let h = [size[0] / n[0] as f64, size[1] / n[1] as f64];
        let mut temp = Vec::with_capacity(n[0] * n[1]);
        for j in 0..n[1] {
            for i in 0..n[0] {
                temp.push(t0((i as f64 + 0.5) * h[0], (j as f64 + 0.5) * h[1]));
            }
        }
        Self {
            material,
            n,
            h,
            next: temp.clone(),
            temp,
        }
    }

    /// Material of the block.
    pub fn material(&self) -> ConductionMaterial {
        self.material
    }

    /// Cells per axis.
    pub fn cells(&self) -> [usize; 2] {
        self.n
    }

    /// Cell size per axis, m.
    pub fn spacing(&self) -> [f64; 2] {
        self.h
    }

    /// Temperature of cell (i, j), K.
    pub fn temperature(&self, i: usize, j: usize) -> f64 {
        self.temp[i + self.n[0] * j]
    }

    /// Temperatures of the cells along side `side` (0 = low, 1 = high) of
    /// axis `d`, ordered along the other axis, K.
    pub fn boundary_cells(&self, d: usize, side: usize) -> Vec<f64> {
        let e = 1 - d;
        let edge = if side == 0 { 0 } else { self.n[d] - 1 };
        (0..self.n[e])
            .map(|m| {
                let mut p = [0; 2];
                p[d] = edge;
                p[e] = m;
                self.temperature(p[0], p[1])
            })
            .collect()
    }

    /// Conductance between a cell centre and its boundary face on axis
    /// `d`, k/(Δ_d/2), W m⁻² K⁻¹.
    pub fn half_cell_conductance(&self, d: usize) -> f64 {
        2.0 * self.material.conductivity / self.h[d]
    }

    /// ∫ ρ c_p T dA, J per metre of depth.
    pub fn heat_content(&self) -> f64 {
        self.material.volumetric_heat_capacity()
            * self.h[0]
            * self.h[1]
            * self.temp.iter().sum::<f64>()
    }

    /// Largest stable forward-Euler step with every side held at a
    /// temperature (the most restrictive case), s.
    pub fn stable_time_step(&self) -> f64 {
        let k = self.material.conductivity;
        let c = self.material.volumetric_heat_capacity() * self.h[0] * self.h[1];
        // A corner cell next to two isothermal sides: 1 + 2 face
        // conductances per axis, each times the face length.
        let g: f64 = (0..2)
            .map(|d| {
                let per = k / self.h[d] * self.h[1 - d];
                if self.n[d] == 1 {
                    4.0 * per
                } else {
                    3.0 * per
                }
            })
            .sum();
        c / g
    }

    /// Advances by `dt` (s) with the side conditions `sides[d][side]` held
    /// over the call, in as many equal forward-Euler sub-steps as the
    /// stability bound needs. Returns the heat that entered through every
    /// boundary face, `[d][side][face]`, J per metre of depth.
    pub fn advance(&mut self, dt: f64, sides: [[BlockSide<'_>; 2]; 2]) -> [[Vec<f64>; 2]; 2] {
        for (d, pair) in sides.iter().enumerate() {
            for s in pair {
                if let BlockSide::Flux(q) = s {
                    assert_eq!(q.len(), self.n[1 - d], "one flux per face");
                }
            }
        }
        let steps = (dt / self.stable_time_step()).ceil().max(1.0) as usize;
        let tau = dt / steps as f64;
        let mut heat = [0, 1].map(|d| [vec![0.0; self.n[1 - d]], vec![0.0; self.n[1 - d]]]);
        for _ in 0..steps {
            self.substep(tau, &sides, &mut heat);
        }
        heat
    }

    fn substep(
        &mut self,
        tau: f64,
        sides: &[[BlockSide<'_>; 2]; 2],
        heat: &mut [[Vec<f64>; 2]; 2],
    ) {
        let [nx, nz] = self.n;
        let k = self.material.conductivity;
        let cap = self.material.volumetric_heat_capacity() * self.h[0] * self.h[1];
        // Rate of heat into each cell, W per metre of depth.
        let mut rate = vec![0.0; nx * nz];
        let id = |i: usize, j: usize| i + nx * j;
        for d in 0..2 {
            let e = 1 - d;
            let len = self.h[e];
            let g = k / self.h[d] * len;
            let stride = if d == 0 { 1 } else { nx };
            // Interior faces.
            for m in 0..self.n[e] {
                for l in 0..self.n[d] - 1 {
                    let mut p = [0; 2];
                    p[d] = l;
                    p[e] = m;
                    let a = id(p[0], p[1]);
                    let q = g * (self.temp[a + stride] - self.temp[a]);
                    rate[a] += q;
                    rate[a + stride] -= q;
                }
            }
            // Boundary faces.
            for (side, cond) in sides[d].iter().enumerate() {
                let edge = if side == 0 { 0 } else { self.n[d] - 1 };
                for m in 0..self.n[e] {
                    let mut p = [0; 2];
                    p[d] = edge;
                    p[e] = m;
                    let a = id(p[0], p[1]);
                    let q = match *cond {
                        BlockSide::Insulated => 0.0,
                        BlockSide::Temperature(tb) => 2.0 * g * (tb - self.temp[a]),
                        BlockSide::Flux(f) => f[m] * len,
                    };
                    rate[a] += q;
                    heat[d][side][m] += q * tau;
                }
            }
        }
        for (n, (t, r)) in self.next.iter_mut().zip(self.temp.iter().zip(&rate)) {
            *n = t + tau * r / cap;
        }
        std::mem::swap(&mut self.temp, &mut self.next);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Arbitrary property set: these tests check discrete identities only.
    const MEDIUM: ConductionMaterial = ConductionMaterial {
        conductivity: 2.0,
        density: 1.5,
        specific_heat: 3.0,
    };

    #[test]
    fn heat_budget_closes() {
        let mut b = ConductionBlock::new(MEDIUM, [0.3, 1.0], [6, 20], |x, z| 1.0 + x * z);
        let flux: Vec<f64> = (0..20).map(|m| (m as f64 * 0.3).sin()).collect();
        let before = b.heat_content();
        let heat = b.advance(
            0.05,
            [
                [BlockSide::Temperature(2.0), BlockSide::Flux(&flux)],
                [BlockSide::Insulated, BlockSide::Temperature(0.5)],
            ],
        );
        let total: f64 = heat.iter().flatten().flatten().sum();
        assert!((b.heat_content() - before - total).abs() < 1e-14 * before);
    }

    #[test]
    fn steady_state_is_the_linear_profile() {
        let mut b = ConductionBlock::new(MEDIUM, [1.0, 0.5], [10, 4], |_, _| 0.0);
        let sides = [
            [BlockSide::Temperature(1.0), BlockSide::Temperature(3.0)],
            [BlockSide::Insulated, BlockSide::Insulated],
        ];
        for _ in 0..400 {
            b.advance(0.1, sides);
        }
        for i in 0..10 {
            let exact = 1.0 + 2.0 * (i as f64 + 0.5) / 10.0;
            for j in 0..4 {
                assert!((b.temperature(i, j) - exact).abs() < 1e-12);
            }
        }
    }
}
