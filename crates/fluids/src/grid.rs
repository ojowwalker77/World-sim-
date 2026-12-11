//! Uniform Cartesian finite-volume grid with ghost cells.

use worldsim_units::prelude::*;
use worldsim_units::si::{length::meter, volume::cubic_meter};

/// Ghost layers on each side of an active direction. Two are needed by the
/// four-cell stencil of MUSCL reconstruction.
pub const NG: usize = 2;

/// Uniform Cartesian grid of `n[0] × n[1] × n[2]` cells covering an
/// axis-aligned box. A direction with one cell is inactive: the problem is
/// then 1-D or 2-D, and the cell's extent in that direction is the
/// (arbitrary) thickness used for volumes and totals.
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    pub(crate) n: [usize; 3],
    /// Lower corner, m.
    pub(crate) lower: [f64; 3],
    /// Cell widths, m.
    pub(crate) dx: [f64; 3],
    /// Ghost layers per direction (NG if active, 0 otherwise).
    pub(crate) ng: [usize; 3],
    /// Padded sizes n + 2 ng.
    pub(crate) padded: [usize; 3],
    /// Strides of the padded storage (x fastest).
    pub(crate) stride: [usize; 3],
}

impl Grid {
    /// Grid of `cells` cells spanning `lower` to `upper`.
    pub fn new(cells: [usize; 3], lower: [Length; 3], upper: [Length; 3]) -> Self {
        let mut dx = [0.0; 3];
        let mut ng = [0; 3];
        let mut padded = [0; 3];
        for d in 0..3 {
            assert!(cells[d] >= 1, "need at least one cell in direction {d}");
            let len = upper[d].value - lower[d].value;
            assert!(len > 0.0, "upper must exceed lower in direction {d}");
            dx[d] = len / cells[d] as f64;
            ng[d] = if cells[d] > 1 { NG } else { 0 };
            padded[d] = cells[d] + 2 * ng[d];
        }
        let stride = [1, padded[0], padded[0] * padded[1]];
        Self {
            n: cells,
            lower: lower.map(|l| l.value),
            dx,
            ng,
            padded,
            stride,
        }
    }

    /// Number of interior cells in each direction.
    pub fn cells(&self) -> [usize; 3] {
        self.n
    }

    /// Cell widths.
    pub fn spacing(&self) -> [Length; 3] {
        self.dx.map(Length::new::<meter>)
    }

    /// True if direction `d` has more than one cell.
    pub fn active(&self, d: usize) -> bool {
        self.n[d] > 1
    }

    /// Cell volume.
    pub fn cell_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.dx[0] * self.dx[1] * self.dx[2])
    }

    /// Centre of interior cell (i, j, k), zero-based.
    pub fn cell_center(&self, ijk: [usize; 3]) -> [Length; 3] {
        let c = self.center_raw(ijk);
        c.map(Length::new::<meter>)
    }

    pub(crate) fn center_raw(&self, ijk: [usize; 3]) -> [f64; 3] {
        [0, 1, 2].map(|d| self.lower[d] + (ijk[d] as f64 + 0.5) * self.dx[d])
    }

    pub(crate) fn len_padded(&self) -> usize {
        self.padded[0] * self.padded[1] * self.padded[2]
    }

    /// Storage index of interior cell (i, j, k).
    pub(crate) fn idx(&self, ijk: [usize; 3]) -> usize {
        (ijk[0] + self.ng[0]) * self.stride[0]
            + (ijk[1] + self.ng[1]) * self.stride[1]
            + (ijk[2] + self.ng[2]) * self.stride[2]
    }

    /// Storage index from padded coordinates.
    pub(crate) fn pidx(&self, p: [usize; 3]) -> usize {
        p[0] * self.stride[0] + p[1] * self.stride[1] + p[2] * self.stride[2]
    }

    /// Calls `f` with every interior cell index triple, x fastest.
    pub(crate) fn for_each_interior(&self, mut f: impl FnMut([usize; 3])) {
        for k in 0..self.n[2] {
            for j in 0..self.n[1] {
                for i in 0..self.n[0] {
                    f([i, j, k]);
                }
            }
        }
    }
}
