//! Reduced collision integrals of the Stockmayer (Lennard-Jones 12-6 plus
//! point dipole) potential, for Chapman–Enskog transport coefficients.
//!
//! Tables: L. Monchick & E. A. Mason, "Transport properties of polar gases",
//! J. Chem. Phys. 35, 1676–1697 (1961): Ω(2,2)* and A* = Ω(2,2)*/Ω(1,1)* on
//! 37 reduced temperatures T* = k_B T/ε and 8 reduced dipole moments
//! δ* = μ²/(2 (4πε₀) ε σ³). δ* = 0 is the Lennard-Jones 12-6 potential.
//! The numbers are transcribed from the copy distributed with Cantera 3.2.0
//! (`src/transport/MMCollisionInt.cpp`, BSD-3-Clause), the table the
//! CHEMKIN TRANSPORT package also uses (Kee et al., CHEMKIN Collection
//! Release 3.6, TRANSPORT manual TRA-036-1, 2000, §2.1: "quadratic
//! interpolation of the tables based on Stockmayer potentials given in
//! Monchick and Mason"); the δ* = 0 column is checked against the
//! independent Neufeld–Janzen–Aziz fit in the tests.
//!
//! Interpolation, as in those codes: across δ*, the least-squares
//! polynomial of degree 6 through the 8 tabulated points of a row (exactly
//! the tabulated value when δ* = 0); across T*, the quadratic through
//! three consecutive rows in ln T*.

/// Reduced temperatures T* = k_B T/ε of the table rows.
pub const TSTAR: [f64; 37] = [
    0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0,
    5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0,
    75.0, 100.0,
];
/// Reduced dipole moments δ* of the table columns.
pub const DELTA: [f64; 8] = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5];
/// Ω(2,2)*(T*, δ*).
pub const OMEGA22: [[f64; 8]; 37] = [
    [4.1005, 4.266, 4.833, 5.742, 6.729, 8.624, 10.34, 11.89],
    [3.2626, 3.305, 3.516, 3.914, 4.433, 5.57, 6.637, 7.618],
    [2.8399, 2.836, 2.936, 3.168, 3.511, 4.329, 5.126, 5.874],
    [2.531, 2.522, 2.586, 2.749, 3.004, 3.64, 4.282, 4.895],
    [2.2837, 2.277, 2.329, 2.46, 2.665, 3.187, 3.727, 4.249],
    [2.0838, 2.081, 2.13, 2.243, 2.417, 2.862, 3.329, 3.786],
    [1.922, 1.924, 1.97, 2.072, 2.225, 2.614, 3.028, 3.435],
    [1.7902, 1.795, 1.84, 1.934, 2.07, 2.417, 2.788, 3.156],
    [1.6823, 1.689, 1.733, 1.82, 1.944, 2.258, 2.596, 2.933],
    [1.5929, 1.601, 1.644, 1.725, 1.838, 2.124, 2.435, 2.746],
    [1.4551, 1.465, 1.504, 1.574, 1.67, 1.913, 2.181, 2.451],
    [1.3551, 1.365, 1.4, 1.461, 1.544, 1.754, 1.989, 2.228],
    [1.28, 1.289, 1.321, 1.374, 1.447, 1.63, 1.838, 2.053],
    [1.2219, 1.231, 1.259, 1.306, 1.37, 1.532, 1.718, 1.912],
    [1.1757, 1.184, 1.209, 1.251, 1.307, 1.451, 1.618, 1.795],
    [1.0933, 1.1, 1.119, 1.15, 1.193, 1.304, 1.435, 1.578],
    [1.0388, 1.044, 1.059, 1.083, 1.117, 1.204, 1.31, 1.428],
    [0.99963, 1.004, 1.016, 1.035, 1.062, 1.133, 1.22, 1.319],
    [0.96988, 0.9732, 0.983, 0.9991, 1.021, 1.079, 1.153, 1.236],
    [0.92676, 0.9291, 0.936, 0.9473, 0.9628, 1.005, 1.058, 1.121],
    [0.89616, 0.8979, 0.903, 0.9114, 0.923, 0.9545, 0.9955, 1.044],
    [
        0.87272, 0.8741, 0.878, 0.8845, 0.8935, 0.9181, 0.9505, 0.9893,
    ],
    [
        0.85379, 0.8549, 0.858, 0.8632, 0.8703, 0.8901, 0.9164, 0.9482,
    ],
    [
        0.83795, 0.8388, 0.8414, 0.8456, 0.8515, 0.8678, 0.8895, 0.916,
    ],
    [
        0.82435, 0.8251, 0.8273, 0.8308, 0.8356, 0.8493, 0.8676, 0.8901,
    ],
    [
        0.80184, 0.8024, 0.8039, 0.8065, 0.8101, 0.8201, 0.8337, 0.8504,
    ],
    [
        0.78363, 0.784, 0.7852, 0.7872, 0.7899, 0.7976, 0.8081, 0.8212,
    ],
    [
        0.76834, 0.7687, 0.7696, 0.7712, 0.7733, 0.7794, 0.7878, 0.7983,
    ],
    [
        0.75518, 0.7554, 0.7562, 0.7575, 0.7592, 0.7642, 0.7711, 0.7797,
    ],
    [
        0.74364, 0.7438, 0.7445, 0.7455, 0.747, 0.7512, 0.7569, 0.7642,
    ],
    [0.71982, 0.72, 0.7204, 0.7211, 0.7221, 0.725, 0.7289, 0.7339],
    [
        0.70097, 0.7011, 0.7014, 0.7019, 0.7026, 0.7047, 0.7076, 0.7112,
    ],
    [
        0.68545, 0.6855, 0.6858, 0.6861, 0.6867, 0.6883, 0.6905, 0.6932,
    ],
    [
        0.67232, 0.6724, 0.6726, 0.6728, 0.6733, 0.6743, 0.6762, 0.6784,
    ],
    [
        0.65099, 0.651, 0.6512, 0.6513, 0.6516, 0.6524, 0.6534, 0.6546,
    ],
    [
        0.61397, 0.6141, 0.6143, 0.6145, 0.6147, 0.6148, 0.6148, 0.6147,
    ],
    [0.5887, 0.5889, 0.5894, 0.59, 0.5903, 0.5901, 0.5895, 0.5885],
];
/// A* = Ω(2,2)*/Ω(1,1)*.
pub const ASTAR: [[f64; 8]; 37] = [
    [1.0231, 1.066, 1.038, 1.04, 1.043, 1.05, 1.052, 1.051],
    [1.0424, 1.045, 1.048, 1.052, 1.056, 1.065, 1.066, 1.064],
    [1.0719, 1.067, 1.06, 1.055, 1.058, 1.068, 1.071, 1.071],
    [1.0936, 1.087, 1.077, 1.069, 1.068, 1.075, 1.078, 1.078],
    [1.1053, 1.098, 1.088, 1.08, 1.078, 1.082, 1.084, 1.084],
    [1.1104, 1.104, 1.096, 1.089, 1.086, 1.089, 1.09, 1.09],
    [1.1114, 1.107, 1.1, 1.095, 1.093, 1.095, 1.096, 1.095],
    [1.1104, 1.107, 1.102, 1.099, 1.098, 1.1, 1.1, 1.099],
    [1.1086, 1.106, 1.102, 1.101, 1.101, 1.105, 1.105, 1.104],
    [1.1063, 1.104, 1.103, 1.103, 1.104, 1.108, 1.109, 1.108],
    [1.102, 1.102, 1.103, 1.105, 1.107, 1.112, 1.115, 1.115],
    [1.0985, 1.099, 1.101, 1.104, 1.108, 1.115, 1.119, 1.12],
    [1.096, 1.096, 1.099, 1.103, 1.108, 1.116, 1.121, 1.124],
    [1.0943, 1.095, 1.099, 1.102, 1.108, 1.117, 1.123, 1.126],
    [1.0934, 1.094, 1.097, 1.102, 1.107, 1.116, 1.123, 1.128],
    [1.0926, 1.094, 1.097, 1.099, 1.105, 1.115, 1.123, 1.13],
    [1.0934, 1.095, 1.097, 1.099, 1.104, 1.113, 1.122, 1.129],
    [1.0948, 1.096, 1.098, 1.1, 1.103, 1.112, 1.119, 1.127],
    [1.0965, 1.097, 1.099, 1.101, 1.104, 1.11, 1.118, 1.126],
    [1.0997, 1.1, 1.101, 1.102, 1.105, 1.11, 1.116, 1.123],
    [1.1025, 1.103, 1.104, 1.105, 1.106, 1.11, 1.115, 1.121],
    [1.105, 1.105, 1.106, 1.107, 1.108, 1.111, 1.115, 1.12],
    [1.1072, 1.107, 1.108, 1.108, 1.109, 1.112, 1.115, 1.119],
    [1.1091, 1.109, 1.109, 1.11, 1.111, 1.113, 1.115, 1.119],
    [1.1107, 1.111, 1.111, 1.111, 1.112, 1.114, 1.116, 1.119],
    [1.1133, 1.114, 1.113, 1.114, 1.114, 1.115, 1.117, 1.119],
    [1.1154, 1.115, 1.116, 1.116, 1.116, 1.117, 1.118, 1.12],
    [1.1172, 1.117, 1.117, 1.118, 1.118, 1.118, 1.119, 1.12],
    [1.1186, 1.119, 1.119, 1.119, 1.119, 1.119, 1.12, 1.121],
    [1.1199, 1.12, 1.12, 1.12, 1.12, 1.121, 1.121, 1.122],
    [1.1223, 1.122, 1.122, 1.122, 1.122, 1.123, 1.123, 1.124],
    [1.1243, 1.124, 1.124, 1.124, 1.124, 1.124, 1.125, 1.125],
    [1.1259, 1.126, 1.126, 1.126, 1.126, 1.126, 1.126, 1.126],
    [1.1273, 1.127, 1.127, 1.127, 1.127, 1.127, 1.127, 1.128],
    [1.1297, 1.13, 1.13, 1.13, 1.13, 1.13, 1.13, 1.129],
    [1.1339, 1.134, 1.134, 1.135, 1.135, 1.134, 1.134, 1.132],
    [1.1364, 1.137, 1.137, 1.138, 1.139, 1.138, 1.137, 1.135],
];

const DEGREE: usize = 6;

/// Least-squares polynomial coefficients (ascending powers of δ*) of every
/// row of `table`, degree 6 over the 8 tabulated δ*.
fn delta_fits(table: &[[f64; 8]; 37]) -> Vec<[f64; DEGREE + 1]> {
    table
        .iter()
        .map(|row| {
            // Normal equations (8 points, 7 unknowns), solved by Gaussian
            // elimination with partial pivoting.
            let n = DEGREE + 1;
            let mut a = [[0.0; DEGREE + 2]; DEGREE + 1];
            for (r, ar) in a.iter_mut().enumerate() {
                for (c, arc) in ar.iter_mut().take(n).enumerate() {
                    *arc = DELTA.iter().map(|d| d.powi((r + c) as i32)).sum();
                }
                ar[n] = DELTA
                    .iter()
                    .zip(row)
                    .map(|(d, y)| d.powi(r as i32) * y)
                    .sum();
            }
            for col in 0..n {
                let p = (col..n)
                    .max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))
                    .unwrap();
                a.swap(col, p);
                for r in col + 1..n {
                    let f = a[r][col] / a[col][col];
                    for c in col..=n {
                        a[r][c] -= f * a[col][c];
                    }
                }
            }
            let mut x = [0.0; DEGREE + 1];
            for r in (0..n).rev() {
                let s: f64 = (r + 1..n).map(|c| a[r][c] * x[c]).sum();
                x[r] = (a[r][n] - s) / a[r][r];
            }
            x
        })
        .collect()
}

/// Ω(2,2)* and A* as functions of (T*, δ*).
#[derive(Debug, Clone)]
pub struct CollisionIntegrals {
    omega22: Vec<[f64; DEGREE + 1]>,
    astar: Vec<[f64; DEGREE + 1]>,
    ln_t: [f64; 37],
}

impl Default for CollisionIntegrals {
    fn default() -> Self {
        Self::new()
    }
}

impl CollisionIntegrals {
    /// Prepares the δ* fits.
    pub fn new() -> Self {
        Self {
            omega22: delta_fits(&OMEGA22),
            astar: delta_fits(&ASTAR),
            ln_t: TSTAR.map(f64::ln),
        }
    }

    fn lookup(
        &self,
        table: &[[f64; 8]; 37],
        fits: &[[f64; DEGREE + 1]],
        ts: f64,
        delta: f64,
    ) -> f64 {
        // Rows i1, i1+1, i1+2 around T* (clamped to the table).
        let i = TSTAR.iter().position(|&t| ts < t).unwrap_or(37);
        let i1 = i.saturating_sub(1).min(34);
        let row = |k: usize| {
            if delta == 0.0 {
                table[k][0]
            } else {
                fits[k].iter().rev().fold(0.0, |acc, c| acc * delta + c)
            }
        };
        let (x, y) = (
            [self.ln_t[i1], self.ln_t[i1 + 1], self.ln_t[i1 + 2]],
            [row(i1), row(i1 + 1), row(i1 + 2)],
        );
        quadratic(ts.ln(), x, y)
    }

    /// Ω(2,2)*(T*, δ*).
    pub fn omega22(&self, ts: f64, delta: f64) -> f64 {
        self.lookup(&OMEGA22, &self.omega22, ts, delta)
    }

    /// A*(T*, δ*) = Ω(2,2)*/Ω(1,1)*.
    pub fn astar(&self, ts: f64, delta: f64) -> f64 {
        self.lookup(&ASTAR, &self.astar, ts, delta)
    }

    /// Ω(1,1)*(T*, δ*) = Ω(2,2)*/A*.
    pub fn omega11(&self, ts: f64, delta: f64) -> f64 {
        self.omega22(ts, delta) / self.astar(ts, delta)
    }
}

/// The parabola through (x₀,y₀), (x₁,y₁), (x₂,y₂), evaluated at `x`.
fn quadratic(x: f64, xs: [f64; 3], ys: [f64; 3]) -> f64 {
    let (d21, d32) = (xs[1] - xs[0], xs[2] - xs[1]);
    let d31 = d21 + d32;
    let (dy21, dy32) = (ys[1] - ys[0], ys[2] - ys[1]);
    let a = (d21 * dy32 - dy21 * d32) / (d21 * d31 * d32);
    a * (x - xs[0]) * (x - xs[1]) + dy21 / d21 * (x - xs[1]) + ys[1]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// P. D. Neufeld, A. R. Janzen, R. A. Aziz, "Empirical equations to
    /// calculate 16 of the transport collision integrals Ω(l,s)* for the
    /// Lennard-Jones (12–6) potential", J. Chem. Phys. 57, 1100 (1972):
    /// Ω(1,1)* = A/T*^B + C/exp(D T*) + E/exp(F T*) + G/exp(H T*),
    /// Ω(2,2)* = A/T*^B + C/exp(D T*) + E/exp(F T*) + R T*^B sin(S T*^W − P).
    /// Coefficients as transcribed by H. Binous & A. Bellagi, "Accurate
    /// approximation of collision integrals using Neufeld's empirical
    /// equations", Wolfram Cloud notebook (read 2026-12-11).
    fn neufeld11(t: f64) -> f64 {
        1.06036 / t.powf(0.15610)
            + 0.19300 / (0.47635 * t).exp()
            + 1.03587 / (1.52996 * t).exp()
            + 1.76474 / (3.89411 * t).exp()
    }
    fn neufeld22(t: f64) -> f64 {
        1.16145 / t.powf(0.14874) + 0.52487 / (0.77320 * t).exp() + 2.16178 / (2.43787 * t).exp()
            - 6.43510e-4 * t.powf(0.14874) * (18.0323 * t.powf(-0.76830) - 7.27371).sin()
    }

    #[test]
    fn lennard_jones_column_matches_neufeld_fit() {
        // The two independent representations agree to 0.25 % up to
        // T* = 25 and to 0.5 % up to T* = 100 (where the 1961 table and
        // the 1972 fit's input data differ most).
        let c = CollisionIntegrals::new();
        for &t in &[0.3, 0.5, 0.8, 1.0, 1.7, 3.0, 5.5, 10.0, 22.0, 60.0, 100.0] {
            let tol = if t <= 25.0 { 2.5e-3 } else { 5e-3 };
            let e11 = c.omega11(t, 0.0) / neufeld11(t) - 1.0;
            let e22 = c.omega22(t, 0.0) / neufeld22(t) - 1.0;
            assert!(e11.abs() < tol && e22.abs() < tol, "T* {t}: {e11} {e22}");
        }
    }

    #[test]
    fn interpolation_reproduces_table_nodes() {
        let c = CollisionIntegrals::new();
        for (i, &t) in TSTAR.iter().enumerate() {
            assert!((c.omega22(t, 0.0) - OMEGA22[i][0]).abs() < 1e-12);
            // The δ* fit is a least-squares fit: close to, not through, the nodes.
            for (j, &d) in DELTA.iter().enumerate().skip(1) {
                let rel = (c.omega22(t, d) / OMEGA22[i][j] - 1.0).abs();
                assert!(rel < 0.01, "T* {t} δ* {d}: {rel}");
            }
        }
    }
}
