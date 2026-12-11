//! Lagrange quadrilateral elements and Gauss–Legendre quadrature.
//!
//! Isoparametric quadrilaterals of order p = 1 (4-node Q4) and p = 2
//! (9-node Lagrange Q9) on the reference square [−1, 1]², shape functions
//! built as tensor products of 1-D Lagrange polynomials on equally spaced
//! nodes (Hughes, *The Finite Element Method*, Dover 2000, §§3.2, 3.6;
//! Zienkiewicz, Taylor & Zhu, *The Finite Element Method: Its Basis and
//! Fundamentals*, 7th ed., 2013, §6.4).
//!
//! Local node numbering is lexicographic in (ξ, η): node (i, j), i along ξ,
//! j along η, has local index j·(p+1) + i.

/// Gauss–Legendre points and weights on [−1, 1] for n = 1..=5 points,
/// exact for polynomials of degree 2n − 1 (Abramowitz & Stegun, *Handbook
/// of Mathematical Functions*, Table 25.4).
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    match n {
        1 => (vec![0.0], vec![2.0]),
        2 => {
            let a = 1.0 / 3f64.sqrt();
            (vec![-a, a], vec![1.0, 1.0])
        }
        3 => {
            let a = (0.6f64).sqrt();
            (vec![-a, 0.0, a], vec![5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
        }
        4 => {
            let s = (6.0f64 / 5.0).sqrt();
            let x1 = ((3.0 - 2.0 * s) / 7.0).sqrt();
            let x2 = ((3.0 + 2.0 * s) / 7.0).sqrt();
            let w1 = (18.0 + 30f64.sqrt()) / 36.0;
            let w2 = (18.0 - 30f64.sqrt()) / 36.0;
            (vec![-x2, -x1, x1, x2], vec![w2, w1, w1, w2])
        }
        5 => {
            let s = 2.0 * (10.0f64 / 7.0).sqrt();
            let x1 = (5.0 - s).sqrt() / 3.0;
            let x2 = (5.0 + s).sqrt() / 3.0;
            let w0 = 128.0 / 225.0;
            let w1 = (322.0 + 13.0 * 70f64.sqrt()) / 900.0;
            let w2 = (322.0 - 13.0 * 70f64.sqrt()) / 900.0;
            (vec![-x2, -x1, 0.0, x1, x2], vec![w2, w1, w0, w1, w2])
        }
        _ => panic!("Gauss–Legendre rule with {n} points is not tabulated (1..=5)"),
    }
}

/// 2-D tensor-product Gauss rule: points (ξ, η) and weights.
pub fn gauss_square(n: usize) -> Vec<([f64; 2], f64)> {
    let (x, w) = gauss_legendre(n);
    let mut out = Vec::with_capacity(n * n);
    for j in 0..n {
        for i in 0..n {
            out.push(([x[i], x[j]], w[i] * w[j]));
        }
    }
    out
}

/// 1-D Lagrange basis of order p on equally spaced nodes in [−1, 1]:
/// values and derivatives at s.
pub fn lagrange_1d(p: usize, s: f64) -> (Vec<f64>, Vec<f64>) {
    match p {
        1 => (vec![0.5 * (1.0 - s), 0.5 * (1.0 + s)], vec![-0.5, 0.5]),
        2 => (
            vec![0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)],
            vec![s - 0.5, -2.0 * s, s + 0.5],
        ),
        _ => panic!("element order {p} not supported (1 or 2)"),
    }
}

/// Quadrilateral shape functions N_a(ξ, η) and their reference derivatives
/// (∂N_a/∂ξ, ∂N_a/∂η), for order p.
pub fn quad_shape(p: usize, xi: f64, eta: f64) -> (Vec<f64>, Vec<[f64; 2]>) {
    let (nx, dx) = lagrange_1d(p, xi);
    let (ny, dy) = lagrange_1d(p, eta);
    let m = p + 1;
    let mut n = Vec::with_capacity(m * m);
    let mut d = Vec::with_capacity(m * m);
    for j in 0..m {
        for i in 0..m {
            n.push(nx[i] * ny[j]);
            d.push([dx[i] * ny[j], nx[i] * dy[j]]);
        }
    }
    (n, d)
}

/// Shape functions at a point mapped to physical coordinates: values,
/// physical gradients ∂N_a/∂x, the physical point and det J.
#[derive(Debug, Clone)]
pub struct MappedPoint {
    /// N_a.
    pub n: Vec<f64>,
    /// ∇N_a in physical coordinates.
    pub grad: Vec<[f64; 2]>,
    /// Physical coordinates of the point.
    pub x: [f64; 2],
    /// Jacobian determinant of the isoparametric map.
    pub det_j: f64,
}

/// Evaluates the isoparametric map of an element with node coordinates
/// `coords` (local order) at (ξ, η). Panics if the element is inverted
/// (det J ≤ 0), which is a mesh error.
pub fn map_point(p: usize, coords: &[[f64; 2]], xi: f64, eta: f64) -> MappedPoint {
    let (n, d) = quad_shape(p, xi, eta);
    let mut j = [[0.0; 2]; 2];
    let mut x = [0.0; 2];
    for (a, c) in coords.iter().enumerate() {
        x[0] += n[a] * c[0];
        x[1] += n[a] * c[1];
        for r in 0..2 {
            j[0][r] += d[a][0] * c[r];
            j[1][r] += d[a][1] * c[r];
        }
    }
    // j[k][r] = ∂x_r/∂ξ_k.
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    assert!(det > 0.0, "inverted or degenerate element: det J = {det}");
    let inv = [
        [j[1][1] / det, -j[0][1] / det],
        [-j[1][0] / det, j[0][0] / det],
    ];
    // ∂N/∂x_r = Σ_k (J⁻¹)_{r k} ∂N/∂ξ_k with J⁻¹ the inverse of ∂x/∂ξ.
    let grad = d
        .iter()
        .map(|g| {
            [
                inv[0][0] * g[0] + inv[0][1] * g[1],
                inv[1][0] * g[0] + inv[1][1] * g[1],
            ]
        })
        .collect();
    MappedPoint {
        n,
        grad,
        x,
        det_j: det,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_rules_integrate_polynomials_exactly() {
        for n in 1..=5 {
            let (x, w) = gauss_legendre(n);
            for deg in 0..2 * n {
                let num: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(deg as i32)).sum();
                let exact = if deg % 2 == 1 {
                    0.0
                } else {
                    2.0 / (deg as f64 + 1.0)
                };
                assert!((num - exact).abs() < 1e-14, "n={n} deg={deg}");
            }
        }
    }

    #[test]
    fn shape_functions_partition_unity_and_interpolate_nodes() {
        for p in 1..=2 {
            let (n, d) = quad_shape(p, 0.3, -0.7);
            assert!((n.iter().sum::<f64>() - 1.0).abs() < 1e-15);
            let sx: f64 = d.iter().map(|g| g[0]).sum();
            assert!(sx.abs() < 1e-15);
            let m = p + 1;
            for j in 0..m {
                for i in 0..m {
                    let s = -1.0 + 2.0 * i as f64 / p as f64;
                    let t = -1.0 + 2.0 * j as f64 / p as f64;
                    let (n, _) = quad_shape(p, s, t);
                    for (a, v) in n.iter().enumerate() {
                        let e = if a == j * m + i { 1.0 } else { 0.0 };
                        assert!((v - e).abs() < 1e-15);
                    }
                }
            }
        }
    }
}
