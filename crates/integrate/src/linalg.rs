//! Dense LU factorisation with partial pivoting, for implicit integrators.
//!
//! Algorithm: Gaussian elimination with row partial pivoting (Doolittle
//! form), Golub & Van Loan, *Matrix Computations*, 4th ed. (2013),
//! Algorithm 3.4.1. Backward stable in practice for the small, well-scaled
//! iteration matrices that Rosenbrock methods produce.

/// A square matrix stored row-major: entry (i, j) is `data[i * n + j]`.
#[derive(Debug, Clone, PartialEq)]
pub struct DenseMatrix {
    n: usize,
    data: Vec<f64>,
}

impl DenseMatrix {
    /// n × n matrix of zeros.
    pub fn zeros(n: usize) -> Self {
        Self {
            n,
            data: vec![0.0; n * n],
        }
    }

    /// Order of the matrix.
    pub fn n(&self) -> usize {
        self.n
    }

    /// Entry (i, j).
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.n + j]
    }

    /// Sets entry (i, j).
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.n + j] = v;
    }

    /// Row-major entries.
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    /// Mutable row-major entries.
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }

    /// Resizes to n × n and zeroes every entry.
    pub fn reset(&mut self, n: usize) {
        self.n = n;
        self.data.clear();
        self.data.resize(n * n, 0.0);
    }
}

/// The matrix is singular to working precision (a zero pivot was found).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SingularMatrix {
    /// Elimination step at which the zero pivot appeared.
    pub column: usize,
}

impl Default for DenseMatrix {
    fn default() -> Self {
        DenseMatrix::zeros(0)
    }
}

/// LU factors P A = L U of a square matrix, stored in place.
#[derive(Debug, Clone, PartialEq)]
pub struct Lu {
    lu: DenseMatrix,
    piv: Vec<usize>,
}

impl Lu {
    /// Factorises `a`. Fails if a pivot is exactly zero.
    pub fn factor(a: DenseMatrix) -> Result<Self, SingularMatrix> {
        let mut lu = a;
        let n = lu.n;
        let mut piv: Vec<usize> = (0..n).collect();
        for k in 0..n {
            let mut p = k;
            let mut best = lu.get(k, k).abs();
            for i in k + 1..n {
                let v = lu.get(i, k).abs();
                if v > best {
                    best = v;
                    p = i;
                }
            }
            if best == 0.0 || !best.is_finite() {
                return Err(SingularMatrix { column: k });
            }
            if p != k {
                for j in 0..n {
                    lu.data.swap(k * n + j, p * n + j);
                }
                piv.swap(k, p);
            }
            let pivot = lu.get(k, k);
            for i in k + 1..n {
                let m = lu.get(i, k) / pivot;
                lu.set(i, k, m);
                if m != 0.0 {
                    for j in k + 1..n {
                        let v = lu.get(i, j) - m * lu.get(k, j);
                        lu.set(i, j, v);
                    }
                }
            }
        }
        Ok(Self { lu, piv })
    }

    /// Solves A x = b, overwriting `b` with x.
    pub fn solve_in_place(&self, b: &mut [f64]) {
        let n = self.lu.n;
        assert_eq!(b.len(), n);
        let x: Vec<f64> = self.piv.iter().map(|&p| b[p]).collect();
        b.copy_from_slice(&x);
        for i in 0..n {
            let mut s = b[i];
            for j in 0..i {
                s -= self.lu.get(i, j) * b[j];
            }
            b[i] = s;
        }
        for i in (0..n).rev() {
            let mut s = b[i];
            for j in i + 1..n {
                s -= self.lu.get(i, j) * b[j];
            }
            b[i] = s / self.lu.get(i, i);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_a_system_that_needs_pivoting() {
        // A has a zero in the (0,0) position, so pivoting is required.
        let rows = [[0.0, 2.0, 1.0], [1.0, 1.0, 1.0], [2.0, 1.0, 3.0]];
        let mut a = DenseMatrix::zeros(3);
        for (i, r) in rows.iter().enumerate() {
            for (j, v) in r.iter().enumerate() {
                a.set(i, j, *v);
            }
        }
        let x_true = [1.0, -2.0, 3.0];
        let mut b: Vec<f64> = rows
            .iter()
            .map(|r| r.iter().zip(&x_true).map(|(a, x)| a * x).sum())
            .collect();
        Lu::factor(a).unwrap().solve_in_place(&mut b);
        for (x, t) in b.iter().zip(x_true) {
            assert!((x - t).abs() < 1e-14, "{b:?}");
        }
    }

    #[test]
    fn reports_singular_matrix() {
        let mut a = DenseMatrix::zeros(2);
        a.set(0, 0, 1.0);
        a.set(0, 1, 2.0);
        a.set(1, 0, 2.0);
        a.set(1, 1, 4.0);
        assert!(Lu::factor(a).is_err());
    }
}
