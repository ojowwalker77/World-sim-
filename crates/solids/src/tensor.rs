//! Second-order symmetric tensors and fourth-order stiffness tensors in
//! Voigt notation.
//!
//! Convention (Nye, *Physical Properties of Crystals*, OUP 1957, ch. VIII;
//! Auld, *Acoustic Fields and Waves in Solids*, Vol. 1, 2nd ed., Krieger
//! 1990, ch. 3): index pairs map 11→1, 22→2, 33→3, 23→4, 13→5, 12→6.
//!
//! - Stress: σ = [σ11, σ22, σ33, σ23, σ13, σ12].
//! - Strain: ε = [ε11, ε22, ε33, 2ε23, 2ε13, 2ε12] (engineering shear strain),
//!   so that σ_I = C_IJ ε_J and the strain energy density is ½ σ·ε.
//!
//! Kernel units: stress and stiffness in Pa, strain dimensionless.

/// A symmetric 3 × 3 tensor stored as its six Voigt components.
///
/// The type does not know whether it holds a stress or a strain; methods that
/// depend on the shear convention say which they expect.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sym3(pub [f64; 6]);

impl Sym3 {
    /// The zero tensor.
    pub const ZERO: Sym3 = Sym3([0.0; 6]);

    /// The identity tensor δ_ij.
    pub const IDENTITY: Sym3 = Sym3([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);

    /// Builds a stress-like tensor from its full 3 × 3 matrix (upper triangle
    /// used).
    pub fn from_matrix(m: [[f64; 3]; 3]) -> Self {
        Sym3([m[0][0], m[1][1], m[2][2], m[1][2], m[0][2], m[0][1]])
    }

    /// Full 3 × 3 matrix of a stress-like tensor (Voigt shear entries are the
    /// tensor components themselves).
    pub fn to_matrix(&self) -> [[f64; 3]; 3] {
        let s = &self.0;
        [[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]]
    }

    /// Trace σ_kk.
    pub fn trace(&self) -> f64 {
        self.0[0] + self.0[1] + self.0[2]
    }

    /// Mean (hydrostatic) part σ_kk / 3.
    pub fn mean(&self) -> f64 {
        self.trace() / 3.0
    }

    /// Deviatoric part s_ij = σ_ij − (σ_kk/3) δ_ij of a stress-like tensor.
    pub fn deviator(&self) -> Sym3 {
        let m = self.mean();
        let s = &self.0;
        Sym3([s[0] - m, s[1] - m, s[2] - m, s[3], s[4], s[5]])
    }

    /// Double contraction a_ij b_ij of two stress-like tensors.
    pub fn ddot(&self, other: &Sym3) -> f64 {
        let (a, b) = (&self.0, &other.0);
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 2.0 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5])
    }

    /// Second invariant of the deviator, J₂ = ½ s_ij s_ij, of a stress.
    pub fn j2(&self) -> f64 {
        let s = self.deviator();
        0.5 * s.ddot(&s)
    }

    /// Third invariant of the deviator, J₃ = det(s), of a stress.
    pub fn j3(&self) -> f64 {
        let m = self.deviator().to_matrix();
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }

    /// Von Mises equivalent stress σ_eq = √(3 J₂).
    pub fn von_mises(&self) -> f64 {
        (3.0 * self.j2()).sqrt()
    }

    /// Principal values of a stress-like tensor, sorted σ₁ ≥ σ₂ ≥ σ₃.
    ///
    /// Closed form via the Lode angle (Nayak & Zienkiewicz, *Int. J. Numer.
    /// Meth. Eng.* 4, 655 (1972); Smith, *Comm. ACM* 4, 168 (1961)), exact for
    /// a symmetric tensor up to rounding.
    pub fn principal(&self) -> [f64; 3] {
        let m = self.mean();
        let j2 = self.j2();
        if j2 <= 1e-30 * (m * m).max(f64::MIN_POSITIVE) || j2 == 0.0 {
            return [m, m, m];
        }
        let j3 = self.j3();
        let r = (j2 / 3.0).sqrt();
        // cos 3θ = (3√3/2) J₃ / J₂^{3/2}, clamped against rounding.
        let c = (1.5 * 3f64.sqrt() * j3 / j2.powf(1.5)).clamp(-1.0, 1.0);
        let theta = c.acos() / 3.0;
        let two_pi_3 = 2.0 * std::f64::consts::PI / 3.0;
        let mut v = [
            m + 2.0 * r * theta.cos(),
            m + 2.0 * r * (theta - two_pi_3).cos(),
            m + 2.0 * r * (theta + two_pi_3).cos(),
        ];
        v.sort_by(|a, b| b.total_cmp(a));
        v
    }

    /// Adds `other` scaled by `k`.
    pub fn add_scaled(&self, other: &Sym3, k: f64) -> Sym3 {
        let mut out = *self;
        for i in 0..6 {
            out.0[i] += k * other.0[i];
        }
        out
    }

    /// Scales every component by `k`.
    pub fn scale(&self, k: f64) -> Sym3 {
        let mut out = *self;
        for v in &mut out.0 {
            *v *= k;
        }
        out
    }

    /// Converts a tensorial strain (shear entries ε_ij) to the Voigt
    /// engineering form (shear entries 2ε_ij).
    pub fn to_engineering_strain(&self) -> Sym3 {
        let s = &self.0;
        Sym3([s[0], s[1], s[2], 2.0 * s[3], 2.0 * s[4], 2.0 * s[5]])
    }

    /// Converts an engineering Voigt strain to its tensorial form.
    pub fn to_tensor_strain(&self) -> Sym3 {
        let s = &self.0;
        Sym3([s[0], s[1], s[2], 0.5 * s[3], 0.5 * s[4], 0.5 * s[5]])
    }
}

/// A 6 × 6 matrix in Voigt notation: a stiffness C_IJ (Pa) or a compliance
/// S_IJ (Pa⁻¹), acting on engineering strains.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Voigt6(pub [[f64; 6]; 6]);

impl Voigt6 {
    /// The zero matrix.
    pub const ZERO: Voigt6 = Voigt6([[0.0; 6]; 6]);

    /// Matrix-vector product, σ_I = C_IJ ε_J.
    pub fn apply(&self, e: &Sym3) -> Sym3 {
        let mut out = [0.0; 6];
        for (i, row) in self.0.iter().enumerate() {
            out[i] = row.iter().zip(e.0.iter()).map(|(c, x)| c * x).sum();
        }
        Sym3(out)
    }

    /// Largest |C_IJ − C_JI|, relative to the largest entry.
    pub fn asymmetry(&self) -> f64 {
        let scale = self.max_abs().max(f64::MIN_POSITIVE);
        let mut a: f64 = 0.0;
        for i in 0..6 {
            for j in 0..6 {
                a = a.max((self.0[i][j] - self.0[j][i]).abs());
            }
        }
        a / scale
    }

    /// Largest |entry|.
    pub fn max_abs(&self) -> f64 {
        self.0.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()))
    }

    /// Inverse by Gauss–Jordan elimination with partial pivoting
    /// (Golub & Van Loan, *Matrix Computations*, 4th ed., §3.4). Returns
    /// `None` if the matrix is singular to working precision.
    pub fn inverse(&self) -> Option<Voigt6> {
        let mut a = self.0;
        let mut inv = [[0.0; 6]; 6];
        for (i, row) in inv.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        let scale = self.max_abs();
        for col in 0..6 {
            let piv = (col..6)
                .max_by(|&p, &q| a[p][col].abs().total_cmp(&a[q][col].abs()))
                .expect("non-empty range");
            if a[piv][col].abs() <= 1e-14 * scale {
                return None;
            }
            a.swap(col, piv);
            inv.swap(col, piv);
            let d = a[col][col];
            for j in 0..6 {
                a[col][j] /= d;
                inv[col][j] /= d;
            }
            for r in 0..6 {
                if r != col {
                    let f = a[r][col];
                    if f != 0.0 {
                        for j in 0..6 {
                            a[r][j] -= f * a[col][j];
                            inv[r][j] -= f * inv[col][j];
                        }
                    }
                }
            }
        }
        Some(Voigt6(inv))
    }

    /// Eigenvalues of the symmetric part, ascending, by the cyclic Jacobi
    /// method. Used to check positive definiteness (Born stability).
    pub fn symmetric_eigenvalues(&self) -> [f64; 6] {
        let mut a = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                a[i][j] = 0.5 * (self.0[i][j] + self.0[j][i]);
            }
        }
        let mut ev = jacobi_eigenvalues::<6>(a);
        ev.sort_by(|x, y| x.total_cmp(y));
        ev
    }

    /// Converts a fourth-order component C_ijkl (indices 0..3) from Voigt form.
    pub fn component(&self, i: usize, j: usize, k: usize, l: usize) -> f64 {
        self.0[voigt_index(i, j)][voigt_index(k, l)]
    }

    /// Rotates the stiffness tensor: C'_ijkl = R_ip R_jq R_kr R_ls C_pqrs.
    /// `r` must be a proper orthogonal matrix (rows are the new axes in old
    /// coordinates). Uses the Bond (1943) 6 × 6 stress transformation matrix,
    /// C' = M C Mᵀ (Auld 1990, §3.D).
    pub fn rotate(&self, r: [[f64; 3]; 3]) -> Voigt6 {
        let m = bond_matrix(r);
        let mut tmp = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                tmp[i][j] = (0..6).map(|k| m[i][k] * self.0[k][j]).sum();
            }
        }
        let mut out = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                out[i][j] = (0..6).map(|k| tmp[i][k] * m[j][k]).sum();
            }
        }
        Voigt6(out)
    }
}

/// Voigt index of the tensor index pair (i, j), 0-based.
pub fn voigt_index(i: usize, j: usize) -> usize {
    match (i, j) {
        (0, 0) => 0,
        (1, 1) => 1,
        (2, 2) => 2,
        (1, 2) | (2, 1) => 3,
        (0, 2) | (2, 0) => 4,
        (0, 1) | (1, 0) => 5,
        _ => panic!("tensor index out of range: ({i}, {j})"),
    }
}

/// Bond stress transformation matrix for rotation `r` (Auld 1990, eq. 3.32).
fn bond_matrix(a: [[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
    let mut m = [[0.0; 6]; 6];
    for (big_i, &(i, j)) in pairs.iter().enumerate() {
        for (big_j, &(k, l)) in pairs.iter().enumerate() {
            m[big_i][big_j] = if k == l {
                a[i][k] * a[j][l]
            } else {
                a[i][k] * a[j][l] + a[i][l] * a[j][k]
            };
        }
    }
    m
}

/// Eigenvalues of a real symmetric N × N matrix by the cyclic Jacobi method
/// (Golub & Van Loan 2013, Algorithm 8.5.3). Converges quadratically; the
/// result is accurate to a few ulps of the largest eigenvalue.
pub fn jacobi_eigenvalues<const N: usize>(a: [[f64; N]; N]) -> [f64; N] {
    jacobi_eigen(a).0
}

/// Eigenvalues and eigenvectors (columns of the returned matrix) of a real
/// symmetric matrix by the cyclic Jacobi method.
pub fn jacobi_eigen<const N: usize>(mut a: [[f64; N]; N]) -> ([f64; N], [[f64; N]; N]) {
    let mut v = [[0.0; N]; N];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..N {
            diag += a[i][i] * a[i][i];
            for j in i + 1..N {
                off += a[i][j] * a[i][j];
            }
        }
        if off <= 1e-32 * diag || off == 0.0 {
            break;
        }
        for p in 0..N {
            for q in p + 1..N {
                if a[p][q] == 0.0 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..N {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..N {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..N {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut ev = [0.0; N];
    for i in 0..N {
        ev[i] = a[i][i];
    }
    (ev, v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn principal_values_of_diagonal_and_rotated_tensor() {
        let d = Sym3([3.0, -1.0, 2.0, 0.0, 0.0, 0.0]);
        for (a, b) in d.principal().iter().zip([3.0, 2.0, -1.0]) {
            assert!((a - b).abs() < 1e-14);
        }
        // Rotate by 30° about z: principal values are invariant.
        let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let m = d.to_matrix();
        let mut rm = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        rm[i][j] += r[i][k] * r[j][l] * m[k][l];
                    }
                }
            }
        }
        let p = Sym3::from_matrix(rm).principal();
        for (a, b) in p.iter().zip([3.0, 2.0, -1.0]) {
            assert!((a - b).abs() < 1e-13, "{p:?}");
        }
    }

    #[test]
    fn von_mises_of_uniaxial_and_pure_shear() {
        assert!((Sym3([5.0, 0.0, 0.0, 0.0, 0.0, 0.0]).von_mises() - 5.0).abs() < 1e-14);
        // Pure shear τ: σ_eq = √3 τ.
        let t = Sym3([0.0, 0.0, 0.0, 0.0, 0.0, 2.0]).von_mises();
        assert!((t - 2.0 * 3f64.sqrt()).abs() < 1e-14);
    }

    #[test]
    fn inverse_times_matrix_is_identity() {
        let mut c = Voigt6::ZERO;
        for i in 0..6 {
            for j in 0..6 {
                c.0[i][j] = if i == j {
                    4.0 + i as f64
                } else {
                    0.3 / (1.0 + (i + j) as f64)
                };
            }
        }
        let s = c.inverse().unwrap();
        for i in 0..6 {
            for j in 0..6 {
                let v: f64 = (0..6).map(|k| c.0[i][k] * s.0[k][j]).sum();
                assert!((v - if i == j { 1.0 } else { 0.0 }).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn rotation_by_identity_and_back() {
        let mut c = Voigt6::ZERO;
        for i in 0..6 {
            for j in 0..6 {
                c.0[i][j] = 1.0 + ((i * 7 + j * 3) % 5) as f64 + if i == j { 10.0 } else { 0.0 };
                c.0[j][i] = c.0[i][j];
            }
        }
        let a = 0.7f64;
        let r = [
            [a.cos(), a.sin(), 0.0],
            [-a.sin(), a.cos(), 0.0],
            [0.0, 0.0, 1.0],
        ];
        let rt = [
            [a.cos(), -a.sin(), 0.0],
            [a.sin(), a.cos(), 0.0],
            [0.0, 0.0, 1.0],
        ];
        let back = c.rotate(r).rotate(rt);
        for i in 0..6 {
            for j in 0..6 {
                assert!((back.0[i][j] - c.0[i][j]).abs() < 1e-12);
            }
        }
    }
}
