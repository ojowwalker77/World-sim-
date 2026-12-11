//! Reduced Helmholtz free energy and its derivatives.
//!
//! A multiparameter fundamental equation of state gives the specific
//! Helmholtz free energy f(T, ρ) as a dimensionless function
//!
//! ```text
//! f(T, ρ) / (R T) = φ(δ, τ) = φ°(δ, τ) + φʳ(δ, τ),   δ = ρ/ρ_r,  τ = T_r/T
//! ```
//!
//! where φ° is the ideal-gas part, φʳ the residual part and (T_r, ρ_r) the
//! reducing point (for IAPWS-95 the critical point). Every equilibrium
//! property follows from φ and its first and second derivatives (Wagner &
//! Pruß 2002, Table 3; Span, *Multiparameter Equations of State*, Springer
//! 2000, ch. 3). The term shapes below are the ones used by IAPWS-95 and by
//! most modern reference equations (Span–Wagner CO₂, GERG-2008 pure
//! components, ...), so new fluids only add coefficient tables.
//!
//! This module is a numerical kernel: δ and τ are dimensionless and nothing
//! here carries units.

/// φ and its partial derivatives at one (δ, τ).
///
/// Subscripts follow the IAPWS notation: `d` = ∂/∂δ, `t` = ∂/∂τ.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Derivs {
    /// φ
    pub phi: f64,
    /// ∂φ/∂δ
    pub d: f64,
    /// ∂²φ/∂δ²
    pub dd: f64,
    /// ∂φ/∂τ
    pub t: f64,
    /// ∂²φ/∂τ²
    pub tt: f64,
    /// ∂²φ/∂δ∂τ
    pub dt: f64,
}

impl core::ops::AddAssign for Derivs {
    fn add_assign(&mut self, o: Self) {
        self.phi += o.phi;
        self.d += o.d;
        self.dd += o.dd;
        self.t += o.t;
        self.tt += o.tt;
        self.dt += o.dt;
    }
}

/// Ideal-gas part φ°(δ, τ).
///
/// ```text
/// φ° = ln δ + a₁ + a₂ τ + a₃ ln τ + Σᵢ nᵢ ln(1 − exp(−γᵢ τ))
/// ```
///
/// The logarithmic and Planck–Einstein terms come from integrating the
/// ideal-gas isobaric heat capacity c_p°(T)/R = 1 + a₃ + Σ nᵢ (γᵢτ)² e^{γᵢτ} /
/// (e^{γᵢτ} − 1)², i.e. translational + rotational modes plus harmonic
/// vibrational modes of characteristic temperature γᵢ T_r.
#[derive(Debug, Clone, Copy)]
pub struct IdealPart {
    /// Constant a₁ (fixes the zero of entropy).
    pub a1: f64,
    /// Coefficient a₂ of τ (fixes the zero of internal energy).
    pub a2: f64,
    /// Coefficient a₃ of ln τ.
    pub a3: f64,
    /// Planck–Einstein terms (nᵢ, γᵢ).
    pub planck_einstein: &'static [(f64, f64)],
}

impl IdealPart {
    /// φ° and derivatives. Requires δ > 0, τ > 0.
    pub fn eval(&self, delta: f64, tau: f64) -> Derivs {
        let mut phi = delta.ln() + self.a1 + self.a2 * tau + self.a3 * tau.ln();
        let mut t = self.a2 + self.a3 / tau;
        let mut tt = -self.a3 / (tau * tau);
        for &(n, g) in self.planck_einstein {
            // e = exp(−γτ); written with exp_m1 / ln_1p for accuracy when γτ is small.
            let e = (-g * tau).exp();
            let one_minus_e = -(-g * tau).exp_m1();
            phi += n * (-e).ln_1p();
            t += n * g * e / one_minus_e;
            tt -= n * g * g * e / (one_minus_e * one_minus_e);
        }
        Derivs {
            phi,
            d: 1.0 / delta,
            dd: -1.0 / (delta * delta),
            t,
            tt,
            dt: 0.0,
        }
    }
}

/// One term of the residual part φʳ(δ, τ).
#[derive(Debug, Clone, Copy)]
pub enum ResidualTerm {
    /// n δᵈ τᵗ, times exp(−δˡ) when l > 0.
    Power {
        /// Coefficient n.
        n: f64,
        /// Density exponent d.
        d: i32,
        /// Temperature exponent t.
        t: f64,
        /// Exponent l of the exponential density factor (0: none).
        l: i32,
    },
    /// n δᵈ τᵗ exp(−α(δ − ε)² − β(τ − γ)²).
    Gaussian {
        /// Coefficient n.
        n: f64,
        /// Density exponent d.
        d: i32,
        /// Temperature exponent t.
        t: f64,
        /// α
        alpha: f64,
        /// β
        beta: f64,
        /// γ
        gamma: f64,
        /// ε
        epsilon: f64,
    },
    /// Non-analytic critical term n Δᵇ δ ψ (Wagner & Pruß 2002, eq. 6.5),
    /// with θ = (1 − τ) + A((δ−1)²)^{1/(2β)}, Δ = θ² + B((δ−1)²)ᵃ,
    /// ψ = exp(−C(δ−1)² − D(τ−1)²).
    NonAnalytic {
        /// Coefficient n.
        n: f64,
        /// a
        a: f64,
        /// b
        b: f64,
        /// B
        big_b: f64,
        /// C
        big_c: f64,
        /// D
        big_d: f64,
        /// A
        big_a: f64,
        /// β
        beta: f64,
    },
}

impl ResidualTerm {
    /// The term and its derivatives. Requires δ > 0, τ > 0.
    ///
    /// For the non-analytic term, Δᵇ⁻¹ diverges at the critical point itself
    /// (δ = τ = 1), where c_v and related properties of real water also
    /// diverge; there the result is not finite.
    pub fn eval(&self, delta: f64, tau: f64) -> Derivs {
        match *self {
            ResidualTerm::Power { n, d, t, l } => {
                let base = n * delta.powi(d) * tau.powf(t);
                let (phi, a, b) = if l == 0 {
                    // φ_δ = φ d/δ, φ_δδ = φ d(d−1)/δ²
                    (base, d as f64, 0.0)
                } else {
                    let dl = delta.powi(l);
                    let lf = l as f64;
                    // φ_δ = φ (d − l δˡ)/δ,
                    // φ_δδ = φ [(d − l δˡ)(d − 1 − l δˡ) − l² δˡ]/δ²
                    (base * (-dl).exp(), d as f64 - lf * dl, lf * lf * dl)
                };
                let pd = phi * a / delta;
                let pdd = phi * (a * (a - 1.0) - b) / (delta * delta);
                Derivs {
                    phi,
                    d: pd,
                    dd: pdd,
                    t: phi * t / tau,
                    tt: phi * t * (t - 1.0) / (tau * tau),
                    dt: pd * t / tau,
                }
            }
            ResidualTerm::Gaussian {
                n,
                d,
                t,
                alpha,
                beta,
                gamma,
                epsilon,
            } => {
                let de = delta - epsilon;
                let tg = tau - gamma;
                let phi =
                    n * delta.powi(d) * tau.powf(t) * (-alpha * de * de - beta * tg * tg).exp();
                let fd = d as f64 / delta - 2.0 * alpha * de;
                let ft = t / tau - 2.0 * beta * tg;
                Derivs {
                    phi,
                    d: phi * fd,
                    dd: phi * (fd * fd - d as f64 / (delta * delta) - 2.0 * alpha),
                    t: phi * ft,
                    tt: phi * (ft * ft - t / (tau * tau) - 2.0 * beta),
                    dt: phi * fd * ft,
                }
            }
            ResidualTerm::NonAnalytic {
                n,
                a,
                b,
                big_b,
                big_c,
                big_d,
                big_a,
                beta,
            } => {
                let dm = delta - 1.0;
                let tm = tau - 1.0;
                let x = dm * dm; // (δ−1)²
                let e = 1.0 / (2.0 * beta);
                // x^(e−1) and x^(a−1): exponents are positive for IAPWS-95
                // (0.667, 2.5), so these are finite at δ = 1.
                let x_e1 = x.powf(e - 1.0);
                let x_a1 = x.powf(a - 1.0);
                let theta = -tm + big_a * x * x_e1;
                let big_delta = theta * theta + big_b * x * x_a1;
                let psi = (-big_c * x - big_d * tm * tm).exp();

                // ∂Δ/∂δ = (δ−1)·G with G finite at δ = 1 (the release writes
                // G as (∂Δ/∂δ)/(δ−1), which is 0/0 there).
                let g = big_a * theta * (2.0 / beta) * x_e1 + 2.0 * big_b * a * x_a1;
                let d_delta = dm * g;
                let dd_delta = g
                    + 4.0 * big_b * a * (a - 1.0) * x_a1
                    + 2.0 * big_a * big_a / (beta * beta) * x * x_e1 * x_e1
                    + big_a * theta * (4.0 / beta) * (e - 1.0) * x_e1;

                let db1 = big_delta.powf(b - 1.0);
                let db2 = big_delta.powf(b - 2.0);
                let db = big_delta * db1; // Δᵇ
                let db_d = b * db1 * d_delta;
                let db_dd = b * (db1 * dd_delta + (b - 1.0) * db2 * d_delta * d_delta);
                let db_t = -2.0 * theta * b * db1;
                let db_tt = 2.0 * b * db1 + 4.0 * theta * theta * b * (b - 1.0) * db2;
                let db_dt = -big_a * b * (2.0 / beta) * db1 * dm * x_e1
                    - 2.0 * theta * b * (b - 1.0) * db2 * d_delta;

                let psi_d = -2.0 * big_c * dm * psi;
                let psi_dd = (2.0 * big_c * x - 1.0) * 2.0 * big_c * psi;
                let psi_t = -2.0 * big_d * tm * psi;
                let psi_tt = (2.0 * big_d * tm * tm - 1.0) * 2.0 * big_d * psi;
                let psi_dt = 4.0 * big_c * big_d * dm * tm * psi;

                Derivs {
                    phi: n * db * delta * psi,
                    d: n * (db * (psi + delta * psi_d) + db_d * delta * psi),
                    dd: n
                        * (db * (2.0 * psi_d + delta * psi_dd)
                            + 2.0 * db_d * (psi + delta * psi_d)
                            + db_dd * delta * psi),
                    t: n * delta * (db_t * psi + db * psi_t),
                    tt: n * delta * (db_tt * psi + 2.0 * db_t * psi_t + db * psi_tt),
                    dt: n
                        * (db * (psi_t + delta * psi_dt)
                            + delta * db_d * psi_t
                            + db_t * (psi + delta * psi_d)
                            + db_dt * delta * psi),
                }
            }
        }
    }

    /// lim_{δ→0} ∂φ/∂δ of this term, as a function of τ. Gives the second
    /// virial coefficient: B(T) = (1/ρ_r) Σ lim_{δ→0} ∂φʳ/∂δ.
    pub fn d_at_zero_density(&self, tau: f64) -> f64 {
        match *self {
            ResidualTerm::Power { n, d, t, .. } => {
                if d == 1 {
                    n * tau.powf(t)
                } else {
                    0.0
                }
            }
            ResidualTerm::Gaussian {
                n,
                d,
                t,
                alpha,
                beta,
                gamma,
                epsilon,
            } => {
                if d == 1 {
                    let tg = tau - gamma;
                    n * tau.powf(t) * (-alpha * epsilon * epsilon - beta * tg * tg).exp()
                } else {
                    0.0
                }
            }
            ResidualTerm::NonAnalytic {
                n,
                b,
                big_b,
                big_c,
                big_d,
                big_a,
                ..
            } => {
                // φ_δ = n[Δᵇ(ψ + δψ_δ) + δ(Δᵇ)_δ ψ] → n Δᵇ ψ at δ = 0.
                let tm = tau - 1.0;
                let theta = -tm + big_a;
                let big_delta = theta * theta + big_b;
                n * big_delta.powf(b) * (-big_c - big_d * tm * tm).exp()
            }
        }
    }
}

/// φʳ and derivatives: the sum of all terms.
pub fn residual(terms: &[ResidualTerm], delta: f64, tau: f64) -> Derivs {
    let mut acc = Derivs::default();
    for term in terms {
        acc += term.eval(delta, tau);
    }
    acc
}
