//! Exact solution of the Riemann problem for the 1-D Euler equations of a
//! calorically perfect ideal gas.
//!
//! Algorithm: Toro, *Riemann Solvers and Numerical Methods for Fluid
//! Dynamics*, 3rd ed., Springer (2009), ch. 4 (pressure function eqs.
//! 4.6–4.8, Newton iteration §4.3.2, sampling §4.5). The solution is
//! self-similar in ξ = (x − x₀)/t.
//!
//! Used as the reference for shock-tube verification (Sod 1978) and as a
//! building block for tests of the approximate solvers.

/// One side of a Riemann problem: density (kg m⁻³), normal velocity
/// (m s⁻¹) and pressure (Pa).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Side {
    /// Density, kg m⁻³.
    pub rho: f64,
    /// Velocity, m s⁻¹.
    pub u: f64,
    /// Pressure, Pa.
    pub p: f64,
}

/// The exact solution of one Riemann problem.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExactRiemann {
    gamma: f64,
    left: Side,
    right: Side,
    cl: f64,
    cr: f64,
    /// Pressure in the star region, Pa.
    pub p_star: f64,
    /// Velocity of the contact (star region), m s⁻¹.
    pub u_star: f64,
    /// Density left of the contact, kg m⁻³.
    pub rho_star_left: f64,
    /// Density right of the contact, kg m⁻³.
    pub rho_star_right: f64,
}

/// Error when the data generate a vacuum: Δu ≥ 2(c_L + c_R)/(γ − 1)
/// (pressure positivity condition, Toro 2009 eq. 4.40).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VacuumGenerated;

impl ExactRiemann {
    /// Solves the Riemann problem to a relative pressure change of 1e-14.
    pub fn solve(gamma: f64, left: Side, right: Side) -> Result<Self, VacuumGenerated> {
        assert!(gamma > 1.0);
        assert!(left.rho > 0.0 && left.p > 0.0 && right.rho > 0.0 && right.p > 0.0);
        let cl = (gamma * left.p / left.rho).sqrt();
        let cr = (gamma * right.p / right.rho).sqrt();
        let du = right.u - left.u;
        if 2.0 * (cl + cr) / (gamma - 1.0) <= du {
            return Err(VacuumGenerated);
        }
        let f = |p: f64, s: &Side, c: f64| -> (f64, f64) {
            if p > s.p {
                // Shock branch (Toro eq. 4.21).
                let a = 2.0 / ((gamma + 1.0) * s.rho);
                let b = (gamma - 1.0) / (gamma + 1.0) * s.p;
                let q = (a / (p + b)).sqrt();
                ((p - s.p) * q, q * (1.0 - 0.5 * (p - s.p) / (b + p)))
            } else {
                // Rarefaction branch (Toro eq. 4.26).
                let pr = p / s.p;
                let ex = (gamma - 1.0) / (2.0 * gamma);
                (
                    2.0 * c / (gamma - 1.0) * (pr.powf(ex) - 1.0),
                    1.0 / (s.rho * c) * pr.powf(-(gamma + 1.0) / (2.0 * gamma)),
                )
            }
        };
        // Initial guess: two-rarefaction approximation (Toro eq. 4.46), which is
        // exact when both waves are rarefactions and always positive.
        let ex = (gamma - 1.0) / (2.0 * gamma);
        let mut p = ((cl + cr - 0.5 * (gamma - 1.0) * du)
            / (cl / left.p.powf(ex) + cr / right.p.powf(ex)))
        .powf(1.0 / ex);
        let mut converged = false;
        for _ in 0..100 {
            let (fl, dfl) = f(p, &left, cl);
            let (fr, dfr) = f(p, &right, cr);
            let mut pn = p - (fl + fr + du) / (dfl + dfr);
            if pn <= 0.0 {
                pn = 0.5 * p;
            }
            let change = 2.0 * (pn - p).abs() / (pn + p);
            p = pn;
            if change < 1e-14 {
                converged = true;
                break;
            }
        }
        assert!(converged, "exact Riemann solver did not converge");
        let (fl, _) = f(p, &left, cl);
        let (fr, _) = f(p, &right, cr);
        let u_star = 0.5 * (left.u + right.u) + 0.5 * (fr - fl);
        let g = (gamma - 1.0) / (gamma + 1.0);
        let star_rho = |s: &Side| -> f64 {
            if p > s.p {
                // Rankine–Hugoniot (Toro eq. 4.50).
                let r = p / s.p;
                s.rho * (r + g) / (g * r + 1.0)
            } else {
                // Isentropic (Toro eq. 4.53).
                s.rho * (p / s.p).powf(1.0 / gamma)
            }
        };
        Ok(Self {
            gamma,
            left,
            right,
            cl,
            cr,
            p_star: p,
            u_star,
            rho_star_left: star_rho(&left),
            rho_star_right: star_rho(&right),
        })
    }

    /// Speed of the left shock, if the left wave is a shock (Toro eq. 4.52).
    pub fn left_shock_speed(&self) -> Option<f64> {
        let (g, s) = (self.gamma, &self.left);
        (self.p_star > s.p).then(|| {
            s.u - self.cl
                * ((g + 1.0) / (2.0 * g) * self.p_star / s.p + (g - 1.0) / (2.0 * g)).sqrt()
        })
    }

    /// Speed of the right shock, if the right wave is a shock (Toro eq. 4.59).
    pub fn right_shock_speed(&self) -> Option<f64> {
        let (g, s) = (self.gamma, &self.right);
        (self.p_star > s.p).then(|| {
            s.u + self.cr
                * ((g + 1.0) / (2.0 * g) * self.p_star / s.p + (g - 1.0) / (2.0 * g)).sqrt()
        })
    }

    /// Solution (ρ, u, p) at similarity coordinate ξ = (x − x₀)/t, m s⁻¹.
    pub fn sample(&self, xi: f64) -> Side {
        let g = self.gamma;
        if xi <= self.u_star {
            let s = &self.left;
            let c = self.cl;
            if self.p_star > s.p {
                if xi <= self.left_shock_speed().unwrap_or(f64::NAN) {
                    *s
                } else {
                    Side {
                        rho: self.rho_star_left,
                        u: self.u_star,
                        p: self.p_star,
                    }
                }
            } else {
                let head = s.u - c;
                let c_star = c * (self.p_star / s.p).powf((g - 1.0) / (2.0 * g));
                let tail = self.u_star - c_star;
                if xi <= head {
                    *s
                } else if xi >= tail {
                    Side {
                        rho: self.rho_star_left,
                        u: self.u_star,
                        p: self.p_star,
                    }
                } else {
                    // Inside the left fan (Toro eq. 4.56).
                    let k = 2.0 / (g + 1.0) + (g - 1.0) / ((g + 1.0) * c) * (s.u - xi);
                    Side {
                        rho: s.rho * k.powf(2.0 / (g - 1.0)),
                        u: 2.0 / (g + 1.0) * (c + 0.5 * (g - 1.0) * s.u + xi),
                        p: s.p * k.powf(2.0 * g / (g - 1.0)),
                    }
                }
            }
        } else {
            let s = &self.right;
            let c = self.cr;
            if self.p_star > s.p {
                if xi >= self.right_shock_speed().unwrap_or(f64::NAN) {
                    *s
                } else {
                    Side {
                        rho: self.rho_star_right,
                        u: self.u_star,
                        p: self.p_star,
                    }
                }
            } else {
                let head = s.u + c;
                let c_star = c * (self.p_star / s.p).powf((g - 1.0) / (2.0 * g));
                let tail = self.u_star + c_star;
                if xi >= head {
                    *s
                } else if xi <= tail {
                    Side {
                        rho: self.rho_star_right,
                        u: self.u_star,
                        p: self.p_star,
                    }
                } else {
                    // Inside the right fan (Toro eq. 4.63).
                    let k = 2.0 / (g + 1.0) - (g - 1.0) / ((g + 1.0) * c) * (s.u - xi);
                    Side {
                        rho: s.rho * k.powf(2.0 / (g - 1.0)),
                        u: 2.0 / (g + 1.0) * (-c + 0.5 * (g - 1.0) * s.u + xi),
                        p: s.p * k.powf(2.0 * g / (g - 1.0)),
                    }
                }
            }
        }
    }
}
