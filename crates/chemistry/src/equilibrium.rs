//! Chemical equilibrium of an ideal-gas mixture by minimisation of the
//! Gibbs energy.
//!
//! Method: S. Gordon & B. J. McBride, *Computer Program for Calculation of
//! Complex Chemical Equilibrium Compositions and Applications. I. Analysis*,
//! NASA Reference Publication 1311 (1994) — the method of NASA CEA. At
//! fixed T and p the Gibbs energy G = Σⱼ nⱼ μⱼ, with
//! μⱼ/RT = G°ⱼ/RT + ln(nⱼ/n) + ln(p/p°), is minimised subject to the element
//! balances Σⱼ aᵢⱼ nⱼ = bᵢ°. The Lagrange conditions μⱼ = Σᵢ aᵢⱼ λᵢ (λᵢ the
//! element potentials) are solved by Newton's method in the variables
//! ln nⱼ, ln n and πᵢ = λᵢ/RT, reduced to the (elements + 1) linear system
//! of RP-1311 eqs. (2.24) and (2.26):
//!
//! ```text
//! Σᵢ (Σⱼ aₖⱼ aᵢⱼ nⱼ) πᵢ + bₖ Δln n = bₖ° − bₖ + Σⱼ aₖⱼ nⱼ μⱼ/RT
//! Σᵢ bᵢ πᵢ + (Σⱼ nⱼ − n) Δln n      = n − Σⱼ nⱼ + Σⱼ nⱼ μⱼ/RT
//! Δln nⱼ = −μⱼ/RT + Σᵢ aᵢⱼ πᵢ + Δln n
//! ```
//!
//! with the step limiter of RP-1311 eqs. (3.1)–(3.2). Because the problem
//! is convex in the ideal-gas case, the converged point is the unique
//! global minimum. Fixed enthalpy and pressure (adiabatic, isobaric
//! combustion) is solved by an outer safeguarded Newton iteration on T.

use crate::mechanism::Mechanism;
use crate::thermo::gas_constant;
use std::fmt;
use worldsim_integrate::linalg::{DenseMatrix, Lu};

/// Why an equilibrium calculation failed.
#[derive(Debug, Clone, PartialEq)]
pub enum EquilibriumError {
    /// The Newton iteration did not converge.
    NoConvergence {
        /// Iterations performed.
        iterations: usize,
    },
    /// The Newton matrix was singular.
    Singular,
    /// The temperature lies outside the thermodynamic data range of a
    /// species present in the system.
    OutsideDataRange {
        /// Species name.
        species: String,
        /// Temperature, K.
        temperature: f64,
    },
    /// The initial composition contains no atoms.
    Empty,
}

impl fmt::Display for EquilibriumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for EquilibriumError {}

/// An equilibrium state.
#[derive(Debug, Clone, PartialEq)]
pub struct Equilibrium {
    /// Temperature, K.
    pub temperature: f64,
    /// Pressure, Pa.
    pub pressure: f64,
    /// Mole fractions of every species of the mechanism (0 for species
    /// containing an element absent from the system).
    pub mole_fractions: Vec<f64>,
    /// Moles of mixture per mole of the initial mixture.
    pub moles_per_initial_mole: f64,
    /// Element potentials λᵢ (J mol⁻¹), one per mechanism element; NaN for
    /// elements absent from the system. At equilibrium μⱼ = Σᵢ aᵢⱼ λᵢ.
    pub element_potentials: Vec<f64>,
    /// Newton iterations of the (last) T–p solve.
    pub iterations: usize,
}

/// Convergence settings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EquilibriumOptions {
    /// Largest Newton iteration count of one T–p solve.
    pub max_iterations: usize,
    /// Converged when nⱼ|Δln nⱼ|/Σn ≤ tol for all j, n|Δln n|/Σn ≤ tol and
    /// the element balances hold to tol relative to the largest bᵢ°
    /// (RP-1311 §3.3 uses 0.5·10⁻⁵; the default here is far tighter).
    pub tolerance: f64,
    /// Additionally, |Δln nⱼ| ≤ this for every species with mole fraction
    /// above 10⁻²⁵, so trace species are converged in relative terms.
    /// When the element–species matrix is nearly rank-deficient (e.g. a
    /// stoichiometric H₂/O₂ mixture at 1000 K, where H and O are almost
    /// only in H₂O) the element potentials, and so the trace amounts, are
    /// determined only to ~10⁻⁸ relative in double precision.
    pub trace_tolerance: f64,
    /// Relative tolerance on T for the fixed-enthalpy problem.
    pub temperature_tolerance: f64,
}

impl Default for EquilibriumOptions {
    fn default() -> Self {
        Self {
            max_iterations: 500,
            tolerance: 1e-13,
            trace_tolerance: 1e-7,
            temperature_tolerance: 1e-12,
        }
    }
}

/// ln(10⁻⁸), RP-1311 eq. (3.1) threshold for trace species.
const LN_TRACE: f64 = -18.420_680_743_952_367;
/// ln(10⁻⁴), RP-1311 eq. (3.2).
const LN_1E4: f64 = 9.210_340_371_976_184;

struct System<'a> {
    mech: &'a Mechanism,
    /// Active elements (indices into mech.elements).
    els: Vec<usize>,
    /// Active species (indices into mech.species).
    sps: Vec<usize>,
    /// a[i][j] for active element i, active species j.
    a: Vec<Vec<f64>>,
    /// b°ᵢ for active elements (mol per mole of initial mixture).
    b0: Vec<f64>,
}

impl<'a> System<'a> {
    fn new(mech: &'a Mechanism, x0: &[f64]) -> Result<Self, EquilibriumError> {
        assert_eq!(x0.len(), mech.n_species());
        let full = mech.element_matrix();
        let b_all: Vec<f64> = full
            .iter()
            .map(|row| row.iter().zip(x0).map(|(a, x)| a * x).sum())
            .collect();
        let els: Vec<usize> = (0..mech.elements.len())
            .filter(|&i| b_all[i] > 0.0)
            .collect();
        if els.is_empty() {
            return Err(EquilibriumError::Empty);
        }
        let sps: Vec<usize> = (0..mech.n_species())
            .filter(|&j| {
                let c = &mech.species[j].composition;
                !c.is_empty() && c.iter().all(|&(i, _)| b_all[i] > 0.0)
            })
            .collect();
        let a = els
            .iter()
            .map(|&i| sps.iter().map(|&j| full[i][j]).collect())
            .collect();
        let b0 = els.iter().map(|&i| b_all[i]).collect();
        Ok(Self {
            mech,
            els,
            sps,
            a,
            b0,
        })
    }

    fn check_range(&self, t: f64) -> Result<(), EquilibriumError> {
        for &j in &self.sps {
            let s = &self.mech.species[j];
            if s.thermo.check_range(t).is_err() {
                return Err(EquilibriumError::OutsideDataRange {
                    species: s.name.clone(),
                    temperature: t,
                });
            }
        }
        Ok(())
    }

    /// Temperature interval where every active species has data.
    fn range(&self) -> (f64, f64) {
        self.sps
            .iter()
            .fold((0.0f64, f64::INFINITY), |(lo, hi), &j| {
                let th = &self.mech.species[j].thermo;
                (lo.max(th.t_min), hi.min(th.t_max))
            })
    }

    /// Newton iteration at fixed T, p from `ln_n` (ln nⱼ of active species,
    /// and ln n last). Returns iterations and the πᵢ.
    fn solve_tp(
        &self,
        t: f64,
        p: f64,
        ln_n: &mut [f64],
        opts: &EquilibriumOptions,
    ) -> Result<(usize, Vec<f64>), EquilibriumError> {
        let ns = self.sps.len();
        let ne = self.els.len();
        let g: Vec<f64> = self
            .sps
            .iter()
            .map(|&j| self.mech.species[j].thermo.g_rt(t))
            .collect();
        let ln_p = (p / self.mech.reference_pressure).ln();
        let bmax = self.b0.iter().fold(0.0f64, |m, b| m.max(*b));
        let mut mu = vec![0.0; ns];
        let mut nj = vec![0.0; ns];
        let mut dln = vec![0.0; ns];
        for iter in 1..=opts.max_iterations {
            let ln_tot = ln_n[ns];
            let n_tot = ln_tot.exp();
            for j in 0..ns {
                nj[j] = ln_n[j].exp();
                mu[j] = g[j] + ln_n[j] - ln_tot + ln_p;
            }
            let sum_n: f64 = nj.iter().sum();
            let b: Vec<f64> = (0..ne)
                .map(|i| (0..ns).map(|j| self.a[i][j] * nj[j]).sum())
                .collect();

            let mut m = DenseMatrix::zeros(ne + 1);
            let mut rhs = vec![0.0; ne + 1];
            for k in 0..ne {
                for i in 0..ne {
                    let v: f64 = (0..ns).map(|j| self.a[k][j] * self.a[i][j] * nj[j]).sum();
                    m.set(k, i, v);
                }
                m.set(k, ne, b[k]);
                m.set(ne, k, b[k]);
                rhs[k] =
                    self.b0[k] - b[k] + (0..ns).map(|j| self.a[k][j] * nj[j] * mu[j]).sum::<f64>();
            }
            m.set(ne, ne, sum_n - n_tot);
            rhs[ne] = n_tot - sum_n + (0..ns).map(|j| nj[j] * mu[j]).sum::<f64>();
            let lu = Lu::factor(m).map_err(|_| EquilibriumError::Singular)?;
            lu.solve_in_place(&mut rhs);
            let pi = &rhs[..ne];
            let dln_n = rhs[ne];
            for j in 0..ns {
                dln[j] = -mu[j] + (0..ne).map(|i| self.a[i][j] * pi[i]).sum::<f64>() + dln_n;
            }

            // Convergence (tested on the full Newton correction).
            let tol = opts.tolerance;
            let converged = (0..ns).all(|j| nj[j] * dln[j].abs() <= tol * sum_n)
                && n_tot * dln_n.abs() <= tol * sum_n
                && (0..ne).all(|i| (self.b0[i] - b[i]).abs() <= tol * bmax)
                && (0..ns)
                    .all(|j| ln_n[j] - ln_tot < -57.5 || dln[j].abs() <= opts.trace_tolerance);
            if converged {
                return Ok((iter, pi.to_vec()));
            }

            // Step limiter, RP-1311 eqs. (3.1)–(3.2).
            let mut big = 5.0 * dln_n.abs();
            let mut lambda2 = f64::INFINITY;
            for j in 0..ns {
                let ln_x = ln_n[j] - ln_tot;
                if ln_x > LN_TRACE {
                    if dln[j] > 0.0 {
                        big = big.max(dln[j]);
                    }
                } else if dln[j] >= 0.0 {
                    let den = dln[j] - dln_n;
                    if den != 0.0 {
                        lambda2 = lambda2.min(((-ln_x - LN_1E4) / den).abs());
                    }
                }
            }
            let lambda1 = if big > 0.0 { 2.0 / big } else { f64::INFINITY };
            let lambda = 1.0f64.min(lambda1).min(lambda2);
            for j in 0..ns {
                ln_n[j] += lambda * dln[j];
            }
            ln_n[ns] += lambda * dln_n;
        }
        Err(EquilibriumError::NoConvergence {
            iterations: opts.max_iterations,
        })
    }

    fn initial_guess(&self) -> Vec<f64> {
        // RP-1311 §3.4: equal amounts of every species, n = 0.1 per kg; here
        // per mole of initial mixture, so n = 1.
        let ns = self.sps.len();
        let mut v = vec![(1.0 / ns as f64).ln(); ns + 1];
        v[ns] = 0.0;
        v
    }

    fn result(&self, t: f64, p: f64, ln_n: &[f64], pi: &[f64], iterations: usize) -> Equilibrium {
        let ns = self.sps.len();
        let total: f64 = ln_n[..ns].iter().map(|v| v.exp()).sum();
        let mut x = vec![0.0; self.mech.n_species()];
        for (j, &k) in self.sps.iter().enumerate() {
            x[k] = ln_n[j].exp() / total;
        }
        let rt = gas_constant() * t;
        let mut lam = vec![f64::NAN; self.mech.elements.len()];
        for (i, &e) in self.els.iter().enumerate() {
            lam[e] = pi[i] * rt;
        }
        Equilibrium {
            temperature: t,
            pressure: p,
            mole_fractions: x,
            moles_per_initial_mole: total,
            element_potentials: lam,
            iterations,
        }
    }

    /// Enthalpy (J per mole of initial mixture) of the state ln_n at T.
    fn enthalpy(&self, t: f64, ln_n: &[f64]) -> f64 {
        let rt = gas_constant() * t;
        self.sps
            .iter()
            .enumerate()
            .map(|(j, &k)| ln_n[j].exp() * self.mech.species[k].thermo.h_rt(t) * rt)
            .sum()
    }
}

/// Equilibrium composition at fixed temperature T (K) and pressure p (Pa),
/// starting from mole fractions `x0` (which fix the element amounts).
pub fn equilibrate_tp(
    mech: &Mechanism,
    t: f64,
    p: f64,
    x0: &[f64],
    opts: &EquilibriumOptions,
) -> Result<Equilibrium, EquilibriumError> {
    let sys = System::new(mech, x0)?;
    sys.check_range(t)?;
    let mut ln_n = sys.initial_guess();
    let (it, pi) = sys.solve_tp(t, p, &mut ln_n, opts)?;
    Ok(sys.result(t, p, &ln_n, &pi, it))
}

/// Equilibrium at fixed pressure p (Pa) and enthalpy equal to that of the
/// initial mixture `x0` at temperature `t0` (K): the adiabatic, isobaric
/// end state (e.g. the adiabatic flame temperature and composition).
pub fn equilibrate_hp(
    mech: &Mechanism,
    t0: f64,
    p: f64,
    x0: &[f64],
    opts: &EquilibriumOptions,
) -> Result<Equilibrium, EquilibriumError> {
    let sys = System::new(mech, x0)?;
    let h0 = mech.enthalpy_mole(t0, x0);
    let (t_lo_data, t_hi_data) = sys.range();
    let mut ln_n = sys.initial_guess();
    // Bracket [lo, hi] with H(lo) < H0 < H(hi); H(T) increases with T
    // (c_p > 0), so Newton is safeguarded by bisection.
    let (mut lo, mut hi) = (t_lo_data, t_hi_data);
    let mut t = 2000.0f64.clamp(t_lo_data, t_hi_data);
    for _ in 0..200 {
        sys.solve_tp(t, p, &mut ln_n, opts)?;
        let f = sys.enthalpy(t, &ln_n) - h0;
        if f > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        // Equilibrium heat capacity by a forward difference, warm-started.
        let dt = 1e-6 * t;
        let mut ln_n2 = ln_n.clone();
        sys.solve_tp(t + dt, p, &mut ln_n2, opts)?;
        let dfdt = (sys.enthalpy(t + dt, &ln_n2) - h0 - f) / dt;
        let mut t_new = t - f / dfdt;
        if !(t_new > lo && t_new < hi) || !t_new.is_finite() {
            t_new = 0.5 * (lo + hi);
        }
        let done = (t_new - t).abs() <= opts.temperature_tolerance * t;
        t = t_new;
        if done {
            sys.check_range(t)?;
            let (it, pi) = sys.solve_tp(t, p, &mut ln_n, opts)?;
            return Ok(sys.result(t, p, &ln_n, &pi, it));
        }
        if hi - lo <= opts.temperature_tolerance * t {
            // The bracket collapsed onto a data-range limit: the solution
            // lies outside the range (H₀ unreachable within it).
            let outside = if t - t_lo_data < t_hi_data - t {
                t_lo_data - 1.0
            } else {
                t_hi_data + 1.0
            };
            sys.check_range(outside)?;
            break;
        }
    }
    Err(EquilibriumError::NoConvergence { iterations: 200 })
}
