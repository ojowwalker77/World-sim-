//! Bracketed root finding shared by the state and phase solvers.

use crate::fluid::ThermoError;

/// Root of f on [lo, hi], where f(lo) and f(hi) have opposite signs.
///
/// `f` returns the value and, where it is cheap and exact, the derivative.
/// Newton steps are taken when a derivative is given and the step stays
/// inside the bracket; otherwise false position (Illinois variant), with a
/// bisection every third non-Newton step so the bracket always shrinks.
/// Converges when the bracket or the step is below `rel_tol` of |x|.
pub(crate) fn bracketed<F>(
    f: F,
    lo: f64,
    hi: f64,
    rel_tol: f64,
    what: &'static str,
) -> Result<f64, ThermoError>
where
    F: FnMut(f64) -> Result<(f64, Option<f64>), ThermoError>,
{
    bracketed_from(f, lo, hi, 0.5 * (lo + hi), rel_tol, what)
}

/// [`bracketed`] starting from the guess `x0` (used when it lies strictly
/// inside the bracket; otherwise the midpoint).
pub(crate) fn bracketed_from<F>(
    mut f: F,
    mut lo: f64,
    mut hi: f64,
    x0: f64,
    rel_tol: f64,
    what: &'static str,
) -> Result<f64, ThermoError>
where
    F: FnMut(f64) -> Result<(f64, Option<f64>), ThermoError>,
{
    let (mut flo, _) = f(lo)?;
    let (mut fhi, _) = f(hi)?;
    if flo == 0.0 {
        return Ok(lo);
    }
    if fhi == 0.0 {
        return Ok(hi);
    }
    if flo.signum() == fhi.signum() {
        return Err(ThermoError::NoConvergence(what));
    }
    let mut x = if x0 > lo && x0 < hi {
        x0
    } else {
        0.5 * (lo + hi)
    };
    let mut slow = 0;
    for _ in 0..300 {
        let (fx, dfx) = f(x)?;
        if fx == 0.0 {
            return Ok(x);
        }
        if fx.signum() == flo.signum() {
            lo = x;
            flo = fx;
            fhi *= 0.5; // Illinois: halve the retained end's weight
        } else {
            hi = x;
            fhi = fx;
            flo *= 0.5;
        }
        let newton = dfx.map(|d| x - fx / d).filter(|n| *n > lo && *n < hi);
        let next = match newton {
            Some(n) => {
                slow = 0;
                n
            }
            None => {
                slow += 1;
                let fp = lo - flo * (hi - lo) / (fhi - flo);
                if slow % 3 == 0 || !(fp > lo && fp < hi) {
                    0.5 * (lo + hi)
                } else {
                    fp
                }
            }
        };
        let scale = x.abs().max(f64::MIN_POSITIVE);
        if (next - x).abs() <= rel_tol * scale || (hi - lo) <= rel_tol * scale {
            return Ok(next);
        }
        x = next;
    }
    Err(ThermoError::NoConvergence(what))
}
