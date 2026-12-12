//! Freely propagating, one-dimensional, laminar premixed flame: detailed
//! chemistry (`worldsim-chemistry` kinetics and thermochemistry) coupled to
//! mixture-averaged molecular transport (`worldsim_chemistry::transport`)
//! and to the low-Mach-number flow of an ideal-gas mixture.
//!
//! Steady equations in the frame of the flame (Kee, Grcar, Smooke &
//! Miller, "A Fortran program for modeling steady laminar one-dimensional
//! premixed flames", Sandia SAND85-8240 (1985), "PREMIX", eqs. 1–4; the
//! same model as Cantera's `FreeFlame`):
//!
//! ```text
//! ṁ = ρ u = const                                        (continuity)
//! ṁ dYₖ/dx + d jₖ/dx − Wₖ ω̇ₖ = 0                         (species k)
//! ṁ c_p dT/dx − d/dx(λ dT/dx) + Σₖ jₖ c_p,k dT/dx + Σₖ hₖ Wₖ ω̇ₖ = 0   (energy)
//! jₖ = −ρ (Wₖ/W̄) D_km dXₖ/dx − Yₖ Σⱼ (…)ⱼ                  (mixture-averaged,
//!                                                           zero-net-mass correction)
//! ```
//!
//! at constant pressure p, with ρ = p W̄/(RT). The mass flux ṁ is an
//! eigenvalue: pinning the temperature T_fix at one grid point fixes the
//! flame in the domain, and the laminar burning velocity is S_L = ṁ/ρ_u.
//!
//! Discretisation as in PREMIX, written in finite-volume form: the control
//! volume of point j spans the neighbouring midpoints (width Δ_c); first-
//! order upwind convective face values, diffusive fluxes at the midpoints
//! from midpoint properties, on an adaptively refined non-uniform grid.
//! With convection divided by Δ_c (PREMIX and Cantera divide by the
//! upstream interval) the species fluxes telescope, so every element is
//! conserved exactly through the flame on any grid. The algebraic system is solved by
//! damped Newton iteration with a block-tridiagonal Jacobian, falling
//! back to pseudo-transient time stepping (backward Euler) when Newton
//! does not converge (Smooke's hybrid method). Model card:
//! `docs/models/premixed-flame.md`.

use worldsim_chemistry::equilibrium::{equilibrate_hp, EquilibriumOptions};
use worldsim_chemistry::thermo::gas_constant;
use worldsim_chemistry::transport::MixtureAveraged;
use worldsim_chemistry::Mechanism;
use worldsim_integrate::linalg::{DenseMatrix, Lu};

/// Grid-refinement criteria (as Cantera's `set_refine_criteria`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refinement {
    /// Largest ratio of neighbouring interval lengths.
    pub ratio: f64,
    /// Largest change of any component between neighbours, as a fraction
    /// of its range over the domain.
    pub slope: f64,
    /// Largest change of any component's slope between neighbouring
    /// intervals, as a fraction of the range of that slope.
    pub curve: f64,
    /// Most grid points.
    pub max_points: usize,
}

impl Default for Refinement {
    fn default() -> Self {
        Self {
            ratio: 3.0,
            slope: 0.06,
            curve: 0.12,
            max_points: 1000,
        }
    }
}

/// Failure of the solver.
#[derive(Debug, Clone, PartialEq)]
pub enum FlameError {
    /// Newton and time stepping both failed.
    NoConvergence(String),
    /// The adiabatic equilibrium of the fresh mixture could not be found.
    Equilibrium(String),
}

impl std::fmt::Display for FlameError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FlameError::NoConvergence(s) => write!(f, "flame solver did not converge: {s}"),
            FlameError::Equilibrium(s) => write!(f, "equilibrium failed: {s}"),
        }
    }
}

impl std::error::Error for FlameError {}

/// Index of ṁ, T and the first mass fraction in a point's unknowns.
const M: usize = 0;
const T: usize = 1;
const Y0: usize = 2;

/// Properties of the mixture at one state.
struct Props {
    rho: f64,
    cp: f64,
    /// Species specific heats c_p,k and enthalpies hₖ, J kg⁻¹ (K⁻¹).
    cpk: Vec<f64>,
    hk: Vec<f64>,
    /// Net production rates ω̇ₖ, mol m⁻³ s⁻¹.
    wdot: Vec<f64>,
}

/// A freely propagating premixed flame.
pub struct FreeFlame<'m> {
    mech: &'m Mechanism,
    transport: MixtureAveraged,
    p: f64,
    t_in: f64,
    y_in: Vec<f64>,
    t_fix: f64,
    j_fix: usize,
    /// Grid, m.
    x: Vec<f64>,
    /// Unknowns, point-major: [ṁ, T, Y₁ … Y_K] per point.
    s: Vec<f64>,
    w: Vec<f64>,
    /// Relative and absolute tolerances (T and Y; ṁ uses relative only).
    rtol: f64,
    atol: f64,
    /// Newton iterations, Jacobian evaluations and time steps of the last
    /// solve.
    pub stats: [usize; 3],
}

impl<'m> FreeFlame<'m> {
    /// A flame of the fresh mixture (`t_in` K, `p` Pa, mole fractions
    /// `x_in`) on [0, `width`] m. The initial guess ramps T and Y from the
    /// fresh mixture to its adiabatic equilibrium over the middle fifth of
    /// the domain, on `points` uniform points.
    pub fn new(
        mech: &'m Mechanism,
        transport: MixtureAveraged,
        p: f64,
        t_in: f64,
        x_in: &[f64],
        width: f64,
        points: usize,
    ) -> Result<Self, FlameError> {
        let k = mech.n_species();
        let nv = k + 2;
        let y_in = mech.x_to_y(x_in);
        let eq = equilibrate_hp(mech, t_in, p, x_in, &EquilibriumOptions::default())
            .map_err(|e| FlameError::Equilibrium(format!("{e:?}")))?;
        let y_b = mech.x_to_y(&eq.mole_fractions);
        let t_b = eq.temperature;
        let w: Vec<f64> = mech.species.iter().map(|s| s.molar_mass).collect();
        let x: Vec<f64> = (0..points)
            .map(|j| width * j as f64 / (points - 1) as f64)
            .collect();
        let rho_in = p * mech.mean_molar_mass_y(&y_in) / (gas_constant() * t_in);
        let (a, b) = (0.4 * width, 0.6 * width);
        let mut s = vec![0.0; points * nv];
        for (j, &xj) in x.iter().enumerate() {
            let f = ((xj - a) / (b - a)).clamp(0.0, 1.0);
            let o = j * nv;
            s[o + M] = rho_in * 1.0;
            s[o + T] = t_in + f * (t_b - t_in);
            for i in 0..k {
                s[o + Y0 + i] = y_in[i] + f * (y_b[i] - y_in[i]);
            }
        }
        // Pin the temperature at the first point above a quarter of the
        // temperature rise (any interior value works if the domain is wide
        // enough).
        let t_fix = t_in + 0.25 * (t_b - t_in);
        let mut flame = Self {
            mech,
            transport,
            p,
            t_in,
            y_in,
            t_fix,
            j_fix: 0,
            x,
            s,
            w,
            rtol: 1e-9,
            atol: 1e-12,
            stats: [0; 3],
        };
        flame.locate_fix_point();
        Ok(flame)
    }

    fn nv(&self) -> usize {
        self.mech.n_species() + 2
    }

    fn npts(&self) -> usize {
        self.x.len()
    }

    /// Puts the fixed-temperature point at the first point whose
    /// temperature reaches T_fix, inserting a point there by linear
    /// interpolation if no point is within 1 K.
    fn locate_fix_point(&mut self) {
        let nv = self.nv();
        let n = self.npts();
        let tj = |s: &[f64], j: usize| s[j * nv + T];
        let j = (1..n)
            .find(|&j| tj(&self.s, j) >= self.t_fix)
            .unwrap_or(n / 2);
        let (t0, t1) = (tj(&self.s, j - 1), tj(&self.s, j));
        if (t1 - self.t_fix).abs() > 1.0 && (t0 - self.t_fix).abs() > 1.0 && t1 > t0 {
            let f = (self.t_fix - t0) / (t1 - t0);
            let xn = self.x[j - 1] + f * (self.x[j] - self.x[j - 1]);
            let new: Vec<f64> = (0..nv)
                .map(|v| {
                    self.s[(j - 1) * nv + v] + f * (self.s[j * nv + v] - self.s[(j - 1) * nv + v])
                })
                .collect();
            self.x.insert(j, xn);
            let at = j * nv;
            self.s.splice(at..at, new);
            self.j_fix = j;
        } else if (t0 - self.t_fix).abs() <= 1.0 {
            self.j_fix = j - 1;
            self.t_fix = t0;
        } else {
            self.j_fix = j;
            self.t_fix = t1;
        }
        self.j_fix = self.j_fix.clamp(1, n - 1);
    }

    fn props(&self, t: f64, y: &[f64]) -> Props {
        let mech = self.mech;
        let k = mech.n_species();
        let r = gas_constant();
        let yc: Vec<f64> = y.iter().map(|v| v.max(0.0)).collect();
        let wbar = 1.0 / yc.iter().zip(&self.w).map(|(a, b)| a / b).sum::<f64>();
        let rho = self.p * wbar / (r * t);
        let conc: Vec<f64> = (0..k).map(|i| rho * yc[i] / self.w[i]).collect();
        let mut wdot = vec![0.0; k];
        mech.net_production_rates(t, &conc, &mut wdot);
        let cpk: Vec<f64> = (0..k)
            .map(|i| mech.species[i].thermo.cp_r(t) * r / self.w[i])
            .collect();
        let hk: Vec<f64> = (0..k)
            .map(|i| mech.species[i].thermo.h_rt(t) * r * t / self.w[i])
            .collect();
        let cp = (0..k).map(|i| y[i] * cpk[i]).sum();
        Props {
            rho,
            cp,
            cpk,
            hk,
            wdot,
        }
    }

    /// Diffusive mass fluxes jₖ (kg m⁻² s⁻¹) and conductivity λ at the
    /// midpoint between points `j` and `j+1` of state `s`.
    fn midpoint_fluxes(&self, s: &[f64], j: usize) -> (Vec<f64>, f64) {
        let nv = self.nv();
        let k = self.mech.n_species();
        let (a, b) = (&s[j * nv..(j + 1) * nv], &s[(j + 1) * nv..(j + 2) * nv]);
        let tm = 0.5 * (a[T] + b[T]);
        let ym: Vec<f64> = (0..k)
            .map(|i| 0.5 * (a[Y0 + i] + b[Y0 + i]).max(0.0))
            .collect();
        let wbar_m = 1.0 / ym.iter().zip(&self.w).map(|(y, w)| y / w).sum::<f64>();
        let xm: Vec<f64> = (0..k).map(|i| ym[i] * wbar_m / self.w[i]).collect();
        let rho_m = self.p * wbar_m / (gas_constant() * tm);
        let d = self.transport.mixture_diffusion(tm, self.p, &xm);
        let lambda = self.transport.conductivity(tm, &xm);
        let mole = |st: &[f64]| -> Vec<f64> {
            let wb = 1.0 / (0..k).map(|i| st[Y0 + i].max(0.0) / self.w[i]).sum::<f64>();
            (0..k).map(|i| st[Y0 + i] * wb / self.w[i]).collect()
        };
        let (xa, xb) = (mole(a), mole(b));
        let dx = self.x[j + 1] - self.x[j];
        let mut flux: Vec<f64> = (0..k)
            .map(|i| -rho_m * self.w[i] / wbar_m * d[i] * (xb[i] - xa[i]) / dx)
            .collect();
        let sum: f64 = flux.iter().sum();
        for i in 0..k {
            flux[i] -= ym[i] * sum;
        }
        (flux, lambda)
    }

    /// Residual of state `s` into `out`; with `transient = Some((1/Δt,
    /// previous))`, the backward-Euler time-dependent form.
    fn residual(&self, s: &[f64], out: &mut [f64], transient: Option<(f64, &[f64])>) {
        let nv = self.nv();
        let k = self.mech.n_species();
        let n = self.npts();
        let mids: Vec<(Vec<f64>, f64)> = (0..n - 1).map(|j| self.midpoint_fluxes(s, j)).collect();
        for j in 0..n {
            let o = j * nv;
            let st = &s[o..o + nv];
            let r = &mut out[o..o + nv];
            // Continuity / eigenvalue.
            r[M] = if j < self.j_fix {
                st[M] - s[(j + 1) * nv + M]
            } else if j == self.j_fix {
                st[T] - self.t_fix
            } else {
                st[M] - s[(j - 1) * nv + M]
            };
            if j == 0 {
                r[T] = st[T] - self.t_in;
                let (fl, _) = &mids[0];
                for i in 0..k {
                    r[Y0 + i] = st[M] * (st[Y0 + i] - self.y_in[i]) + fl[i];
                }
                continue;
            }
            if j == n - 1 {
                let prev = &s[(j - 1) * nv..j * nv];
                r[T] = st[T] - prev[T];
                for i in 0..k {
                    r[Y0 + i] = st[Y0 + i] - prev[Y0 + i];
                }
                continue;
            }
            let pr = self.props(st[T], &st[Y0..]);
            let prev = &s[(j - 1) * nv..j * nv];
            let next = &s[(j + 1) * nv..(j + 2) * nv];
            let (dl, dr) = (self.x[j] - self.x[j - 1], self.x[j + 1] - self.x[j]);
            let dc = 0.5 * (self.x[j + 1] - self.x[j - 1]);
            let ((fl, ll), (fr, lr)) = (&mids[j - 1], &mids[j]);
            let mdot = st[M];
            let mut heat = 0.0;
            let mut jcp = 0.0;
            for i in 0..k {
                let conv = mdot * (st[Y0 + i] - prev[Y0 + i]) / dc;
                let diff = (fr[i] - fl[i]) / dc;
                let src = self.w[i] * pr.wdot[i];
                r[Y0 + i] = (conv + diff - src) / pr.rho;
                heat += pr.hk[i] * src;
                jcp += 0.5 * (fl[i] + fr[i]) * pr.cpk[i];
            }
            let dtdx = (next[T] - prev[T]) / (dl + dr);
            let cond = (lr * (next[T] - st[T]) / dr - ll * (st[T] - prev[T]) / dl) / dc;
            r[T] = (mdot * pr.cp * (st[T] - prev[T]) / dc - cond + jcp * dtdx + heat)
                / (pr.rho * pr.cp);
            if let Some((rdt, old)) = transient {
                r[T] += rdt * (st[T] - old[o + T]);
                for i in 0..k {
                    r[Y0 + i] += rdt * (st[Y0 + i] - old[o + Y0 + i]);
                }
            }
        }
    }

    /// Block-tridiagonal Jacobian by finite differences, perturbing every
    /// third point together.
    fn jacobian(&self, s: &[f64], transient: Option<(f64, &[f64])>) -> Vec<[DenseMatrix; 3]> {
        let nv = self.nv();
        let n = self.npts();
        let mut f0 = vec![0.0; s.len()];
        self.residual(s, &mut f0, transient);
        let mut blocks: Vec<[DenseMatrix; 3]> = (0..n)
            .map(|_| {
                [
                    DenseMatrix::zeros(nv),
                    DenseMatrix::zeros(nv),
                    DenseMatrix::zeros(nv),
                ]
            })
            .collect();
        let mut sp = s.to_vec();
        let mut f1 = vec![0.0; s.len()];
        for c in 0..3 {
            for v in 0..nv {
                let mut h = vec![0.0; n];
                for j in (c..n).step_by(3) {
                    let x = s[j * nv + v];
                    h[j] = 1e-7 * x.abs() + 1e-10;
                    sp[j * nv + v] = x + h[j];
                }
                self.residual(&sp, &mut f1, transient);
                for j in (c..n).step_by(3) {
                    sp[j * nv + v] = s[j * nv + v];
                    // Column v of point j affects rows of points j−1, j, j+1.
                    for (blk, row_pt) in [(2usize, j.wrapping_sub(1)), (1, j), (0, j + 1)] {
                        if row_pt >= n {
                            continue;
                        }
                        for r in 0..nv {
                            let idx = row_pt * nv + r;
                            let dv = (f1[idx] - f0[idx]) / h[j];
                            // blocks[row][0] = ∂/∂(point row−1), [1] diag, [2] ∂/∂(row+1).
                            blocks[row_pt][blk].set(r, v, dv);
                        }
                    }
                }
            }
        }
        blocks
    }

    /// Solves J Δ = −F with block-tridiagonal Thomas elimination.
    fn solve_linear(blocks: &[[DenseMatrix; 3]], f: &[f64], nv: usize) -> Option<Vec<f64>> {
        let n = blocks.len();
        let mut g: Vec<DenseMatrix> = Vec::with_capacity(n);
        let mut gv: Vec<Vec<f64>> = Vec::with_capacity(n);
        for j in 0..n {
            let mut b = blocks[j][1].clone();
            let mut d: Vec<f64> = f[j * nv..(j + 1) * nv].iter().map(|v| -v).collect();
            if j > 0 {
                let a = &blocks[j][0];
                // B' = B − A G_{j−1}; d' = d − A g_{j−1}.
                for r in 0..nv {
                    for c in 0..nv {
                        let mut acc = 0.0;
                        for q in 0..nv {
                            acc += a.get(r, q) * g[j - 1].get(q, c);
                        }
                        b.set(r, c, b.get(r, c) - acc);
                    }
                    let acc: f64 = (0..nv).map(|q| a.get(r, q) * gv[j - 1][q]).sum();
                    d[r] -= acc;
                }
            }
            let lu = Lu::factor(b).ok()?;
            let mut gm = DenseMatrix::zeros(nv);
            if j + 1 < n {
                let cmat = &blocks[j][2];
                let mut col = vec![0.0; nv];
                for c in 0..nv {
                    for r in 0..nv {
                        col[r] = cmat.get(r, c);
                    }
                    lu.solve_in_place(&mut col);
                    for r in 0..nv {
                        gm.set(r, c, col[r]);
                    }
                }
            }
            lu.solve_in_place(&mut d);
            g.push(gm);
            gv.push(d);
        }
        let mut x = vec![0.0; n * nv];
        for j in (0..n).rev() {
            for r in 0..nv {
                let mut v = gv[j][r];
                if j + 1 < n {
                    for c in 0..nv {
                        v -= g[j].get(r, c) * x[(j + 1) * nv + c];
                    }
                }
                x[j * nv + r] = v;
            }
        }
        if x.iter().all(|v| v.is_finite()) {
            Some(x)
        } else {
            None
        }
    }

    /// Weighted RMS norm of a step (error weights rtol |s| + atol, with
    /// ṁ and T on relative weights).
    fn norm(&self, s: &[f64], dx: &[f64]) -> f64 {
        let nv = self.nv();
        let mut acc = 0.0;
        for (i, (&v, &d)) in s.iter().zip(dx).enumerate() {
            let a = match i % nv {
                M => 1e-9 * v.abs(),
                T => 1e-9 * v.abs(),
                _ => self.atol,
            };
            let w = self.rtol * v.abs() + a + 1e-300;
            acc += (d / w).powi(2);
        }
        (acc / s.len() as f64).sqrt()
    }

    /// Largest α ≤ 1 keeping mass fractions above −10⁻³ and T in (0, 6000).
    fn bound_step(&self, s: &[f64], dx: &[f64]) -> f64 {
        let nv = self.nv();
        let mut alpha: f64 = 1.0;
        for (i, (&v, &d)) in s.iter().zip(dx).enumerate() {
            let (lo, hi) = match i % nv {
                M => (0.0, f64::INFINITY),
                T => (200.0, 6000.0),
                _ => (-1e-3, 1.1),
            };
            let nv_ = v + d;
            if nv_ < lo && d < 0.0 {
                alpha = alpha.min(((lo - v) / d).max(0.0) * 0.99);
            }
            if nv_ > hi && d > 0.0 {
                alpha = alpha.min(((hi - v) / d).max(0.0) * 0.99);
            }
        }
        alpha
    }

    /// Damped Newton on the (steady or transient) residual. Returns true on
    /// convergence (weighted step norm < 1).
    fn newton(&mut self, transient: Option<(f64, Vec<f64>)>, max_iter: usize) -> bool {
        let tr = transient.as_ref().map(|(r, o)| (*r, o.as_slice()));
        let mut s = self.s.clone();
        let mut f = vec![0.0; s.len()];
        let mut jac = self.jacobian(&s, tr);
        self.stats[1] += 1;
        let mut age = 0;
        for _ in 0..max_iter {
            self.stats[0] += 1;
            self.residual(&s, &mut f, tr);
            let Some(dx) = Self::solve_linear(&jac, &f, self.nv()) else {
                return false;
            };
            let n0 = self.norm(&s, &dx);
            if n0 < 1.0 {
                for (a, b) in s.iter_mut().zip(&dx) {
                    *a += b;
                }
                self.s = s;
                return true;
            }
            // Damping: accept α if the next undamped step is smaller.
            let mut alpha = self.bound_step(&s, &dx);
            let mut accepted = false;
            for _ in 0..8 {
                let trial: Vec<f64> = s.iter().zip(&dx).map(|(a, b)| a + alpha * b).collect();
                let mut ft = vec![0.0; s.len()];
                self.residual(&trial, &mut ft, tr);
                if let Some(dx1) = Self::solve_linear(&jac, &ft, self.nv()) {
                    let n1 = self.norm(&trial, &dx1);
                    if n1 < n0 || n1 < 1.0 {
                        s = trial;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            age += 1;
            if !accepted || age > 3 {
                if !accepted && age == 1 {
                    return false;
                }
                jac = self.jacobian(&s, tr);
                self.stats[1] += 1;
                age = 0;
            }
        }
        false
    }

    /// Hybrid steady solve: Newton, falling back to `steps` backward-Euler
    /// pseudo-time steps starting at `dt` (s) and growing ×2 on success.
    fn solve_steady(&mut self) -> Result<(), FlameError> {
        let mut dt = 1e-6;
        for _attempt in 0..60 {
            if self.newton(None, 30) {
                return Ok(());
            }
            // Time steps.
            let mut ok_steps = 0;
            while ok_steps < 10 {
                let old = self.s.clone();
                if self.newton(Some((1.0 / dt, old.clone())), 8) {
                    self.stats[2] += 1;
                    ok_steps += 1;
                    if ok_steps % 2 == 0 {
                        dt = (dt * 2.0).min(1e-2);
                    }
                } else {
                    self.s = old;
                    dt *= 0.25;
                    if dt < 1e-14 {
                        return Err(FlameError::NoConvergence("time step underflow".into()));
                    }
                }
            }
        }
        Err(FlameError::NoConvergence("too many attempts".into()))
    }

    /// Adds points where the solution violates `crit`; returns how many.
    fn refine(&mut self, crit: &Refinement) -> usize {
        let nv = self.nv();
        let n = self.npts();
        let mut insert = vec![false; n - 1];
        for v in T..nv {
            let col: Vec<f64> = (0..n).map(|j| self.s[j * nv + v]).collect();
            let (mn, mx) = col
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &c| {
                    (a.min(c), b.max(c))
                });
            let range = mx - mn;
            // Components that barely vary are not refined on (Cantera's
            // prune threshold is similar).
            let scale = if v == T { mx.abs() } else { 1.0 };
            if range < 1e-3 * scale.max(1e-10) && v != T {
                continue;
            }
            if range <= 0.0 {
                continue;
            }
            for j in 0..n - 1 {
                if (col[j + 1] - col[j]).abs() > crit.slope * range {
                    insert[j] = true;
                }
            }
            let slopes: Vec<f64> = (0..n - 1)
                .map(|j| (col[j + 1] - col[j]) / (self.x[j + 1] - self.x[j]))
                .collect();
            let (smn, smx) = slopes
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &c| {
                    (a.min(c), b.max(c))
                });
            let srange = smx - smn;
            if srange > 0.0 {
                for j in 0..n - 2 {
                    if (slopes[j + 1] - slopes[j]).abs() > crit.curve * srange {
                        insert[j] = true;
                        insert[j + 1] = true;
                    }
                }
            }
        }
        for j in 1..n - 1 {
            let (a, b) = (self.x[j] - self.x[j - 1], self.x[j + 1] - self.x[j]);
            if a / b > crit.ratio {
                insert[j - 1] = true;
            }
            if b / a > crit.ratio {
                insert[j] = true;
            }
        }
        let added = insert.iter().filter(|&&b| b).count();
        if added == 0 || n + added > crit.max_points {
            return 0;
        }
        let mut x = Vec::with_capacity(n + added);
        let mut s = Vec::with_capacity((n + added) * nv);
        for j in 0..n {
            x.push(self.x[j]);
            s.extend_from_slice(&self.s[j * nv..(j + 1) * nv]);
            if j < n - 1 && insert[j] {
                x.push(0.5 * (self.x[j] + self.x[j + 1]));
                for v in 0..nv {
                    s.push(0.5 * (self.s[j * nv + v] + self.s[(j + 1) * nv + v]));
                }
            }
        }
        // Keep the fixed-temperature point.
        let tf = self.t_fix;
        self.x = x;
        self.s = s;
        self.j_fix = (0..self.x.len())
            .find(|&j| (self.s[j * nv + T] - tf).abs() < 1e-9 * tf)
            .expect("fixed point kept");
        added
    }

    /// Solves on the current grid, then refines and re-solves until the
    /// grid satisfies `crit`.
    pub fn solve(&mut self, crit: &Refinement) -> Result<(), FlameError> {
        self.stats = [0; 3];
        loop {
            self.solve_steady()?;
            if self.refine(crit) == 0 {
                return Ok(());
            }
        }
    }

    /// Laminar burning velocity S_L = ṁ/ρ_u, m s⁻¹.
    pub fn burning_velocity(&self) -> f64 {
        let rho_u = self.p * self.mech.mean_molar_mass_y(&self.y_in) / (gas_constant() * self.t_in);
        self.s[M] / rho_u
    }

    /// Grid, m.
    pub fn grid(&self) -> &[f64] {
        &self.x
    }

    /// Temperature profile, K.
    pub fn temperature(&self) -> Vec<f64> {
        let nv = self.nv();
        (0..self.npts()).map(|j| self.s[j * nv + T]).collect()
    }

    /// Mass fractions at point `j`.
    pub fn mass_fractions(&self, j: usize) -> &[f64] {
        let nv = self.nv();
        &self.s[j * nv + Y0..(j + 1) * nv]
    }

    /// Mass flux ṁ, kg m⁻² s⁻¹.
    pub fn mass_flux(&self) -> f64 {
        self.s[M]
    }

    /// Fresh-mixture state: temperature (K) and mass fractions.
    pub fn inlet(&self) -> (f64, &[f64]) {
        (self.t_in, &self.y_in)
    }

    /// Total (convective + diffusive) flux of every element (mol m⁻² s⁻¹)
    /// and of enthalpy (W m⁻²) through the midpoint between `j` and
    /// `j + 1`. Both are constant through a steady flame; the element
    /// fluxes are conserved exactly by the discretisation (finite-volume
    /// upwind convection telescopes and reactions conserve atoms), the
    /// enthalpy flux to the truncation error of the non-conservative
    /// energy equation.
    pub fn conserved_fluxes(&self, j: usize) -> (Vec<f64>, f64) {
        let nv = self.nv();
        let k = self.mech.n_species();
        let (flux, lambda) = self.midpoint_fluxes(&self.s, j);
        let (a, b) = (
            &self.s[j * nv..(j + 1) * nv],
            &self.s[(j + 1) * nv..(j + 2) * nv],
        );
        let tm = 0.5 * (a[T] + b[T]);
        // Convective flux with the upwind value, as in the discrete
        // species equations: then Σ over a cell telescopes exactly.
        let ym: Vec<f64> = a[Y0..].to_vec();
        let mdot = a[M];
        let em = self.mech.element_matrix();
        let elements = em
            .iter()
            .map(|row| {
                (0..k)
                    .map(|i| row[i] * (mdot * ym[i] + flux[i]) / self.w[i])
                    .sum()
            })
            .collect();
        let r = gas_constant();
        let h: f64 = (0..k)
            .map(|i| {
                let hk = self.mech.species[i].thermo.h_rt(tm) * r * tm / self.w[i];
                hk * (mdot * ym[i] + flux[i])
            })
            .sum::<f64>()
            - lambda * (b[T] - a[T]) / (self.x[j + 1] - self.x[j]);
        (elements, h)
    }
}
