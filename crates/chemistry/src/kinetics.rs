//! Elementary gas-phase reaction kinetics: law of mass action with
//! modified-Arrhenius, third-body and falloff rate coefficients, and reverse
//! rates from detailed balance.
//!
//! For reaction i, Σ ν′ᵢₖ Aₖ ⇌ Σ ν″ᵢₖ Aₖ, the rate of progress is (law of
//! mass action, Guldberg & Waage 1864; CHEMKIN-II manual eqs. (49)–(56))
//!
//! ```text
//! qᵢ = k_f,ᵢ Πₖ Cₖ^ν′ᵢₖ − k_r,ᵢ Πₖ Cₖ^ν″ᵢₖ
//! k_r,ᵢ = k_f,ᵢ / K_c,ᵢ
//! K_c,ᵢ = exp(−Δᵢ G°/RT) · (p°/RT)^Δνᵢ
//! ```
//!
//! and the molar production rate of species k is ω̇ₖ = Σᵢ (ν″ᵢₖ − ν′ᵢₖ) qᵢ.
//! Concentrations Cₖ are in mol m⁻³, rates in mol m⁻³ s⁻¹, T in K.
//! K_c follows from the standard Gibbs energies of the species (thermo
//! module), so the kinetics and the equilibrium solver share one
//! thermodynamic model and kinetics relaxes to the Gibbs minimum.

use crate::mechanism::{Mechanism, RateLaw};
use crate::thermo::gas_constant;

fn power(c: f64, nu: f64) -> f64 {
    if nu == 1.0 {
        c
    } else if nu.fract() == 0.0 {
        c.powi(nu as i32)
    } else {
        c.powf(nu)
    }
}

/// Rate coefficients at one temperature and composition.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RateCoefficients {
    /// Forward rate coefficients k_f, SI units of each reaction's order,
    /// including the third-body concentration factor [M] for +M reactions
    /// and the falloff factor for (+M) reactions.
    pub forward: Vec<f64>,
    /// Reverse rate coefficients k_r (0 for irreversible reactions).
    pub reverse: Vec<f64>,
    /// Equilibrium constants in concentration units, K_c (NaN for
    /// irreversible reactions with no reverse defined).
    pub equilibrium: Vec<f64>,
}

impl Mechanism {
    /// G°ₖ/(RT) of every species at T (K).
    pub fn g_rt(&self, t: f64) -> Vec<f64> {
        self.species.iter().map(|s| s.thermo.g_rt(t)).collect()
    }

    /// Equilibrium constants K_c of every reaction at T (K), in
    /// (mol m⁻³)^Δν.
    pub fn equilibrium_constants(&self, t: f64) -> Vec<f64> {
        let g = self.g_rt(t);
        let c0 = self.reference_pressure / (gas_constant() * t);
        self.reactions
            .iter()
            .map(|r| {
                let dg: f64 = r.products.iter().map(|&(k, n)| n * g[k]).sum::<f64>()
                    - r.reactants.iter().map(|&(k, n)| n * g[k]).sum::<f64>();
                (-dg).exp() * c0.powf(r.delta_nu())
            })
            .collect()
    }

    /// Forward and reverse rate coefficients at T (K) and concentrations
    /// `conc` (mol m⁻³).
    pub fn rate_coefficients(&self, t: f64, conc: &[f64]) -> RateCoefficients {
        assert_eq!(conc.len(), self.species.len());
        let r_gas = gas_constant();
        let kc = self.equilibrium_constants(t);
        let mut out = RateCoefficients {
            forward: Vec::with_capacity(self.reactions.len()),
            reverse: Vec::with_capacity(self.reactions.len()),
            equilibrium: kc,
        };
        for (i, r) in self.reactions.iter().enumerate() {
            let (kf, m) = match &r.rate {
                RateLaw::Elementary(k) => (k.eval(t, r_gas), 1.0),
                RateLaw::ThreeBody { k, collider } => {
                    let m = collider.concentration(conc);
                    (k.eval(t, r_gas) * m, m)
                }
                RateLaw::Falloff {
                    high,
                    low,
                    troe,
                    collider,
                } => {
                    let m = collider.concentration(conc);
                    let kinf = high.eval(t, r_gas);
                    let k0 = low.eval(t, r_gas);
                    let pr = k0 * m / kinf;
                    let f = troe.map_or(1.0, |tr| tr.factor(t, pr));
                    (kinf * pr / (1.0 + pr) * f, 1.0)
                }
            };
            let kr = if !r.reversible {
                out.equilibrium[i] = f64::NAN;
                0.0
            } else if let Some(rev) = &r.reverse {
                rev.eval(t, r_gas) * m
            } else {
                kf / out.equilibrium[i]
            };
            out.forward.push(kf);
            out.reverse.push(kr);
        }
        out
    }

    /// Forward, reverse and net rates of progress (mol m⁻³ s⁻¹) at T (K)
    /// and concentrations `conc` (mol m⁻³).
    pub fn rates_of_progress(&self, t: f64, conc: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let k = self.rate_coefficients(t, conc);
        let mut qf = Vec::with_capacity(self.reactions.len());
        let mut qr = Vec::with_capacity(self.reactions.len());
        let mut q = Vec::with_capacity(self.reactions.len());
        for (i, r) in self.reactions.iter().enumerate() {
            let f = r
                .reactants
                .iter()
                .fold(k.forward[i], |acc, &(s, n)| acc * power(conc[s], n));
            let b = if k.reverse[i] == 0.0 {
                0.0
            } else {
                r.products
                    .iter()
                    .fold(k.reverse[i], |acc, &(s, n)| acc * power(conc[s], n))
            };
            qf.push(f);
            qr.push(b);
            q.push(f - b);
        }
        (qf, qr, q)
    }

    /// Net molar production rates ω̇ₖ (mol m⁻³ s⁻¹), written into `wdot`.
    pub fn net_production_rates(&self, t: f64, conc: &[f64], wdot: &mut [f64]) {
        let (_, _, q) = self.rates_of_progress(t, conc);
        wdot.iter_mut().for_each(|w| *w = 0.0);
        for (r, qi) in self.reactions.iter().zip(q) {
            for &(k, n) in &r.reactants {
                wdot[k] -= n * qi;
            }
            for &(k, n) in &r.products {
                wdot[k] += n * qi;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::Mechanism;

    #[test]
    fn production_conserves_elements() {
        // Σₖ aᵢₖ ω̇ₖ = 0 for every element, whatever the state, because
        // every reaction is balanced.
        let m = Mechanism::gri30();
        let conc: Vec<f64> = (0..m.n_species()).map(|k| 0.1 + 0.01 * k as f64).collect();
        let mut w = vec![0.0; m.n_species()];
        m.net_production_rates(1500.0, &conc, &mut w);
        let a = m.element_matrix();
        let scale = w.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        for row in a {
            let s: f64 = row.iter().zip(&w).map(|(a, w)| a * w).sum();
            assert!(s.abs() < 1e-12 * scale, "{s} vs scale {scale}");
        }
    }
}
