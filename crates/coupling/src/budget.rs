//! Conservation bookkeeping for coupled runs.
//!
//! A coupled system conserves a quantity Q (energy, mass, momentum) when
//! the change of its total inventory equals what crossed the system's
//! outer boundary:
//!
//! ```text
//! Σᵢ Qᵢ(t) − Σᵢ Qᵢ(0) = ∫₀ᵗ (outer inflow) dt
//! ```
//!
//! Exchanges between participants must cancel exactly in this sum. A
//! [`Budget`] records the initial inventory and every outer inflow, and
//! reports the imbalance of a later inventory, so a test (or a running
//! simulation's monitor) can check that the coupling neither creates nor
//! destroys Q.

/// Ledger for one conserved quantity, in the quantity's SI unit (J, kg,
/// kg m s⁻¹, or per unit area for 1-D problems).
#[derive(Debug, Clone, PartialEq)]
pub struct Budget {
    name: &'static str,
    initial: f64,
    external: f64,
    /// Kahan compensation for the external sum.
    comp: f64,
}

impl Budget {
    /// Starts a ledger with the system's initial inventory.
    pub fn new(name: &'static str, initial_inventory: f64) -> Self {
        Self {
            name,
            initial: initial_inventory,
            external: 0.0,
            comp: 0.0,
        }
    }

    /// Records `amount` entering the system through its outer boundary
    /// (negative when leaving). Summed with Kahan compensation so that
    /// millions of small inflows do not lose digits.
    pub fn add_external(&mut self, amount: f64) {
        let y = amount - self.comp;
        let t = self.external + y;
        self.comp = (t - self.external) - y;
        self.external = t;
    }

    /// Total recorded outer inflow.
    pub fn external(&self) -> f64 {
        self.external
    }

    /// Initial inventory.
    pub fn initial(&self) -> f64 {
        self.initial
    }

    /// inventory − (initial + outer inflow): zero for a conservative run.
    pub fn imbalance(&self, inventory: f64) -> f64 {
        inventory - self.initial - self.external
    }

    /// Imbalance relative to the initial inventory's magnitude.
    pub fn relative_imbalance(&self, inventory: f64) -> f64 {
        self.imbalance(inventory) / self.initial.abs().max(f64::MIN_POSITIVE)
    }

    /// Name of the quantity.
    pub fn name(&self) -> &'static str {
        self.name
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_inflow() {
        let mut b = Budget::new("energy", 100.0);
        for _ in 0..1_000_000 {
            b.add_external(1e-6);
        }
        assert!((b.external() - 1.0).abs() < 1e-12);
        assert!(b.imbalance(101.0).abs() < 1e-12);
    }
}
