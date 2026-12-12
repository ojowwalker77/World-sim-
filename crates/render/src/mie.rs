//! Mie scattering by homogeneous spheres.
//!
//! The algorithm of Bohren & Huffman, *Absorption and Scattering of Light
//! by Small Particles*, Wiley (1983), Appendix A (BHMIE): Riccati–Bessel
//! functions by upward recurrence, the logarithmic derivative D_n(mx) by
//! downward recurrence started 100 orders above max(n_stop, |m x|) (the
//! customary +15 leaves errors of a few 1e-6 in Q_sca for absorbing
//! spheres at x ≈ 150), series truncated after n_stop = x + 4 x^{1/3} + 2
//! terms (Wiscombe, Appl. Opt. 19, 1505 (1980)).

use num_complex::Complex64;

/// Scattering by one sphere.
#[derive(Debug, Clone)]
pub struct MieResult {
    /// Extinction efficiency Q_ext.
    pub q_ext: f64,
    /// Scattering efficiency Q_sca.
    pub q_sca: f64,
    /// Asymmetry parameter g = ⟨cos Θ⟩.
    pub g: f64,
    /// ½(|S₁|² + |S₂|²) at each requested cos Θ.
    pub intensity: Vec<f64>,
}

/// Mie scattering of a sphere with size parameter `x` = 2π r / λ and
/// relative refractive index `m` = n + i k (k ≥ 0), with the unpolarised
/// scattered intensity at the cosines `mu` of the scattering angle.
pub fn mie(x: f64, m: Complex64, mu: &[f64]) -> MieResult {
    assert!(x > 0.0 && m.im >= 0.0);
    let nstop = (x + 4.0 * x.cbrt() + 2.0).ceil() as usize;
    let y = m * x;
    let nmx = (nstop as f64).max(y.norm()).ceil() as usize + 100;
    // D_n(y) by downward recurrence from D_nmx = 0.
    let mut d = vec![Complex64::new(0.0, 0.0); nmx + 1];
    for n in (1..=nmx).rev() {
        let en = Complex64::new(n as f64, 0.0) / y;
        d[n - 1] = en - 1.0 / (d[n] + en);
    }
    let (mut psi0, mut psi1) = (x.cos(), x.sin());
    let (mut chi0, mut chi1) = (-x.sin(), x.cos());
    let mut xi1 = Complex64::new(psi1, -chi1);
    let mut q_sca = 0.0;
    let mut q_ext = 0.0;
    let mut g_sum = 0.0;
    let (mut an1, mut bn1) = (Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0));
    let k = mu.len();
    let mut pi0 = vec![0.0; k];
    let mut pi1 = vec![1.0; k];
    let mut s1 = vec![Complex64::new(0.0, 0.0); k];
    let mut s2 = vec![Complex64::new(0.0, 0.0); k];
    for n in 1..=nstop {
        let nf = n as f64;
        let psi = (2.0 * nf - 1.0) / x * psi1 - psi0;
        let chi = (2.0 * nf - 1.0) / x * chi1 - chi0;
        let xi = Complex64::new(psi, -chi);
        let da = d[n] / m + nf / x;
        let db = d[n] * m + nf / x;
        let an = (da * psi - psi1) / (da * xi - xi1);
        let bn = (db * psi - psi1) / (db * xi - xi1);
        let w = 2.0 * nf + 1.0;
        q_sca += w * (an.norm_sqr() + bn.norm_sqr());
        q_ext += w * (an.re + bn.re);
        g_sum += w / (nf * (nf + 1.0)) * (an * bn.conj()).re;
        if n > 1 {
            g_sum += (nf - 1.0) * (nf + 1.0) / nf * (an1 * an.conj() + bn1 * bn.conj()).re;
        }
        let fn_ = w / (nf * (nf + 1.0));
        for j in 0..k {
            let p = pi1[j];
            let t = nf * mu[j] * p - (nf + 1.0) * pi0[j];
            s1[j] += fn_ * (an * p + bn * t);
            s2[j] += fn_ * (an * t + bn * p);
            let next = ((2.0 * nf + 1.0) * mu[j] * p - (nf + 1.0) * pi0[j]) / nf;
            pi0[j] = p;
            pi1[j] = next;
        }
        psi0 = psi1;
        psi1 = psi;
        chi0 = chi1;
        chi1 = chi;
        xi1 = Complex64::new(psi1, -chi1);
        an1 = an;
        bn1 = bn;
    }
    let x2 = x * x;
    let q_sca = 2.0 / x2 * q_sca;
    MieResult {
        q_ext: 2.0 / x2 * q_ext,
        q_sca,
        g: 4.0 / (x2 * q_sca) * g_sum,
        intensity: (0..k)
            .map(|j| 0.5 * (s1[j].norm_sqr() + s2[j].norm_sqr()))
            .collect(),
    }
}
