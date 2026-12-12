//! The spectrum of sunlight at the top of the atmosphere: the TSIS-1
//! Hybrid Solar Reference Spectrum.
//!
//! The TSIS-1 HSRS (Coddington et al., Geophys. Res. Lett. 48,
//! e2020GL091709 (2021), doi:10.1029/2020GL091709) is the solar irradiance
//! reference adopted for climate work: TSIS-1 SIM and CSIM measurements
//! during the solar minimum between cycles 24 and 25 (December 2019),
//! normalised to them and given high-resolution structure from solar line
//! data, with uncertainties of 0.3 % between 460 and 2365 nm and 1.3 %
//! outside. Version 2 with its extension to the full spectrum, 115 nm to
//! 200 µm (Coddington et al., Earth Space Sci. 10, e2022EA002637 (2023),
//! doi:10.1029/2022EA002637), is vendored here in its 1-nm binned form
//! (LASP LISIRD `tsis1_hsrs_binned_fs`) by `tools/radiation/gen_hsrs.py`.
//!
//! Each value is the mean spectral irradiance over a 1-nm wavelength bin,
//! at the mean Earth–Sun distance (1 au). Band integrals here treat the
//! irradiance as constant within each bin, so they are exact for the data
//! and add up to the total for any partition of the spectrum, in
//! wavelength or in wavenumber.
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::sync::OnceLock;

/// A solar spectrum on uniform wavelength bins.
#[derive(Debug, Clone)]
pub struct SolarSpectrum {
    /// Lower edge of the first bin, m.
    lambda0: f64,
    /// Bin width, m.
    dlambda: f64,
    /// Mean spectral irradiance per bin, W m⁻² m⁻¹.
    irradiance: Vec<f64>,
    /// Its standard uncertainty, W m⁻² m⁻¹.
    uncertainty: Vec<f64>,
    /// Cumulative irradiance at bin edges, W m⁻² (len + 1).
    cumulative: Vec<f64>,
}

const HSRS: &str = include_str!("../data/tsis1_hsrs_fs_1nm.txt");

/// The TSIS-1 HSRS, full spectrum, 1-nm bins.
pub fn tsis1_hsrs() -> &'static SolarSpectrum {
    static S: OnceLock<SolarSpectrum> = OnceLock::new();
    S.get_or_init(|| SolarSpectrum::parse(HSRS).expect("vendored HSRS is valid"))
}

impl SolarSpectrum {
    /// Parses rows "centre_nm irradiance_W_m-2_nm-1 uncertainty" with
    /// uniform 1-nm spacing ('#' starts a comment).
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut centres = Vec::new();
        let mut irradiance = Vec::new();
        let mut uncertainty = Vec::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let f: Vec<f64> = line
                .split_whitespace()
                .map(|s| s.parse::<f64>())
                .collect::<Result<_, _>>()
                .map_err(|e| format!("line {}: {e}", i + 1))?;
            if f.len() != 3 {
                return Err(format!("line {}: expected 3 columns", i + 1));
            }
            centres.push(f[0] * 1e-9);
            irradiance.push(f[1] * 1e9);
            uncertainty.push(f[2] * 1e9);
        }
        if centres.len() < 2 {
            return Err("too few bins".into());
        }
        let dlambda = centres[1] - centres[0];
        if centres
            .windows(2)
            .any(|w| ((w[1] - w[0]) - dlambda).abs() > 1e-6 * dlambda)
        {
            return Err("bins are not uniform".into());
        }
        let mut cumulative = Vec::with_capacity(irradiance.len() + 1);
        let mut sum = 0.0;
        cumulative.push(0.0);
        for e in &irradiance {
            sum += e * dlambda;
            cumulative.push(sum);
        }
        Ok(Self {
            lambda0: centres[0] - 0.5 * dlambda,
            dlambda,
            irradiance,
            uncertainty,
            cumulative,
        })
    }

    /// Number of bins.
    pub fn len(&self) -> usize {
        self.irradiance.len()
    }

    /// True if there are no bins.
    pub fn is_empty(&self) -> bool {
        self.irradiance.is_empty()
    }

    /// Wavelength range covered, m.
    pub fn range(&self) -> (f64, f64) {
        (
            self.lambda0,
            self.lambda0 + self.dlambda * self.len() as f64,
        )
    }

    /// Bin `i`: (lower edge m, upper edge m, mean spectral irradiance
    /// W m⁻² m⁻¹, its uncertainty W m⁻² m⁻¹).
    pub fn bin(&self, i: usize) -> (f64, f64, f64, f64) {
        let lo = self.lambda0 + self.dlambda * i as f64;
        (
            lo,
            lo + self.dlambda,
            self.irradiance[i],
            self.uncertainty[i],
        )
    }

    /// Total irradiance, W m⁻².
    pub fn total(&self) -> f64 {
        *self.cumulative.last().unwrap()
    }

    /// Irradiance from the short-wave end up to wavelength `lambda` (m),
    /// W m⁻².
    fn cumulative_at(&self, lambda: f64) -> f64 {
        let (lo, hi) = self.range();
        if lambda <= lo {
            return 0.0;
        }
        if lambda >= hi {
            return self.total();
        }
        let s = (lambda - self.lambda0) / self.dlambda;
        let i = (s.floor() as usize).min(self.len() - 1);
        self.cumulative[i]
            + self.irradiance[i] * (lambda - (self.lambda0 + self.dlambda * i as f64))
    }

    /// Irradiance between wavelengths `l1` < `l2` (m), W m⁻².
    pub fn band_wavelength(&self, l1: f64, l2: f64) -> f64 {
        assert!(l2 >= l1);
        self.cumulative_at(l2) - self.cumulative_at(l1)
    }

    /// Irradiance between wavenumbers `nu1` < `nu2` (m⁻¹), W m⁻².
    pub fn band_wavenumber(&self, nu1: f64, nu2: f64) -> f64 {
        assert!(nu2 >= nu1 && nu1 >= 0.0);
        let l_hi = if nu1 > 0.0 { 1.0 / nu1 } else { f64::INFINITY };
        self.band_wavelength(1.0 / nu2, l_hi)
    }

    /// Mean spectral irradiance at wavelength `lambda` (m), W m⁻² m⁻¹
    /// (zero outside the range).
    pub fn per_wavelength(&self, lambda: f64) -> f64 {
        let (lo, hi) = self.range();
        if !(lo..hi).contains(&lambda) {
            return 0.0;
        }
        self.irradiance
            [(((lambda - self.lambda0) / self.dlambda).floor() as usize).min(self.len() - 1)]
    }

    /// Spectral irradiance per unit wavenumber at `nu` (m⁻¹), W m⁻² m:
    /// E_ν = E_λ λ².
    pub fn per_wavenumber(&self, nu: f64) -> f64 {
        let lambda = 1.0 / nu;
        self.per_wavelength(lambda) * lambda * lambda
    }
}
