//! Spectra, the CIE 1931 observer and the sRGB display encoding.
//!
//! The renderer is spectral: light is carried at individual wavelengths
//! between [`LAMBDA_MIN`] and [`LAMBDA_MAX`] (nm) and converted to CIE XYZ
//! tristimulus values with the CIE 1931 2° colour-matching functions
//! (CIE 018:2019, ISO/CIE 11664-1:2019, vendored in
//! `data/cie1931_2deg_5nm.txt`). XYZ goes to the display through the sRGB
//! standard (IEC 61966-2-1:1999).
//!
//! The range stops at 720 nm because the measured pure-water absorption
//! (Pope & Fry 1997) ends at 727.5 nm; the CIE ȳ beyond 720 nm holds
//! 0.03 % of ∫ȳ dλ, so the luminance lost is negligible.

use std::sync::OnceLock;

/// Shortest wavelength carried, nm.
pub const LAMBDA_MIN: f64 = 380.0;
/// Longest wavelength carried, nm.
pub const LAMBDA_MAX: f64 = 720.0;

/// Maximum luminous efficacy of photopic vision, lm W⁻¹ (SI definition of
/// the candela, K_cd = 683 lm W⁻¹ at 540 THz).
pub const K_M: f64 = worldsim_constants::si::K_CD;

/// A spectrum tabulated on a uniform wavelength grid (nm), linearly
/// interpolated and held constant beyond its ends.
#[derive(Debug, Clone, PartialEq)]
pub struct Tabulated {
    lambda0: f64,
    step: f64,
    values: Vec<f64>,
}

impl Tabulated {
    /// Spectrum with `values[i]` at `lambda0 + i * step` nm.
    pub fn new(lambda0: f64, step: f64, values: Vec<f64>) -> Self {
        assert!(step > 0.0 && !values.is_empty());
        Self {
            lambda0,
            step,
            values,
        }
    }

    /// The same value at every wavelength.
    pub fn constant(v: f64) -> Self {
        Self::new(LAMBDA_MIN, LAMBDA_MAX - LAMBDA_MIN, vec![v, v])
    }

    /// Samples `f(λ)` on the renderer's range every `step` nm.
    pub fn sample(step: f64, f: impl Fn(f64) -> f64) -> Self {
        let n = ((LAMBDA_MAX - LAMBDA_MIN) / step).round() as usize + 1;
        Self::new(
            LAMBDA_MIN,
            step,
            (0..n).map(|i| f(LAMBDA_MIN + step * i as f64)).collect(),
        )
    }

    /// Value at wavelength `lambda` (nm).
    pub fn at(&self, lambda: f64) -> f64 {
        let s = (lambda - self.lambda0) / self.step;
        if s <= 0.0 {
            return self.values[0];
        }
        let last = self.values.len() - 1;
        if s >= last as f64 {
            return self.values[last];
        }
        let i = s.floor() as usize;
        let f = s - i as f64;
        self.values[i] * (1.0 - f) + self.values[i + 1] * f
    }
}

/// The CIE 1931 2° colour-matching functions x̄, ȳ, z̄.
#[derive(Debug, Clone)]
pub struct Observer {
    /// x̄(λ).
    pub x: Tabulated,
    /// ȳ(λ), the photopic luminous efficiency V(λ).
    pub y: Tabulated,
    /// z̄(λ).
    pub z: Tabulated,
}

const CIE1931: &str = include_str!("../data/cie1931_2deg_5nm.txt");

/// The vendored CIE 1931 2° observer (360–830 nm, 5 nm).
pub fn cie1931() -> &'static Observer {
    static O: OnceLock<Observer> = OnceLock::new();
    O.get_or_init(|| {
        let mut l = Vec::new();
        let (mut x, mut y, mut z) = (Vec::new(), Vec::new(), Vec::new());
        for line in CIE1931.lines().filter(|s| !s.starts_with('#')) {
            let v: Vec<f64> = line
                .split_whitespace()
                .map(|t| t.parse().expect("number"))
                .collect();
            l.push(v[0]);
            x.push(v[1]);
            y.push(v[2]);
            z.push(v[3]);
        }
        assert!(l.windows(2).all(|w| (w[1] - w[0] - 5.0).abs() < 1e-9));
        Observer {
            x: Tabulated::new(l[0], 5.0, x),
            y: Tabulated::new(l[0], 5.0, y),
            z: Tabulated::new(l[0], 5.0, z),
        }
    })
}

impl Observer {
    /// (x̄, ȳ, z̄) at `lambda` nm.
    pub fn xyz(&self, lambda: f64) -> [f64; 3] {
        [self.x.at(lambda), self.y.at(lambda), self.z.at(lambda)]
    }

    /// Tristimulus values ∫ S(λ) (x̄, ȳ, z̄) dλ over the renderer's range by
    /// the trapezoidal rule on a 1-nm grid (S in any unit per nm).
    pub fn integrate(&self, s: impl Fn(f64) -> f64) -> [f64; 3] {
        let mut acc = [0.0; 3];
        let n = (LAMBDA_MAX - LAMBDA_MIN) as usize;
        for i in 0..=n {
            let l = LAMBDA_MIN + i as f64;
            let w = if i == 0 || i == n { 0.5 } else { 1.0 };
            let c = self.xyz(l);
            let v = s(l) * w;
            for k in 0..3 {
                acc[k] += v * c[k];
            }
        }
        acc
    }
}

/// CIE XYZ (D65-relative) to linear sRGB, IEC 61966-2-1:1999 eq. (6).
pub const XYZ_TO_SRGB: [[f64; 3]; 3] = [
    [3.2406, -1.5372, -0.4986],
    [-0.9689, 1.8758, 0.0415],
    [0.0557, -0.2040, 1.0570],
];

/// Linear sRGB from XYZ.
pub fn xyz_to_linear_srgb(xyz: [f64; 3]) -> [f64; 3] {
    let m = XYZ_TO_SRGB;
    [0, 1, 2].map(|r| m[r][0] * xyz[0] + m[r][1] * xyz[1] + m[r][2] * xyz[2])
}

/// The sRGB transfer function (IEC 61966-2-1:1999 eq. (7)): linear value in
/// [0, 1] to the encoded value in [0, 1].
pub fn srgb_encode(c: f64) -> f64 {
    let c = c.clamp(0.0, 1.0);
    if c <= 0.003_130_8 {
        12.92 * c
    } else {
        1.055 * c.powf(1.0 / 2.4) - 0.055
    }
}

const COLORCHECKER: &str = include_str!("../data/colorchecker_babelcolor.txt");

/// Measured spectral reflectance of a ColorChecker patch (BabelColor
/// average, 380–730 nm every 10 nm), by its name in the data file, e.g.
/// `"black 2 (1.5 D)"`, `"foliage"`. Panics on an unknown name.
pub fn colorchecker(name: &str) -> Tabulated {
    for line in COLORCHECKER.lines().filter(|s| !s.starts_with('#')) {
        let (n, vals) = line.split_once('|').expect("row has a name");
        if n.trim() == name {
            let v: Vec<f64> = vals
                .split_whitespace()
                .map(|t| t.parse().expect("number"))
                .collect();
            assert_eq!(v.len(), 36);
            return Tabulated::new(380.0, 10.0, v);
        }
    }
    panic!("no ColorChecker patch named {name:?}");
}
