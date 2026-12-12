//! From scene radiance to a picture: photographic exposure, a display
//! tone curve and sRGB encoding.
//!
//! Exposure follows the photographic convention used in physically based
//! rendering (Lagarde & de Rousiers, "Moving Frostbite to physically based
//! rendering", SIGGRAPH 2014 course, §4.6): with exposure value EV₁₀₀ the
//! luminance that just saturates the sensor is L_max = 1.2 · 2^EV₁₀₀ cd m⁻²
//! (ISO 12232 saturation-based speed, lens transmittance 0.65). The tone
//! curve after it is a display choice, not physics: Reinhard et al.'s
//! "extended" operator on luminance (Reinhard, Stark, Shirley & Ferwerda,
//! "Photographic tone reproduction for digital images", SIGGRAPH 2002,
//! eq. 4), which keeps hue and compresses highlights.

use std::io::Write;

use crate::integrator::Image;
use crate::spectrum::{srgb_encode, xyz_to_linear_srgb, K_M};

impl Image {
    /// Luminance of pixel `i`, cd m⁻².
    pub fn luminance(&self, i: usize) -> f64 {
        K_M * self.xyz[i][1]
    }

    /// Exposure value EV₁₀₀ that maps the log-average scene luminance to
    /// 18 % of the saturation luminance (the photographic "middle grey" of
    /// an averaging meter; Reinhard et al. 2002, eq. 1).
    pub fn metered_ev100(&self) -> f64 {
        let n = self.xyz.len() as f64;
        let log_avg = (self
            .xyz
            .iter()
            .map(|c| (K_M * c[1]).max(1e-6).ln())
            .sum::<f64>()
            / n)
            .exp();
        (log_avg / (0.18 * 1.2)).log2()
    }

    /// 8-bit sRGB pixels at exposure `ev100`, with highlights rolling off
    /// to white at `white` times the saturation luminance.
    pub fn to_srgb8(&self, ev100: f64, white: f64) -> Vec<u8> {
        let scale = K_M / (1.2 * 2f64.powf(ev100));
        let mut out = Vec::with_capacity(self.xyz.len() * 3);
        for c in &self.xyz {
            let xyz = c.map(|v| v * scale);
            let y = xyz[1].max(0.0);
            let yd = y * (1.0 + y / (white * white)) / (1.0 + y);
            let k = if y > 0.0 { yd / y } else { 0.0 };
            let rgb = xyz_to_linear_srgb(xyz.map(|v| v * k));
            for ch in rgb {
                out.push((srgb_encode(ch) * 255.0 + 0.5) as u8);
            }
        }
        out
    }

    /// Writes an 8-bit sRGB PNG.
    pub fn write_png(&self, path: &std::path::Path, ev100: f64, white: f64) -> std::io::Result<()> {
        let data = self.to_srgb8(ev100, white);
        let file = std::fs::File::create(path)?;
        let mut enc = png::Encoder::new(
            std::io::BufWriter::new(file),
            self.width as u32,
            self.height as u32,
        );
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        enc.set_source_srgb(png::SrgbRenderingIntent::Perceptual);
        let mut w = enc.write_header().map_err(std::io::Error::other)?;
        w.write_image_data(&data).map_err(std::io::Error::other)?;
        w.finish().map_err(std::io::Error::other)?;
        std::io::stdout().flush()
    }
}
