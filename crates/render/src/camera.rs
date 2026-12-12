//! A thin-lens camera that photographs the world as a scale model.
//!
//! The "miniature" look of tilt-shift photographs is the depth of field of
//! a camera close to a small object: the blur of a point at distance z
//! when the lens focuses at s is, on the sensor,
//!
//! ```text
//! c = A f |z − s| / (z (s − f))        (A aperture diameter, f focal length)
//! ```
//!
//! and observers judge absolute scale from it (Held, Cooper, O'Brien &
//! Banks, "Using blur to affect perceived distance and size", ACM Trans.
//! Graph. 29(2), 19 (2010)). Here the camera is specified as a real camera
//! in front of a 1:N model of the scene; the scene stays at full size and
//! every length of the camera (focal length, aperture, sensor, distances)
//! is multiplied by N, which gives exactly the rays of the real camera
//! photographing the model.

use crate::math::{concentric_disk, Ray, Vec3};

/// A real camera photographing a 1:`scale` model of the scene.
#[derive(Debug, Clone, Copy)]
pub struct MiniatureCamera {
    /// Model scale denominator N (the model is 1/N of the world).
    pub scale: f64,
    /// Lens focal length, m (as on the real camera).
    pub focal_length: f64,
    /// Relative aperture N_f (f-number).
    pub f_number: f64,
    /// Sensor width, m (36 mm for full frame).
    pub sensor_width: f64,
    /// Distance from the lens to the plane in focus, m, measured at model
    /// scale.
    pub focus_distance: f64,
    /// Lens position in the world (full scale), m.
    pub position: Vec3,
    /// Point the optical axis passes through (full scale), m.
    pub look_at: Vec3,
}

/// The camera in world units: an ideal thin lens.
#[derive(Debug, Clone, Copy)]
pub struct ThinLens {
    origin: Vec3,
    right: Vec3,
    up: Vec3,
    forward: Vec3,
    /// Lens (aperture) radius, m.
    pub aperture_radius: f64,
    /// Distance to the plane in focus, m.
    pub focus_distance: f64,
    /// Focal length, m.
    pub focal_length: f64,
    /// Half-width and half-height of the field at the focus plane, m.
    half_w: f64,
    half_h: f64,
}

impl MiniatureCamera {
    /// The equivalent full-scale thin lens for an image of aspect
    /// `width / height`.
    pub fn lens(&self, aspect: f64) -> ThinLens {
        let n = self.scale;
        let f = self.focal_length * n;
        let s = self.focus_distance * n;
        assert!(s > f, "focus closer than the focal length");
        // Gaussian lens equation 1/f = 1/s + 1/v: image distance v.
        let v = f * s / (s - f);
        let half_w = 0.5 * self.sensor_width * n * s / v;
        let forward = (self.look_at - self.position).normalize();
        let right = forward.cross(Vec3::UP).normalize();
        let up = right.cross(forward);
        ThinLens {
            origin: self.position,
            right,
            up,
            forward,
            aperture_radius: 0.5 * f / self.f_number,
            focus_distance: s,
            focal_length: f,
            half_w,
            half_h: half_w / aspect,
        }
    }
}

impl ThinLens {
    /// Ray through normalised image position (x, y) ∈ [−1, 1]² (x right, y
    /// up) from lens sample (u1, u2) ∈ [0, 1)².
    pub fn ray(&self, x: f64, y: f64, u1: f64, u2: f64) -> Ray {
        let focus = self.origin
            + self.forward * self.focus_distance
            + self.right * (x * self.half_w)
            + self.up * (y * self.half_h);
        let (dx, dy) = concentric_disk(u1, u2);
        let o = self.origin
            + self.right * (dx * self.aperture_radius)
            + self.up * (dy * self.aperture_radius);
        Ray {
            origin: o,
            dir: (focus - o).normalize(),
        }
    }

    /// Normalised image position of a world point seen through the lens
    /// centre (the chief ray).
    pub fn project(&self, p: Vec3) -> (f64, f64) {
        let d = p - self.origin;
        let z = d.dot(self.forward);
        let k = self.focus_distance / z;
        (
            d.dot(self.right) * k / self.half_w,
            d.dot(self.up) * k / self.half_h,
        )
    }

    /// Unit vector along the optical axis.
    pub fn forward(&self) -> Vec3 {
        self.forward
    }
    /// Lens centre.
    pub fn origin(&self) -> Vec3 {
        self.origin
    }
}
