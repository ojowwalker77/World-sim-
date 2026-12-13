//! Triangle scenes and a bounding-volume hierarchy for ray casting.

use crate::math::{Ray, Vec3};

/// A triangle with a material index. The geometric normal follows the
/// counter-clockwise winding (v0, v1, v2).
#[derive(Debug, Clone, Copy)]
pub struct Triangle {
    v0: Vec3,
    e1: Vec3,
    e2: Vec3,
    /// Unit geometric normal.
    pub normal: Vec3,
    /// Index into the scene's material list.
    pub material: u32,
}

impl Triangle {
    /// Triangle (a, b, c) with material `material`. Degenerate triangles
    /// return `None`.
    pub fn new(a: Vec3, b: Vec3, c: Vec3, material: u32) -> Option<Self> {
        let e1 = b - a;
        let e2 = c - a;
        let n = e1.cross(e2);
        let len = n.length();
        (len > 1e-12).then(|| Self {
            v0: a,
            e1,
            e2,
            normal: n / len,
            material,
        })
    }

    fn bounds(&self) -> (Vec3, Vec3) {
        let a = self.v0;
        let b = a + self.e1;
        let c = a + self.e2;
        (a.min(b).min(c), a.max(b).max(c))
    }

    fn centroid(&self) -> Vec3 {
        self.v0 + (self.e1 + self.e2) / 3.0
    }

    /// Corners (v0, v1, v2) in winding order, for exporting the mesh to
    /// other viewers.
    pub fn vertices(&self) -> [Vec3; 3] {
        [self.v0, self.v0 + self.e1, self.v0 + self.e2]
    }

    /// Area, m².
    pub fn area(&self) -> f64 {
        0.5 * self.e1.cross(self.e2).length()
    }

    /// Möller–Trumbore ray–triangle intersection (J. Graphics Tools 2(1),
    /// 1997): distance along the ray if hit in (t_min, t_max).
    fn intersect(&self, ray: &Ray, t_min: f64, t_max: f64) -> Option<f64> {
        let p = ray.dir.cross(self.e2);
        let det = self.e1.dot(p);
        if det.abs() < 1e-14 {
            return None;
        }
        let inv = 1.0 / det;
        let s = ray.origin - self.v0;
        let u = s.dot(p) * inv;
        if !(0.0..=1.0).contains(&u) {
            return None;
        }
        let q = s.cross(self.e1);
        let v = ray.dir.dot(q) * inv;
        if v < 0.0 || u + v > 1.0 {
            return None;
        }
        let t = self.e2.dot(q) * inv;
        (t > t_min && t < t_max).then_some(t)
    }
}

/// A ray hit.
#[derive(Debug, Clone, Copy)]
pub struct Hit {
    /// Distance along the ray, m.
    pub t: f64,
    /// Index of the triangle hit.
    pub triangle: usize,
}

#[derive(Debug, Clone, Copy)]
struct Node {
    lo: Vec3,
    hi: Vec3,
    /// Leaf: first triangle; inner: index of the left child (right = left + 1).
    start: u32,
    /// Leaf: triangle count; inner: 0.
    count: u32,
}

/// Triangles organised in a bounding-volume hierarchy built with the
/// binned surface-area heuristic (Wald, "On fast construction of SAH-based
/// bounding volume hierarchies", IEEE Symp. Interactive Ray Tracing 2007).
#[derive(Debug, Clone)]
pub struct Bvh {
    /// Triangles, reordered so each leaf is contiguous.
    pub triangles: Vec<Triangle>,
    nodes: Vec<Node>,
}

const BINS: usize = 16;
const LEAF: usize = 4;

fn surface(lo: Vec3, hi: Vec3) -> f64 {
    let d = (hi - lo).max(Vec3::ZERO);
    2.0 * (d.x * d.y + d.y * d.z + d.z * d.x)
}

impl Bvh {
    /// Builds the hierarchy (deterministic for a given triangle order).
    pub fn new(triangles: Vec<Triangle>) -> Self {
        assert!(!triangles.is_empty(), "empty scene");
        let mut bvh = Bvh {
            triangles,
            nodes: Vec::new(),
        };
        let n = bvh.triangles.len();
        bvh.nodes.push(Node {
            lo: Vec3::ZERO,
            hi: Vec3::ZERO,
            start: 0,
            count: n as u32,
        });
        bvh.build(0, 0, n);
        bvh
    }

    fn bounds_of(&self, start: usize, end: usize) -> (Vec3, Vec3) {
        let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        for t in &self.triangles[start..end] {
            let (a, b) = t.bounds();
            lo = lo.min(a);
            hi = hi.max(b);
        }
        (lo, hi)
    }

    fn build(&mut self, node: usize, start: usize, end: usize) {
        let (lo, hi) = self.bounds_of(start, end);
        self.nodes[node].lo = lo;
        self.nodes[node].hi = hi;
        self.nodes[node].start = start as u32;
        self.nodes[node].count = (end - start) as u32;
        let n = end - start;
        if n <= LEAF {
            return;
        }
        // Centroid bounds and the best binned SAH split.
        let mut clo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut chi = -clo;
        for t in &self.triangles[start..end] {
            let c = t.centroid();
            clo = clo.min(c);
            chi = chi.max(c);
        }
        let mut best = (f64::INFINITY, 0usize, 0usize);
        for axis in 0..3 {
            let extent = chi[axis] - clo[axis];
            if extent <= 0.0 {
                continue;
            }
            let mut count = [0usize; BINS];
            let mut blo = [Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY); BINS];
            let mut bhi = [Vec3::new(-f64::INFINITY, -f64::INFINITY, -f64::INFINITY); BINS];
            for t in &self.triangles[start..end] {
                let b = (((t.centroid()[axis] - clo[axis]) / extent * BINS as f64) as usize)
                    .min(BINS - 1);
                let (a, c) = t.bounds();
                count[b] += 1;
                blo[b] = blo[b].min(a);
                bhi[b] = bhi[b].max(c);
            }
            for split in 1..BINS {
                let (mut l_lo, mut l_hi, mut l_n) = (blo[0], bhi[0], 0);
                for i in 0..split {
                    l_lo = l_lo.min(blo[i]);
                    l_hi = l_hi.max(bhi[i]);
                    l_n += count[i];
                }
                let (mut r_lo, mut r_hi, mut r_n) = (blo[split], bhi[split], 0);
                for i in split..BINS {
                    r_lo = r_lo.min(blo[i]);
                    r_hi = r_hi.max(bhi[i]);
                    r_n += count[i];
                }
                if l_n == 0 || r_n == 0 {
                    continue;
                }
                let cost = surface(l_lo, l_hi) * l_n as f64 + surface(r_lo, r_hi) * r_n as f64;
                if cost < best.0 {
                    best = (cost, axis, split);
                }
            }
        }
        let leaf_cost = surface(lo, hi) * n as f64;
        if best.0 >= leaf_cost && n <= 4 * LEAF {
            return;
        }
        let mid = if best.0.is_finite() {
            let (axis, split) = (best.1, best.2);
            let extent = chi[axis] - clo[axis];
            let tris = &mut self.triangles[start..end];
            let mut i = 0;
            for j in 0..tris.len() {
                let b = (((tris[j].centroid()[axis] - clo[axis]) / extent * BINS as f64) as usize)
                    .min(BINS - 1);
                if b < split {
                    tris.swap(i, j);
                    i += 1;
                }
            }
            start + i
        } else {
            start + n / 2
        };
        let left = self.nodes.len();
        let blank = Node {
            lo: Vec3::ZERO,
            hi: Vec3::ZERO,
            start: 0,
            count: 0,
        };
        self.nodes.push(blank);
        self.nodes.push(blank);
        self.nodes[node].start = left as u32;
        self.nodes[node].count = 0;
        self.build(left, start, mid);
        self.build(left + 1, mid, end);
    }

    fn slab(node: &Node, ray: &Ray, inv: Vec3, t_max: f64) -> Option<f64> {
        let mut t0: f64 = 0.0;
        let mut t1 = t_max;
        for a in 0..3 {
            let mut tn = (node.lo[a] - ray.origin[a]) * inv[a];
            let mut tf = (node.hi[a] - ray.origin[a]) * inv[a];
            if tn > tf {
                std::mem::swap(&mut tn, &mut tf);
            }
            // NaN (0 * inf) compares false and leaves the interval unchanged.
            if tn > t0 {
                t0 = tn;
            }
            if tf < t1 {
                t1 = tf;
            }
            if t0 > t1 {
                return None;
            }
        }
        Some(t0)
    }

    /// Nearest hit with t in (t_min, t_max).
    pub fn intersect(&self, ray: &Ray, t_min: f64, t_max: f64) -> Option<Hit> {
        let inv = Vec3::new(1.0 / ray.dir.x, 1.0 / ray.dir.y, 1.0 / ray.dir.z);
        let mut best: Option<Hit> = None;
        let mut t_best = t_max;
        let mut stack = [0u32; 64];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp] as usize];
            if Self::slab(node, ray, inv, t_best).is_none() {
                continue;
            }
            if node.count > 0 {
                let s = node.start as usize;
                for i in s..s + node.count as usize {
                    if let Some(t) = self.triangles[i].intersect(ray, t_min, t_best) {
                        t_best = t;
                        best = Some(Hit { t, triangle: i });
                    }
                }
            } else {
                let l = node.start as usize;
                let dl = Self::slab(&self.nodes[l], ray, inv, t_best);
                let dr = Self::slab(&self.nodes[l + 1], ray, inv, t_best);
                match (dl, dr) {
                    (Some(a), Some(b)) => {
                        let (near, far) = if a <= b { (l, l + 1) } else { (l + 1, l) };
                        stack[sp] = far as u32;
                        stack[sp + 1] = near as u32;
                        sp += 2;
                    }
                    (Some(_), None) => {
                        stack[sp] = l as u32;
                        sp += 1;
                    }
                    (None, Some(_)) => {
                        stack[sp] = (l + 1) as u32;
                        sp += 1;
                    }
                    (None, None) => {}
                }
            }
        }
        best
    }

    /// Whether anything blocks the ray before `t_max`.
    pub fn occluded(&self, ray: &Ray, t_min: f64, t_max: f64) -> bool {
        let inv = Vec3::new(1.0 / ray.dir.x, 1.0 / ray.dir.y, 1.0 / ray.dir.z);
        let mut stack = [0u32; 64];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp] as usize];
            if Self::slab(node, ray, inv, t_max).is_none() {
                continue;
            }
            if node.count > 0 {
                let s = node.start as usize;
                if self.triangles[s..s + node.count as usize]
                    .iter()
                    .any(|t| t.intersect(ray, t_min, t_max).is_some())
                {
                    return true;
                }
            } else {
                stack[sp] = node.start;
                stack[sp + 1] = node.start + 1;
                sp += 2;
            }
        }
        false
    }
}

/// Builder for triangle meshes made of simple solids.
#[derive(Debug, Clone, Default)]
pub struct MeshBuilder {
    /// Triangles added so far.
    pub triangles: Vec<Triangle>,
}

impl MeshBuilder {
    /// Adds triangle (a, b, c).
    pub fn tri(&mut self, a: Vec3, b: Vec3, c: Vec3, m: u32) {
        if let Some(t) = Triangle::new(a, b, c, m) {
            self.triangles.push(t);
        }
    }
    /// Adds quad (a, b, c, d), counter-clockwise seen from its front.
    pub fn quad(&mut self, a: Vec3, b: Vec3, c: Vec3, d: Vec3, m: u32) {
        self.tri(a, b, c, m);
        self.tri(a, c, d, m);
    }

    /// Box centred at (cx, ·, cz) from height y0 to y1, half extents
    /// (hx, hz) along its local axes, rotated by `yaw` (rad) about +y.
    #[allow(clippy::too_many_arguments)]
    pub fn cuboid(
        &mut self,
        cx: f64,
        cz: f64,
        hx: f64,
        hz: f64,
        y0: f64,
        y1: f64,
        yaw: f64,
        m: u32,
    ) {
        let (s, c) = yaw.sin_cos();
        let p = |x: f64, y: f64, z: f64| Vec3::new(cx + c * x + s * z, y, cz - s * x + c * z);
        let b = [
            p(-hx, y0, -hz),
            p(hx, y0, -hz),
            p(hx, y0, hz),
            p(-hx, y0, hz),
        ];
        let t = [
            p(-hx, y1, -hz),
            p(hx, y1, -hz),
            p(hx, y1, hz),
            p(-hx, y1, hz),
        ];
        self.quad(t[0], t[3], t[2], t[1], m);
        self.quad(b[0], b[1], b[2], b[3], m);
        for i in 0..4 {
            let j = (i + 1) % 4;
            self.quad(b[i], b[j], t[j], t[i], m);
        }
    }

    /// Gable roof on a footprint (as in [`MeshBuilder::cuboid`]) from eave
    /// height `y0` to ridge height `y1`; the ridge runs along local x.
    /// `overhang` extends the roof planes past the walls (m).
    #[allow(clippy::too_many_arguments)]
    pub fn gable_roof(
        &mut self,
        cx: f64,
        cz: f64,
        hx: f64,
        hz: f64,
        y0: f64,
        y1: f64,
        yaw: f64,
        overhang: f64,
        roof: u32,
        wall: u32,
    ) {
        let (s, c) = yaw.sin_cos();
        let p = |x: f64, y: f64, z: f64| Vec3::new(cx + c * x + s * z, y, cz - s * x + c * z);
        let slope = (y1 - y0) / hz;
        let (ox, oz) = (hx + overhang, hz + overhang);
        let ye = y0 - slope * overhang;
        let r0 = p(-ox, y1, 0.0);
        let r1 = p(ox, y1, 0.0);
        self.quad(p(-ox, ye, oz), p(ox, ye, oz), r1, r0, roof);
        self.quad(p(ox, ye, -oz), p(-ox, ye, -oz), r0, r1, roof);
        // Gable walls.
        self.tri(p(hx, y0, hz), p(hx, y0, -hz), p(hx, y1, 0.0), wall);
        self.tri(p(-hx, y0, -hz), p(-hx, y0, hz), p(-hx, y1, 0.0), wall);
    }

    /// Hip (pyramid) roof over a footprint, apex at height `y1`.
    #[allow(clippy::too_many_arguments)]
    pub fn hip_roof(
        &mut self,
        cx: f64,
        cz: f64,
        hx: f64,
        hz: f64,
        y0: f64,
        y1: f64,
        yaw: f64,
        m: u32,
    ) {
        let (s, c) = yaw.sin_cos();
        let p = |x: f64, y: f64, z: f64| Vec3::new(cx + c * x + s * z, y, cz - s * x + c * z);
        let ridge = (hx - hz).max(0.0);
        let a = p(-ridge, y1, 0.0);
        let b = p(ridge, y1, 0.0);
        let q = [
            p(-hx, y0, hz),
            p(hx, y0, hz),
            p(hx, y0, -hz),
            p(-hx, y0, -hz),
        ];
        self.quad(q[0], q[1], b, a, m);
        self.quad(q[2], q[3], a, b, m);
        self.tri(q[1], q[2], b, m);
        self.tri(q[3], q[0], a, m);
    }

    /// Vertical cylinder (side only plus top cap) with `n` facets.
    #[allow(clippy::too_many_arguments)]
    pub fn cylinder(&mut self, cx: f64, cz: f64, r: f64, y0: f64, y1: f64, n: usize, m: u32) {
        for i in 0..n {
            let a0 = std::f64::consts::TAU * i as f64 / n as f64;
            let a1 = std::f64::consts::TAU * (i + 1) as f64 / n as f64;
            let p0 = Vec3::new(cx + r * a0.cos(), 0.0, cz - r * a0.sin());
            let p1 = Vec3::new(cx + r * a1.cos(), 0.0, cz - r * a1.sin());
            let up0 = Vec3::new(p0.x, y1, p0.z);
            let up1 = Vec3::new(p1.x, y1, p1.z);
            self.quad(
                Vec3::new(p0.x, y0, p0.z),
                Vec3::new(p1.x, y0, p1.z),
                up1,
                up0,
                m,
            );
            self.tri(Vec3::new(cx, y1, cz), up0, up1, m);
        }
    }

    /// Surface of revolution about the vertical axis through (cx, cz):
    /// `profile` gives (radius, height) points from bottom to top.
    pub fn lathe(&mut self, cx: f64, cz: f64, profile: &[(f64, f64)], n: usize, m: u32) {
        let at = |r: f64, y: f64, a: f64| Vec3::new(cx + r * a.cos(), y, cz - r * a.sin());
        for i in 0..n {
            let a0 = std::f64::consts::TAU * i as f64 / n as f64;
            let a1 = std::f64::consts::TAU * (i + 1) as f64 / n as f64;
            for w in profile.windows(2) {
                let (r0, y0) = w[0];
                let (r1, y1) = w[1];
                self.quad(
                    at(r0, y0, a0),
                    at(r0, y0, a1),
                    at(r1, y1, a1),
                    at(r1, y1, a0),
                    m,
                );
            }
        }
    }

    /// Faceted sphere (UV tessellation).
    pub fn sphere(&mut self, c: Vec3, r: f64, n: usize, m: u32) {
        let profile: Vec<(f64, f64)> = (0..=n)
            .map(|i| {
                let th = std::f64::consts::PI * (1.0 - i as f64 / n as f64);
                (r * th.sin(), c.y + r * th.cos())
            })
            .collect();
        self.lathe(c.x, c.z, &profile, 2 * n, m);
    }
}
