//! Structured, mapped quadrilateral meshes.
//!
//! A mesh is a logically rectangular grid of Q4 or Q9 elements on the unit
//! parameter square (s, t) ∈ [0, 1]², carried into physical space by a
//! user map x = X(s, t). Curved boundaries (holes, cylinders) are
//! represented by the isoparametric element geometry, so a Q9 mesh of a
//! circle is accurate to O(h³) in the boundary position.

/// One side of the parameter square.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// t = 0 (local η = −1).
    Bottom,
    /// s = 1 (local ξ = +1).
    Right,
    /// t = 1 (local η = +1).
    Top,
    /// s = 0 (local ξ = −1).
    Left,
}

/// Mesh of quadrilateral Lagrange elements of order 1 or 2.
#[derive(Debug, Clone)]
pub struct Mesh {
    order: usize,
    nex: usize,
    ney: usize,
    nodes: Vec<[f64; 2]>,
    params: Vec<[f64; 2]>,
    elements: Vec<Vec<usize>>,
}

impl Mesh {
    /// Uniform `nex` × `ney` grid of order-`order` elements mapped by `map`.
    pub fn structured(
        order: usize,
        nex: usize,
        ney: usize,
        map: impl Fn(f64, f64) -> [f64; 2],
    ) -> Self {
        let s: Vec<f64> = (0..=nex).map(|i| i as f64 / nex as f64).collect();
        let t: Vec<f64> = (0..=ney).map(|j| j as f64 / ney as f64).collect();
        Self::graded(order, &s, &t, map)
    }

    /// Grid with element boundaries at the given increasing parameter values
    /// `s_edges` (from 0 to 1) and `t_edges`.
    pub fn graded(
        order: usize,
        s_edges: &[f64],
        t_edges: &[f64],
        map: impl Fn(f64, f64) -> [f64; 2],
    ) -> Self {
        assert!(order == 1 || order == 2, "element order must be 1 or 2");
        assert!(s_edges.len() >= 2 && t_edges.len() >= 2);
        let refine = |e: &[f64]| -> Vec<f64> {
            let mut v = Vec::new();
            for w in e.windows(2) {
                assert!(w[1] > w[0], "parameter edges must increase");
                for k in 0..order {
                    v.push(w[0] + (w[1] - w[0]) * k as f64 / order as f64);
                }
            }
            v.push(*e.last().unwrap());
            v
        };
        let sv = refine(s_edges);
        let tv = refine(t_edges);
        let (ni, nj) = (sv.len(), tv.len());
        let mut nodes = Vec::with_capacity(ni * nj);
        let mut params = Vec::with_capacity(ni * nj);
        for &t in &tv {
            for &s in &sv {
                nodes.push(map(s, t));
                params.push([s, t]);
            }
        }
        let nex = s_edges.len() - 1;
        let ney = t_edges.len() - 1;
        let mut elements = Vec::with_capacity(nex * ney);
        for ey in 0..ney {
            for ex in 0..nex {
                let mut conn = Vec::with_capacity((order + 1) * (order + 1));
                for j in 0..=order {
                    for i in 0..=order {
                        conn.push((ey * order + j) * ni + ex * order + i);
                    }
                }
                elements.push(conn);
            }
        }
        Self {
            order,
            nex,
            ney,
            nodes,
            params,
            elements,
        }
    }

    /// Element order p (1 or 2).
    pub fn order(&self) -> usize {
        self.order
    }
    /// Node coordinates.
    pub fn nodes(&self) -> &[[f64; 2]] {
        &self.nodes
    }
    /// Mutable node coordinates (for distorted-mesh tests).
    pub fn nodes_mut(&mut self) -> &mut [[f64; 2]] {
        &mut self.nodes
    }
    /// Parameter-space coordinates (s, t) of each node.
    pub fn params(&self) -> &[[f64; 2]] {
        &self.params
    }
    /// Element connectivity (local lexicographic order).
    pub fn elements(&self) -> &[Vec<usize>] {
        &self.elements
    }
    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.nodes.len()
    }
    /// Elements along s and t.
    pub fn shape(&self) -> (usize, usize) {
        (self.nex, self.ney)
    }
    /// Node coordinates of element `e` in local order.
    pub fn element_coords(&self, e: usize) -> Vec<[f64; 2]> {
        self.elements[e].iter().map(|&n| self.nodes[n]).collect()
    }

    fn grid_dims(&self) -> (usize, usize) {
        (self.nex * self.order + 1, self.ney * self.order + 1)
    }

    /// Node at grid position (i, j), 0 ≤ i ≤ p·nex, 0 ≤ j ≤ p·ney.
    pub fn node_at(&self, i: usize, j: usize) -> usize {
        let (ni, _) = self.grid_dims();
        j * ni + i
    }

    /// Nodes on a side, in increasing parameter order.
    pub fn side_nodes(&self, side: Side) -> Vec<usize> {
        let (ni, nj) = self.grid_dims();
        match side {
            Side::Bottom => (0..ni).map(|i| self.node_at(i, 0)).collect(),
            Side::Top => (0..ni).map(|i| self.node_at(i, nj - 1)).collect(),
            Side::Left => (0..nj).map(|j| self.node_at(0, j)).collect(),
            Side::Right => (0..nj).map(|j| self.node_at(ni - 1, j)).collect(),
        }
    }

    /// Elements that have an edge on `side`.
    pub fn side_elements(&self, side: Side) -> Vec<usize> {
        let (nex, ney) = (self.nex, self.ney);
        match side {
            Side::Bottom => (0..nex).collect(),
            Side::Top => (0..nex).map(|ex| (ney - 1) * nex + ex).collect(),
            Side::Left => (0..ney).map(|ey| ey * nex).collect(),
            Side::Right => (0..ney).map(|ey| ey * nex + nex - 1).collect(),
        }
    }
}

/// Points along a local element edge for boundary integrals: for each Gauss
/// point, (ξ, η) and the 1-D weight; the edge runs in the +ξ or +η
/// direction.
pub fn edge_points(side: Side, n: usize) -> Vec<([f64; 2], f64)> {
    let (x, w) = super::shape::gauss_legendre(n);
    x.iter()
        .zip(&w)
        .map(|(&s, &w)| {
            let p = match side {
                Side::Bottom => [s, -1.0],
                Side::Top => [s, 1.0],
                Side::Left => [-1.0, s],
                Side::Right => [1.0, s],
            };
            (p, w)
        })
        .collect()
}

/// Tangent length factor |dx/ds| along an edge at local point (ξ, η) of an
/// element, and the outward unit normal.
pub fn edge_metric(
    p: usize,
    coords: &[[f64; 2]],
    side: Side,
    xi: f64,
    eta: f64,
) -> (f64, [f64; 2]) {
    let (_, d) = super::shape::quad_shape(p, xi, eta);
    let k = match side {
        Side::Bottom | Side::Top => 0,
        Side::Left | Side::Right => 1,
    };
    let mut tng = [0.0; 2];
    for (a, c) in coords.iter().enumerate() {
        tng[0] += d[a][k] * c[0];
        tng[1] += d[a][k] * c[1];
    }
    let len = (tng[0] * tng[0] + tng[1] * tng[1]).sqrt();
    // For a positively oriented element, the outward normal on Bottom/Right
    // is the tangent rotated clockwise; on Top/Left counter-clockwise.
    let cw = [tng[1] / len, -tng[0] / len];
    let n = match side {
        Side::Bottom | Side::Right => cw,
        Side::Top | Side::Left => [-cw[0], -cw[1]],
    };
    (len, n)
}
