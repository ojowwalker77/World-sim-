//! Degree-of-freedom numbering: free equations in reverse Cuthill–McKee
//! node order, prescribed values eliminated.

use super::mesh::Mesh;
use super::skyline::{rcm_order, Skyline};

/// Maps global degrees of freedom (node · ndof + component) to equation
/// numbers of the reduced system; prescribed dofs have none.
#[derive(Debug, Clone)]
pub struct DofMap {
    ndof: usize,
    eq: Vec<Option<usize>>,
    n_eq: usize,
}

impl DofMap {
    /// Numbering for `ndof` unknowns per node; `fixed[g]` marks prescribed
    /// global dofs.
    pub fn new(mesh: &Mesh, ndof: usize, fixed: &[bool]) -> Self {
        let nn = mesh.n_nodes();
        assert_eq!(fixed.len(), nn * ndof);
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nn];
        for conn in mesh.elements() {
            for &a in conn {
                for &b in conn {
                    if a != b {
                        adj[a].push(b);
                    }
                }
            }
        }
        for l in &mut adj {
            l.sort_unstable();
            l.dedup();
        }
        let order = rcm_order(&adj);
        let mut eq = vec![None; nn * ndof];
        let mut n_eq = 0;
        for &node in &order {
            for c in 0..ndof {
                let g = node * ndof + c;
                if !fixed[g] {
                    eq[g] = Some(n_eq);
                    n_eq += 1;
                }
            }
        }
        Self { ndof, eq, n_eq }
    }

    /// Unknowns per node.
    pub fn ndof(&self) -> usize {
        self.ndof
    }
    /// Number of free equations.
    pub fn n_eq(&self) -> usize {
        self.n_eq
    }
    /// Equation of global dof `g`, if free.
    pub fn eq(&self, g: usize) -> Option<usize> {
        self.eq[g]
    }

    /// Global dofs of element `e`, in local node order, component fastest.
    pub fn element_dofs(&self, mesh: &Mesh, e: usize) -> Vec<usize> {
        let mut v = Vec::with_capacity(mesh.elements()[e].len() * self.ndof);
        for &n in &mesh.elements()[e] {
            for c in 0..self.ndof {
                v.push(n * self.ndof + c);
            }
        }
        v
    }

    /// Empty skyline matrix with the profile of the reduced system.
    pub fn skyline(&self, mesh: &Mesh) -> Skyline {
        let mut first: Vec<usize> = (0..self.n_eq).collect();
        for e in 0..mesh.elements().len() {
            let eqs: Vec<usize> = self
                .element_dofs(mesh, e)
                .into_iter()
                .filter_map(|g| self.eq[g])
                .collect();
            if let Some(&m) = eqs.iter().min() {
                for &i in &eqs {
                    first[i] = first[i].min(m);
                }
            }
        }
        Skyline::new(first)
    }

    /// Scatters an element matrix `ke` (dofs `dofs`) into `k` and moves the
    /// coupling to prescribed values `u_fixed` (indexed by global dof) to
    /// the right-hand side `rhs`.
    pub fn assemble(
        &self,
        k: &mut Skyline,
        rhs: &mut [f64],
        dofs: &[usize],
        ke: &[f64],
        u_fixed: &[f64],
    ) {
        let m = dofs.len();
        for a in 0..m {
            let Some(i) = self.eq[dofs[a]] else { continue };
            for b in 0..m {
                let v = ke[a * m + b];
                match self.eq[dofs[b]] {
                    Some(j) if j <= i => k.add(i, j, v),
                    Some(_) => {}
                    None => rhs[i] -= v * u_fixed[dofs[b]],
                }
            }
        }
    }
}
