//! Symmetric skyline (variable-band) matrices and their LDLᵀ factorisation.
//!
//! Storage and algorithm: the active-column (profile) solver of Bathe,
//! *Finite Element Procedures*, 2nd ed. (2014), §8.2.3, here in row form:
//! row i stores the lower-triangle entries from its first non-zero column
//! f_i up to the diagonal. Fill-in stays inside the profile, so the cost is
//! Σ_i (i − f_i)² and a bandwidth-reducing node ordering (reverse
//! Cuthill–McKee, see [`rcm_order`]) keeps it small. The factorisation is
//! deterministic: the same matrix gives the same bits.

/// Symmetric matrix in skyline (profile) storage, lower triangle by rows.
#[derive(Debug, Clone)]
pub struct Skyline {
    first: Vec<usize>,
    ptr: Vec<usize>,
    data: Vec<f64>,
    factored: bool,
}

/// A pivot was not positive: the matrix is not positive definite (for a
/// stiffness matrix this means a rigid-body mode is not constrained).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NotPositiveDefinite {
    /// Equation at which the non-positive pivot appeared.
    pub row: usize,
    /// The pivot value.
    pub pivot: f64,
}

impl Skyline {
    /// Zero matrix with profile `first[i]` (first stored column of row i,
    /// `first[i] ≤ i`).
    pub fn new(first: Vec<usize>) -> Self {
        let mut ptr = Vec::with_capacity(first.len() + 1);
        let mut acc = 0;
        for (i, &f) in first.iter().enumerate() {
            assert!(f <= i);
            ptr.push(acc);
            acc += i - f + 1;
        }
        ptr.push(acc);
        Self {
            first,
            ptr,
            data: vec![0.0; acc],
            factored: false,
        }
    }

    /// Order of the matrix.
    pub fn n(&self) -> usize {
        self.first.len()
    }

    /// Number of stored entries (profile size).
    pub fn profile(&self) -> usize {
        self.data.len()
    }

    /// Sets every entry to zero, keeping the profile.
    pub fn clear(&mut self) {
        self.data.iter_mut().for_each(|v| *v = 0.0);
        self.factored = false;
    }

    fn idx(&self, i: usize, j: usize) -> usize {
        debug_assert!(
            j <= i && j >= self.first[i],
            "entry ({i},{j}) outside profile"
        );
        self.ptr[i] + j - self.first[i]
    }

    /// Adds v to entry (i, j) and, implicitly, (j, i).
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        let (i, j) = if j > i { (j, i) } else { (i, j) };
        let k = self.idx(i, j);
        self.data[k] += v;
    }

    /// Entry (i, j) of the unfactored matrix.
    pub fn get(&self, i: usize, j: usize) -> f64 {
        let (i, j) = if j > i { (j, i) } else { (i, j) };
        if j < self.first[i] {
            0.0
        } else {
            self.data[self.idx(i, j)]
        }
    }

    /// y = A x for the unfactored matrix.
    pub fn mul(&self, x: &[f64]) -> Vec<f64> {
        assert!(!self.factored, "matrix has been factored");
        let n = self.n();
        let mut y = vec![0.0; n];
        for i in 0..n {
            let f = self.first[i];
            let row = &self.data[self.ptr[i]..self.ptr[i + 1]];
            let mut s = 0.0;
            for (k, &a) in row[..row.len() - 1].iter().enumerate() {
                let j = f + k;
                s += a * x[j];
                y[j] += a * x[i];
            }
            s += row[row.len() - 1] * x[i];
            y[i] += s;
        }
        y
    }

    /// Diagonal of the unfactored matrix.
    pub fn diagonal(&self) -> Vec<f64> {
        (0..self.n())
            .map(|i| self.data[self.ptr[i + 1] - 1])
            .collect()
    }

    /// Factorises A = L D Lᵀ in place.
    pub fn factor(&mut self) -> Result<(), NotPositiveDefinite> {
        assert!(!self.factored, "already factored");
        let n = self.n();
        let mut scale = 0.0f64;
        for i in 0..n {
            scale = scale.max(self.data[self.ptr[i + 1] - 1].abs());
        }
        for i in 0..n {
            let fi = self.first[i];
            let pi = self.ptr[i];
            // Pass 1: row entries become g_ij = L_ij D_j.
            for j in fi..i {
                let fj = self.first[j];
                let pj = self.ptr[j];
                let k0 = fi.max(fj);
                let mut s = 0.0;
                for k in k0..j {
                    s += self.data[pi + k - fi] * self.data[pj + k - fj];
                }
                self.data[pi + j - fi] -= s;
            }
            // Pass 2: L_ij = g_ij / D_j, D_i = a_ii − Σ g_ij L_ij.
            let mut d = self.data[pi + i - fi];
            for j in fi..i {
                let dj = self.data[self.ptr[j + 1] - 1];
                let g = self.data[pi + j - fi];
                let l = g / dj;
                d -= g * l;
                self.data[pi + j - fi] = l;
            }
            if d <= 1e-14 * scale || !d.is_finite() {
                return Err(NotPositiveDefinite { row: i, pivot: d });
            }
            self.data[pi + i - fi] = d;
        }
        self.factored = true;
        Ok(())
    }

    /// Solves A x = b in place using the factorisation.
    pub fn solve(&self, b: &mut [f64]) {
        assert!(self.factored, "call factor() first");
        let n = self.n();
        assert_eq!(b.len(), n);
        for i in 0..n {
            let fi = self.first[i];
            let row = &self.data[self.ptr[i]..self.ptr[i + 1] - 1];
            let s: f64 = row.iter().zip(&b[fi..i]).map(|(l, y)| l * y).sum();
            b[i] -= s;
        }
        for i in 0..n {
            b[i] /= self.data[self.ptr[i + 1] - 1];
        }
        for i in (0..n).rev() {
            let fi = self.first[i];
            let xi = b[i];
            let row = &self.data[self.ptr[i]..self.ptr[i + 1] - 1];
            for (k, l) in row.iter().enumerate() {
                b[fi + k] -= l * xi;
            }
        }
    }
}

/// Reverse Cuthill–McKee ordering of a graph given as adjacency lists
/// (Cuthill & McKee, *Proc. 24th ACM Nat. Conf.* (1969); George & Liu,
/// *Computer Solution of Large Sparse Positive Definite Systems*,
/// Prentice-Hall 1981, §4.3), started from a pseudo-peripheral node found
/// by repeated breadth-first search. Returns `order[k]` = the vertex placed
/// k-th. Ties are broken by vertex index, so the result is deterministic.
pub fn rcm_order(adj: &[Vec<usize>]) -> Vec<usize> {
    let n = adj.len();
    let mut visited = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let bfs_levels = |start: usize, visited: &[bool]| -> (Vec<usize>, usize) {
        let mut level = vec![usize::MAX; n];
        level[start] = 0;
        let mut queue = std::collections::VecDeque::from([start]);
        let mut last = start;
        while let Some(v) = queue.pop_front() {
            last = v;
            for &w in &adj[v] {
                if !visited[w] && level[w] == usize::MAX {
                    level[w] = level[v] + 1;
                    queue.push_back(w);
                }
            }
        }
        let ecc = level[last];
        (level, ecc)
    };
    for seed in 0..n {
        if visited[seed] {
            continue;
        }
        // Pseudo-peripheral start (George & Liu 1981, §4.3.2).
        let mut start = seed;
        let (mut level, mut ecc) = bfs_levels(start, &visited);
        loop {
            let cand = (0..n)
                .filter(|&v| level[v] == ecc)
                .min_by_key(|&v| (adj[v].len(), v))
                .unwrap_or(start);
            let (l2, e2) = bfs_levels(cand, &visited);
            if e2 > ecc {
                start = cand;
                level = l2;
                ecc = e2;
            } else {
                break;
            }
        }
        let comp_start = order.len();
        visited[start] = true;
        order.push(start);
        let mut head = comp_start;
        while head < order.len() {
            let v = order[head];
            head += 1;
            let mut nb: Vec<usize> = adj[v].iter().copied().filter(|&w| !visited[w]).collect();
            nb.sort_by_key(|&w| (adj[w].len(), w));
            nb.dedup();
            for w in nb {
                if !visited[w] {
                    visited[w] = true;
                    order.push(w);
                }
            }
        }
        order[comp_start..].reverse();
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_spd_tridiagonal_and_matches_matvec() {
        let n: usize = 50;
        let first: Vec<usize> = (0..n).map(|i| i.saturating_sub(1)).collect();
        let mut a = Skyline::new(first);
        for i in 0..n {
            a.add(i, i, 2.0);
            if i > 0 {
                a.add(i, i - 1, -1.0);
            }
        }
        let x_true: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin()).collect();
        let mut b = a.mul(&x_true);
        a.factor().unwrap();
        a.solve(&mut b);
        for (x, y) in b.iter().zip(&x_true) {
            assert!((x - y).abs() < 1e-11);
        }
    }

    #[test]
    fn detects_singular_matrix() {
        let mut a = Skyline::new(vec![0, 0]);
        a.add(0, 0, 1.0);
        a.add(1, 0, -1.0);
        a.add(1, 1, 1.0);
        assert!(a.factor().is_err());
    }
}
