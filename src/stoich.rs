//! Stoichiometric matrix (sparse, `sprs`) and linear-algebra helpers (`nalgebra`).

use crate::model::Pathway;
use nalgebra::{DMatrix, DVector};
use sprs::{CsMat, TriMat};

/// Stoichiometric matrix `S` (rows = species, columns = reactions); products are positive,
/// reactants negative. Boundary species are left out (they are not mass balanced).
#[derive(Debug, Clone)]
pub struct StoichMatrix {
    pub species: Vec<String>,
    pub reactions: Vec<String>,
    pub matrix: CsMat<f64>,
}

impl StoichMatrix {
    pub fn from_pathway(p: &Pathway) -> StoichMatrix {
        // only species that actually take part in a reaction as substrate/product become rows
        let participants: std::collections::HashSet<&str> = p
            .reactions
            .iter()
            .flat_map(|r| r.reactants.iter().chain(&r.products))
            .map(|s| s.entity.as_str())
            .collect();
        let species: Vec<String> = p
            .entities
            .iter()
            .filter(|e| !e.boundary && participants.contains(e.id.as_str()))
            .map(|e| e.id.clone())
            .collect();
        let row: std::collections::HashMap<&str, usize> =
            species.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
        let reactions: Vec<String> = p.reactions.iter().map(|r| r.id.clone()).collect();
        let mut tri = TriMat::new((species.len(), reactions.len()));
        for (j, r) in p.reactions.iter().enumerate() {
            for (list, sign) in [(&r.reactants, -1.0), (&r.products, 1.0)] {
                for s in list {
                    if let Some(&i) = row.get(s.entity.as_str()) {
                        tri.add_triplet(i, j, sign * s.stoichiometry);
                    }
                }
            }
        }
        StoichMatrix { species, reactions, matrix: tri.to_csc() }
    }

    pub fn shape(&self) -> (usize, usize) {
        (self.matrix.rows(), self.matrix.cols())
    }

    /// Dense copy as `nalgebra` matrix.
    pub fn to_dense(&self) -> DMatrix<f64> {
        let (m, n) = self.shape();
        let mut d = DMatrix::zeros(m, n);
        for (&v, (i, j)) in self.matrix.iter() {
            d[(i, j)] += v;
        }
        d
    }

    /// Numerical rank (SVD based).
    pub fn rank(&self) -> usize {
        let d = self.to_dense();
        if d.nrows() == 0 || d.ncols() == 0 {
            return 0;
        }
        d.rank(1e-9)
    }

    /// Orthonormal basis of the (right) null space: steady-state flux modes `S v = 0`.
    /// Each column is one basis vector over `self.reactions`.
    pub fn null_space(&self) -> DMatrix<f64> {
        null_space(&self.to_dense())
    }

    /// Basis of the left null space (`Sᵀ y = 0`): conservation relations between species.
    /// Each column is one basis vector over `self.species`.
    pub fn conservation_relations(&self) -> DMatrix<f64> {
        null_space(&self.to_dense().transpose())
    }

    /// Net production rate of every species for a flux vector: `S v`.
    pub fn net_rates(&self, flux: &[f64]) -> Vec<f64> {
        let v = DVector::from_column_slice(flux);
        (self.to_dense() * v).iter().copied().collect()
    }
}

/// Null space of `a` via the eigen-decomposition of `aᵀa` (adequate for pathway-sized models).
pub fn null_space(a: &DMatrix<f64>) -> DMatrix<f64> {
    let n = a.ncols();
    if n == 0 {
        return DMatrix::zeros(0, 0);
    }
    if a.nrows() == 0 {
        return DMatrix::identity(n, n);
    }
    let gram = a.transpose() * a;
    let eig = gram.symmetric_eigen();
    let scale = eig.eigenvalues.iter().cloned().fold(0.0_f64, f64::max).max(1.0);
    let cols: Vec<usize> = (0..n).filter(|&i| eig.eigenvalues[i].abs() < 1e-9 * scale).collect();
    let mut out = DMatrix::zeros(n, cols.len());
    for (k, &c) in cols.iter().enumerate() {
        out.set_column(k, &eig.eigenvectors.column(c));
    }
    out
}
