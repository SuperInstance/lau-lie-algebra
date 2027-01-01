#![doc = include_str!("../README.md")]
#![allow(clippy::needless_range_loop, clippy::ptr_arg, clippy::unnecessary_cast)]

use serde::{Deserialize, Serialize};

/// Dense matrix for linear algebra support.
#[derive(Deserialize)]
struct RawMatrix {
    rows: usize,
    cols: usize,
    data: Vec<Vec<f64>>,
}

impl TryFrom<RawMatrix> for DenseMatrix {
    type Error = String;
    fn try_from(r: RawMatrix) -> Result<Self, String> {
        if r.data.len() != r.rows || r.data.iter().any(|row| row.len() != r.cols) {
            return Err("matrix data does not match its shape".into());
        }
        Ok(Self {
            rows: r.rows,
            cols: r.cols,
            data: r.data,
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(try_from = "RawMatrix")]
pub struct DenseMatrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<Vec<f64>>,
}

impl DenseMatrix {
    pub fn identity(n: usize) -> Self {
        let mut data = vec![vec![0.0; n]; n];
        for i in 0..n {
            data[i][i] = 1.0;
        }
        Self {
            rows: n,
            cols: n,
            data,
        }
    }

    pub fn zero(r: usize, c: usize) -> Self {
        Self {
            rows: r,
            cols: c,
            data: vec![vec![0.0; c]; r],
        }
    }

    pub fn from_vec(data: Vec<Vec<f64>>) -> Self {
        let rows = data.len();
        let cols = if rows > 0 { data[0].len() } else { 0 };
        Self { rows, cols, data }
    }

    /// Matrix product; all NaN if the shapes do not fit.
    pub fn multiply(&self, other: &DenseMatrix) -> DenseMatrix {
        if self.cols != other.rows || !self.well_formed() || !other.well_formed() {
            return Self::unknown(self.rows, other.cols);
        }
        let mut result = vec![vec![0.0; other.cols]; self.rows];
        for i in 0..self.rows {
            for j in 0..other.cols {
                result[i][j] = (0..self.cols)
                    .map(|k| self.data[i][k] * other.data[k][j])
                    .sum();
            }
        }
        DenseMatrix {
            rows: self.rows,
            cols: other.cols,
            data: result,
        }
    }

    fn well_formed(&self) -> bool {
        self.data.len() == self.rows && self.data.iter().all(|r| r.len() == self.cols)
    }

    fn unknown(rows: usize, cols: usize) -> Self {
        DenseMatrix {
            rows,
            cols,
            data: vec![vec![f64::NAN; cols]; rows],
        }
    }

    pub fn add(&self, other: &DenseMatrix) -> DenseMatrix {
        if (self.rows, self.cols) != (other.rows, other.cols)
            || !self.well_formed()
            || !other.well_formed()
        {
            return Self::unknown(self.rows, self.cols);
        }
        let data = self
            .data
            .iter()
            .zip(&other.data)
            .map(|(r1, r2)| r1.iter().zip(r2).map(|(a, b)| a + b).collect())
            .collect();
        DenseMatrix::from_vec(data)
    }

    pub fn scale(&self, s: f64) -> DenseMatrix {
        let data = self
            .data
            .iter()
            .map(|r| r.iter().map(|&v| v * s).collect())
            .collect();
        DenseMatrix::from_vec(data)
    }

    /// Sum of the diagonal; NaN if not square.
    pub fn trace(&self) -> f64 {
        if self.rows != self.cols || !self.well_formed() {
            return f64::NAN;
        }
        (0..self.rows).map(|i| self.data[i][i]).sum()
    }

    /// Determinant by elimination with partial pivoting; NaN if not square.
    pub fn determinant(&self) -> f64 {
        if self.rows != self.cols || !self.well_formed() {
            return f64::NAN;
        }
        let mut m = self.data.clone();
        let mut det = 1.0;
        for c in 0..self.rows {
            let p = (c..self.rows)
                .max_by(|&a, &b| m[a][c].abs().total_cmp(&m[b][c].abs()))
                .unwrap_or(c);
            if m[p][c] == 0.0 {
                return 0.0;
            }
            if p != c {
                m.swap(p, c);
                det = -det;
            }
            det *= m[c][c];
            for r in c + 1..self.rows {
                let f = m[r][c] / m[c][c];
                for j in c..self.rows {
                    m[r][j] -= f * m[c][j];
                }
            }
        }
        det
    }

    pub fn transpose(&self) -> DenseMatrix {
        let data = (0..self.cols)
            .map(|j| (0..self.rows).map(|i| self.get(i, j)).collect())
            .collect();
        DenseMatrix::from_vec(data)
    }

    pub fn commutator(&self, other: &DenseMatrix) -> DenseMatrix {
        self.multiply(other).add(&other.multiply(self).scale(-1.0))
    }

    /// Entry (i, j); NaN outside the matrix.
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data
            .get(i)
            .and_then(|r| r.get(j))
            .copied()
            .unwrap_or(f64::NAN)
    }

    /// Set entry (i, j). Returns false, changing nothing, outside the matrix.
    pub fn set(&mut self, i: usize, j: usize, v: f64) -> bool {
        match self.data.get_mut(i).and_then(|r| r.get_mut(j)) {
            Some(x) => {
                *x = v;
                true
            }
            None => false,
        }
    }
}

/// A Lie algebra with structure constants.
/// C\[i\]\[j\]\[k\] is defined so that \[e_i, e_j\] = Σ_k C\[i\]\[j\]\[k\] e_k.
/// Structure constants must satisfy antisymmetry C\[i\]\[j\]\[k\] = -C\[j\]\[i\]\[k\].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LieAlgebra {
    pub name: String,
    pub dimension: usize,
    pub basis: Vec<String>,
    pub structure_constants: Vec<Vec<Vec<f64>>>,
}

/// Largest dimension that is computed with.
pub const MAX_DIMENSION: usize = 128;

impl LieAlgebra {
    /// The structure constants have the right shape, are finite, and the
    /// dimension is at most `MAX_DIMENSION`. Checks on anything else give
    /// `false` or NaN.
    pub fn well_formed(&self) -> bool {
        let n = self.dimension;
        n <= MAX_DIMENSION
            && self.structure_constants.len() == n
            && self.structure_constants.iter().all(|a| {
                a.len() == n
                    && a.iter()
                        .all(|b| b.len() == n && b.iter().all(|v| v.is_finite()))
            })
    }

    fn unknown_subspace(&self) -> Vec<Vec<f64>> {
        vec![vec![f64::NAN; self.dimension.min(MAX_DIMENSION)]]
    }

    pub fn new(name: &str, basis: Vec<String>, structure_constants: Vec<Vec<Vec<f64>>>) -> Self {
        let dim = basis.len();
        Self {
            name: name.to_string(),
            dimension: dim,
            basis,
            structure_constants,
        }
    }

    /// Compute \[Σaᵢeᵢ, Σbⱼeⱼ\] via structure constants.
    pub fn bracket(&self, a: &[f64], b: &[f64]) -> Vec<f64> {
        if !self.well_formed() || a.len() != self.dimension || b.len() != self.dimension {
            return vec![f64::NAN; self.dimension.min(MAX_DIMENSION)];
        }
        let mut result = vec![0.0; self.dimension];
        for i in 0..self.dimension {
            for j in 0..self.dimension {
                if a[i] == 0.0 || b[j] == 0.0 {
                    continue;
                }
                for k in 0..self.dimension {
                    result[k] += a[i] * b[j] * self.structure_constants[i][j][k];
                }
            }
        }
        result
    }

    pub fn verify_antisymmetry(&self) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-10;
        for i in 0..self.dimension {
            for j in 0..self.dimension {
                for k in 0..self.dimension {
                    if (self.structure_constants[i][j][k] + self.structure_constants[j][i][k]).abs()
                        > eps
                    {
                        return false;
                    }
                }
            }
        }
        true
    }

    pub fn verify_jacobi(&self) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-8;
        let n = self.dimension;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    // [eᵢ,[eⱼ,eₖ]] + [eⱼ,[eₖ,eᵢ]] + [eₖ,[eᵢ,eⱼ]] = 0
                    for m in 0..n {
                        let mut sum = 0.0;
                        for l in 0..n {
                            sum += self.structure_constants[i][l][m]
                                * self.structure_constants[j][k][l];
                            sum += self.structure_constants[j][l][m]
                                * self.structure_constants[k][i][l];
                            sum += self.structure_constants[k][l][m]
                                * self.structure_constants[i][j][l];
                        }
                        if sum.abs() > eps {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    pub fn is_abelian(&self) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-10;
        for i in 0..self.dimension {
            for j in 0..self.dimension {
                for k in 0..self.dimension {
                    if self.structure_constants[i][j][k].abs() > eps {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Center: {x : \[x,y\]=0 for all y}
    pub fn center(&self) -> Vec<Vec<f64>> {
        if !self.well_formed() {
            return self.unknown_subspace();
        }
        let eps = 1e-10;
        let n = self.dimension;
        // x is central iff ad(x) = 0 iff Σₖ xₖ C[k][j][i] = 0 for all i,j
        // This gives a system of linear equations for x.
        // Collect all equations: Σₖ xₖ C[k][j][i] = 0
        let mut equations = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let mut eq = vec![0.0; n];
                for k in 0..n {
                    eq[k] = self.structure_constants[k][j][i];
                }
                if eq.iter().any(|&v| v.abs() > eps) {
                    equations.push(eq);
                }
            }
        }
        // Find the null space of this equation system
        row_null_space(&equations, n, eps)
    }

    /// Derived algebra: span of {\[x,y\]}
    pub fn derived_algebra(&self) -> Vec<Vec<f64>> {
        if !self.well_formed() {
            return self.unknown_subspace();
        }
        let eps = 1e-10;
        let n = self.dimension;
        let mut generators = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let br = self.bracket(&unit_vec(i, n), &unit_vec(j, n));
                if br.iter().any(|&v| v.abs() > eps) {
                    generators.push(br);
                }
            }
        }
        row_span(&generators, n, eps)
    }

    /// Is solvable (derived series terminates within max_depth steps)?
    pub fn is_solvable(&self, max_depth: usize) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-10;
        let n = self.dimension;
        let mut current = self.derived_algebra();
        for _ in 0..max_depth {
            if current.is_empty() || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps)) {
                return true;
            }
            let mut new_gens = Vec::new();
            for a in &current {
                for b in &current {
                    let br = self.bracket(a, b);
                    if br.iter().any(|&v| v.abs() > eps) {
                        new_gens.push(br);
                    }
                }
            }
            let next = row_span(&new_gens, n, eps);
            if next.len() == current.len() {
                let mut combined = current.clone();
                combined.extend(next.clone());
                if row_span(&combined, n, eps).len() == current.len() {
                    return current.is_empty()
                        || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps));
                }
            }
            current = next;
        }
        current.is_empty() || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps))
    }

    /// Is nilpotent (lower central series terminates within max_depth)?
    pub fn is_nilpotent(&self, max_depth: usize) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-10;
        let n = self.dimension;
        let mut current = self.derived_algebra();
        for _ in 0..max_depth {
            if current.is_empty() || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps)) {
                return true;
            }
            let mut new_gens = Vec::new();
            for i in 0..n {
                let ei = unit_vec(i, n);
                for b in &current {
                    let br = self.bracket(&ei, b);
                    if br.iter().any(|&v| v.abs() > eps) {
                        new_gens.push(br);
                    }
                }
            }
            let next = row_span(&new_gens, n, eps);
            if next.len() == current.len() {
                let mut combined = current.clone();
                combined.extend(next.clone());
                if row_span(&combined, n, eps).len() == current.len() {
                    return current.is_empty()
                        || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps));
                }
            }
            current = next;
        }
        current.is_empty() || current.iter().all(|v| v.iter().all(|&x| x.abs() < eps))
    }

    /// Killing form κ(x,y) = tr(ad(x)∘ad(y))
    pub fn killing_form(&self) -> DenseMatrix {
        if !self.well_formed() {
            return DenseMatrix::unknown(0, 0);
        }
        let n = self.dimension;
        let mut kf = DenseMatrix::zero(n, n);
        for i in 0..n {
            let ad_i = self.adjoint_matrix(&unit_vec(i, n));
            for j in 0..n {
                let ad_j = self.adjoint_matrix(&unit_vec(j, n));
                let prod = ad_i.multiply(&ad_j);
                kf.set(i, j, prod.trace());
            }
        }
        kf
    }

    /// Cartan's criterion: the Killing form is non-degenerate (numerically).
    /// False if these are not the constants of a Lie algebra.
    pub fn is_semisimple(&self) -> bool {
        if !self.verify_antisymmetry() || !self.verify_jacobi() {
            return false;
        }
        let kf = self.killing_form();
        row_span(&kf.data, self.dimension, 1e-10).len() == self.dimension
    }

    /// ad(x) as matrix: (ad(x))ᵢⱼ = Σₖ xₖ Cₖⱼᵢ
    /// This means: ad(x) * e_j = Σᵢ (Σₖ xₖ Cₖⱼᵢ) eᵢ = \[x, eⱼ\]
    pub fn adjoint_matrix(&self, x: &[f64]) -> DenseMatrix {
        if !self.well_formed() {
            return DenseMatrix::unknown(0, 0);
        }
        let n = self.dimension;
        if x.len() != n {
            return DenseMatrix::unknown(n, n);
        }
        let mut mat = DenseMatrix::zero(n, n);
        for i in 0..n {
            for j in 0..n {
                let mut val = 0.0;
                for k in 0..n {
                    val += x[k] * self.structure_constants[k][j][i];
                }
                mat.set(i, j, val);
            }
        }
        mat
    }
}

// ── Helper: complete antisymmetric structure constants ──

fn antisymmetrize(c: &mut Vec<Vec<Vec<f64>>>) {
    let n = c.len();
    // Collect all non-zero positions first
    let mut entries: Vec<(usize, usize, usize, f64)> = Vec::new();
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                if c[i][j][k].abs() > 1e-15 {
                    entries.push((i, j, k, c[i][j][k]));
                }
            }
        }
    }
    // Now set antisymmetric counterparts
    for (i, j, k, v) in entries {
        c[j][i][k] = -v;
    }
}

// ── Classical Lie Algebras ──

/// sl(2,ℝ): basis {e,h,f}, \[h,e\]=2e, \[h,f\]=-2f, \[e,f\]=h
pub fn sl2() -> LieAlgebra {
    let n = 3;
    let mut c = vec![vec![vec![0.0; n]; n]; n];
    // [e,f] = h → C[0][2][1] = 1
    c[0][2][1] = 1.0;
    // [h,e] = 2e → C[1][0][0] = 2
    c[1][0][0] = 2.0;
    // [h,f] = -2f → C[1][2][2] = -2
    c[1][2][2] = -2.0;
    antisymmetrize(&mut c);

    LieAlgebra::new("sl(2)", vec!["e".into(), "h".into(), "f".into()], c)
}

/// so(3): \[L₁,L₂\]=L₃, \[L₂,L₃\]=L₁, \[L₃,L₁\]=L₂
pub fn so3() -> LieAlgebra {
    let n = 3;
    let mut c = vec![vec![vec![0.0; n]; n]; n];
    c[0][1][2] = 1.0;
    c[1][2][0] = 1.0;
    c[2][0][1] = 1.0;
    antisymmetrize(&mut c);
    LieAlgebra::new("so(3)", vec!["L1".into(), "L2".into(), "L3".into()], c)
}

/// Stands for an algebra above `MAX_DIMENSION`: not well formed, so every
/// check on it is `false` or NaN.
fn too_large(dimension: usize) -> LieAlgebra {
    LieAlgebra {
        name: "too large".into(),
        dimension,
        basis: Vec::new(),
        structure_constants: Vec::new(),
    }
}

/// Heisenberg algebra of dimension 2n+1
pub fn heisenberg(n: usize) -> LieAlgebra {
    let size = n.saturating_mul(2).saturating_add(1);
    if size > MAX_DIMENSION {
        return too_large(size);
    }
    let dim = 2 * n + 1;
    let mut basis_names = Vec::new();
    for i in 0..n {
        basis_names.push(format!("x{}", i));
    }
    for i in 0..n {
        basis_names.push(format!("y{}", i));
    }
    basis_names.push("z".into());

    let mut c = vec![vec![vec![0.0; dim]; dim]; dim];
    // [xᵢ, yⱼ] = δᵢⱼ z
    for i in 0..n {
        c[i][n + i][dim - 1] = 1.0;
    }
    antisymmetrize(&mut c);
    LieAlgebra::new(&format!("heisenberg({})", n), basis_names, c)
}

/// gl(n) — general linear Lie algebra
pub fn gl(n: usize) -> LieAlgebra {
    let size = n.saturating_mul(n);
    if size > MAX_DIMENSION {
        return too_large(size);
    }
    let dim = n * n;
    let mut basis_names = Vec::new();
    for i in 0..n {
        for j in 0..n {
            basis_names.push(format!("E{}{}", i, j));
        }
    }
    let mut c = vec![vec![vec![0.0; dim]; dim]; dim];
    for ij in 0..dim {
        let i = ij / n;
        let j = ij % n;
        for kl in 0..dim {
            let k = kl / n;
            let l = kl % n;
            if j == k {
                let il = i * n + l;
                c[ij][kl][il] += 1.0;
            }
            if l == i {
                let kj = k * n + j;
                c[ij][kl][kj] -= 1.0;
            }
        }
    }
    LieAlgebra::new(&format!("gl({})", n), basis_names, c)
}

/// Strictly upper triangular matrices — nilpotent
pub fn upper_triangular(n: usize) -> LieAlgebra {
    let size = n.saturating_mul(n.saturating_sub(1)) / 2;
    if size > MAX_DIMENSION {
        return too_large(size);
    }
    let mut pairs = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }
    let dim = pairs.len();
    let basis_names: Vec<String> = pairs.iter().map(|(i, j)| format!("E{}{}", i, j)).collect();
    let mut idx_map = std::collections::HashMap::new();
    for (idx, &(i, j)) in pairs.iter().enumerate() {
        idx_map.insert((i, j), idx);
    }

    let mut c = vec![vec![vec![0.0; dim]; dim]; dim];
    for a in 0..dim {
        let (i, j) = pairs[a];
        for b in 0..dim {
            let (k, l) = pairs[b];
            if j == k {
                if let Some(&idx) = idx_map.get(&(i, l)) {
                    c[a][b][idx] += 1.0;
                }
            }
            if l == i {
                if let Some(&idx) = idx_map.get(&(k, j)) {
                    c[a][b][idx] -= 1.0;
                }
            }
        }
    }
    LieAlgebra::new(&format!("upper_triangular({})", n), basis_names, c)
}

/// ℝ³ with cross product bracket: isomorphic to so(3)
pub fn cross_product_lie() -> LieAlgebra {
    let n = 3;
    let mut c = vec![vec![vec![0.0; n]; n]; n];
    c[0][1][2] = 1.0;
    c[1][2][0] = 1.0;
    c[2][0][1] = 1.0;
    antisymmetrize(&mut c);
    LieAlgebra::new(
        "cross_product(R³)",
        vec!["e1".into(), "e2".into(), "e3".into()],
        c,
    )
}

// ── LieRepresentation ──

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LieRepresentation {
    pub algebra: LieAlgebra,
    pub dimension: usize,
    pub rho: Vec<DenseMatrix>,
}

impl LieRepresentation {
    /// One finite `dimension` by `dimension` matrix per basis element.
    pub fn well_formed(&self) -> bool {
        self.algebra.well_formed()
            && self.rho.len() == self.algebra.dimension
            && self.rho.iter().all(|m| {
                m.rows == self.dimension
                    && m.cols == self.dimension
                    && m.well_formed()
                    && m.data.iter().flatten().all(|v| v.is_finite())
            })
    }

    fn same_algebra(&self, other: &Self) -> bool {
        self.well_formed()
            && other.well_formed()
            && self.algebra.structure_constants == other.algebra.structure_constants
    }

    /// Stands for a combination that does not exist: not well formed.
    fn none(&self) -> Self {
        LieRepresentation {
            algebra: self.algebra.clone(),
            dimension: 0,
            rho: Vec::new(),
        }
    }

    pub fn new(algebra: LieAlgebra, dimension: usize, rho: Vec<DenseMatrix>) -> Self {
        Self {
            algebra,
            dimension,
            rho,
        }
    }

    /// ρ(\[X,Y\]) = ρ(X)ρ(Y) - ρ(Y)ρ(X)
    pub fn verify_homomorphism(&self) -> bool {
        if !self.well_formed() {
            return false;
        }
        let eps = 1e-8;
        let n = self.algebra.dimension;
        for i in 0..n {
            for j in 0..n {
                let lhs = self.rho[i].commutator(&self.rho[j]);
                // Compute ρ([eᵢ,eⱼ])
                let mut rhs = DenseMatrix::zero(self.dimension, self.dimension);
                for k in 0..n {
                    let c = self.algebra.structure_constants[i][j][k];
                    if c.abs() > eps {
                        rhs = rhs.add(&self.rho[k].scale(c));
                    }
                }
                for r in 0..self.dimension {
                    for c in 0..self.dimension {
                        if (lhs.data[r][c] - rhs.data[r][c]).abs() > eps {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    pub fn character(&self, element: &[f64]) -> f64 {
        if !self.well_formed() || element.len() != self.algebra.dimension {
            return f64::NAN;
        }
        let mut mat = DenseMatrix::zero(self.dimension, self.dimension);
        for (i, &coeff) in element.iter().enumerate() {
            mat = mat.add(&self.rho[i].scale(coeff));
        }
        mat.trace()
    }

    /// Irreducible over the complex numbers, by Burnside's theorem: the
    /// matrices and the identity generate every `n` by `n` matrix. A real
    /// representation that only splits over C (a plane rotation) counts as
    /// reducible. `false` also when it is not checked: malformed input or a
    /// dimension of 0 or above 16.
    pub fn is_irreducible(&self) -> bool {
        let n = self.dimension;
        if !(1..=16).contains(&n) || !self.well_formed() {
            return false;
        }
        // orthonormal basis of the algebra generated, grown by left products
        let mut basis: Vec<Vec<f64>> = Vec::new();
        let mut queue = vec![DenseMatrix::identity(n)];
        while let Some(m) = queue.pop() {
            let mut v: Vec<f64> = m.data.concat();
            let size = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            for _ in 0..2 {
                for b in &basis {
                    let along = dot_product(b, &v);
                    v.iter_mut().zip(b).for_each(|(x, y)| *x -= along * y);
                }
            }
            let left = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if left.is_nan() || left <= 1e-9 * size {
                continue;
            }
            v.iter_mut().for_each(|x| *x /= left);
            let kept = DenseMatrix::from_vec(v.chunks(n).map(<[f64]>::to_vec).collect());
            basis.push(v);
            if basis.len() == n * n {
                return true;
            }
            queue.extend(self.rho.iter().map(|g| g.multiply(&kept)));
        }
        false
    }

    pub fn direct_sum(&self, other: &LieRepresentation) -> LieRepresentation {
        if !self.same_algebra(other) {
            return self.none();
        }
        let new_dim = self.dimension + other.dimension;
        let rho: Vec<DenseMatrix> = self
            .rho
            .iter()
            .zip(&other.rho)
            .map(|(a, b)| {
                let mut m = DenseMatrix::zero(new_dim, new_dim);
                for i in 0..self.dimension {
                    for j in 0..self.dimension {
                        m.data[i][j] = a.data[i][j];
                    }
                }
                for i in 0..other.dimension {
                    for j in 0..other.dimension {
                        m.data[self.dimension + i][self.dimension + j] = b.data[i][j];
                    }
                }
                m
            })
            .collect();
        LieRepresentation::new(self.algebra.clone(), new_dim, rho)
    }

    pub fn tensor_product(&self, other: &LieRepresentation) -> LieRepresentation {
        let too_big = self.dimension.saturating_mul(other.dimension) > 1024;
        if !self.same_algebra(other) || too_big {
            return self.none();
        }
        let new_dim = self.dimension * other.dimension;
        let rho: Vec<DenseMatrix> = self
            .rho
            .iter()
            .zip(&other.rho)
            .map(|(a, b)| {
                let i1 = DenseMatrix::identity(self.dimension);
                let i2 = DenseMatrix::identity(other.dimension);
                let term1 = kronecker(a, &i2);
                let term2 = kronecker(&i1, b);
                term1.add(&term2)
            })
            .collect();
        LieRepresentation::new(self.algebra.clone(), new_dim, rho)
    }
}

fn kronecker(a: &DenseMatrix, b: &DenseMatrix) -> DenseMatrix {
    let r = a.rows * b.rows;
    let c = a.cols * b.cols;
    let mut data = vec![vec![0.0; c]; r];
    for i1 in 0..a.rows {
        for j1 in 0..a.cols {
            for i2 in 0..b.rows {
                for j2 in 0..b.cols {
                    data[i1 * b.rows + i2][j1 * b.cols + j2] = a.data[i1][j1] * b.data[i2][j2];
                }
            }
        }
    }
    DenseMatrix::from_vec(data)
}

// ── ExponentialMap ──

pub struct ExponentialMap;

impl ExponentialMap {
    pub fn exp_of(algebra: &LieAlgebra, x: &[f64], terms: usize) -> DenseMatrix {
        let ad_x = algebra.adjoint_matrix(x);
        let n = ad_x.rows;
        let mut result = DenseMatrix::identity(n);
        let mut power = DenseMatrix::identity(n);
        let mut factorial = 1.0;
        for k in 1..=terms.min(170) {
            power = power.multiply(&ad_x);
            factorial *= k as f64;
            result = result.add(&power.scale(1.0 / factorial));
        }
        result
    }

    /// BCH formula to order 3
    pub fn baker_campbell_hausdorff(algebra: &LieAlgebra, x: &[f64], y: &[f64]) -> Vec<f64> {
        let n = algebra.dimension;
        let xy = algebra.bracket(x, y);
        let x_xy = algebra.bracket(x, &xy);
        let y_xy = algebra.bracket(y, &xy);

        let mut z = vec![0.0; n.min(xy.len())];
        for i in 0..z.len().min(x.len()).min(y.len()) {
            z[i] = x[i] + y[i] + 0.5 * xy[i] + x_xy[i] / 12.0 - y_xy[i] / 12.0;
        }
        z
    }
}

// ── Root Systems & Dynkin ──

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RootSystem {
    pub roots: Vec<Vec<f64>>,
    pub simple_roots: Vec<Vec<f64>>,
}

impl RootSystem {
    /// a_ij = 2 (α_i, α_j) / (α_i, α_i). NaN for a zero root or roots of
    /// different lengths of coordinates.
    pub fn cartan_matrix(&self) -> DenseMatrix {
        let n = self.simple_roots.len();
        let mut cm = DenseMatrix::zero(n, n);
        for i in 0..n {
            for j in 0..n {
                let (a, b) = (&self.simple_roots[i], &self.simple_roots[j]);
                let value = if a.len() == b.len() {
                    2.0 * dot_product(a, b) / dot_product(a, a)
                } else {
                    f64::NAN
                };
                cm.set(i, j, value);
            }
        }
        cm
    }

    /// Edges carry a_ij·a_ji (1, 2 or 3). A pair that cannot occur between
    /// simple roots gets `u32::MAX`, which classifies as `Unknown`.
    pub fn dynkin_diagram(&self) -> DynkinDiagram {
        let cm = self.cartan_matrix();
        let n = self.simple_roots.len();
        let whole = |v: f64| v <= 1e-9 && (v - v.round()).abs() < 1e-9;
        let mut edges = Vec::new();
        for i in 0..n {
            // A zero or non-finite root has no length, so no diagram.
            if (cm.data[i][i] - 2.0).abs() > 1e-9 || cm.data[i][i].is_nan() {
                edges.push((i, i, u32::MAX));
            }
            for j in (i + 1)..n {
                let (a, b) = (cm.data[i][j], cm.data[j][i]);
                let product = (a * b).round();
                if !(whole(a) && whole(b) && product <= 3.0) {
                    edges.push((i, j, u32::MAX));
                } else if product != 0.0 {
                    edges.push((i, j, product as u32));
                }
            }
        }
        DynkinDiagram { nodes: n, edges }
    }

    /// The type of the simple roots. Unlike the diagram alone this tells C from
    /// B: in C the root at the end of the double bond is the long one.
    pub fn dynkin_type(&self) -> DynkinType {
        let diagram = self.dynkin_diagram();
        let kind = diagram.classify();
        let DynkinType::B(n) = kind else {
            return kind;
        };
        let degree = |v| {
            let ends = diagram.edges.iter().filter(|e| e.0 == v || e.1 == v);
            ends.count()
        };
        let long_leaf = diagram.edges.iter().filter(|e| e.2 == 2).any(|&(i, j, _)| {
            let (leaf, inner) = if degree(i) == 1 { (i, j) } else { (j, i) };
            let cm = self.cartan_matrix();
            cm.data[leaf][inner].abs() < cm.data[inner][leaf].abs()
        });
        if n >= 3 && long_leaf {
            DynkinType::C(n)
        } else {
            kind
        }
    }

    pub fn positive_roots(&self) -> Vec<Vec<f64>> {
        // Positive roots: those where the first nonzero component is positive
        let eps = 1e-10;
        self.roots
            .iter()
            .filter(|r| {
                for &v in r.iter() {
                    if v.abs() > eps {
                        return v > eps;
                    }
                }
                false
            })
            .cloned()
            .collect()
    }

    /// Order of the Weyl group; 0 if the type is unknown or the order does not
    /// fit in a `usize`.
    pub fn weyl_group_size(&self) -> usize {
        let factorial = |n: usize| (1..=n).try_fold(1usize, usize::checked_mul);
        let times_two_to = |n: usize, f: usize| {
            let p = u32::try_from(n).ok().and_then(|n| 2usize.checked_pow(n))?;
            f.checked_mul(p)
        };
        match self.dynkin_type() {
            DynkinType::A(n) => factorial(n.saturating_add(1)),
            DynkinType::B(n) | DynkinType::C(n) => factorial(n).and_then(|f| times_two_to(n, f)),
            DynkinType::D(n) => factorial(n).and_then(|f| times_two_to(n - 1, f)),
            DynkinType::E(6) => Some(51840),
            DynkinType::E(7) => Some(2903040),
            DynkinType::E(8) => Some(696729600),
            DynkinType::F4 => Some(1152),
            DynkinType::G2 => Some(12),
            DynkinType::E(_) | DynkinType::Unknown => None,
        }
        .unwrap_or(0)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DynkinDiagram {
    pub nodes: usize,
    pub edges: Vec<(usize, usize, u32)>,
}

impl DynkinDiagram {
    /// Classify a connected diagram, whatever the order of its nodes. Edge
    /// weights are 1, 2 or 3. B and C have the same diagram and give `B`.
    pub fn classify(&self) -> DynkinType {
        let n = self.nodes;
        if n == 0 || n > 10_000 || self.edges.len() != n - 1 {
            return DynkinType::Unknown;
        }
        let mut next = vec![Vec::new(); n];
        for &(i, j, m) in &self.edges {
            if i >= n || j >= n || i == j || !(1..=3).contains(&m) {
                return DynkinType::Unknown;
            }
            next[i].push((j, m));
            next[j].push((i, m));
        }
        // with n-1 edges, connected means a tree
        let mut seen = vec![false; n];
        let mut stack = vec![0];
        while let Some(v) = stack.pop() {
            if !std::mem::replace(&mut seen[v], true) {
                stack.extend(next[v].iter().map(|e| e.0));
            }
        }
        if seen.contains(&false) || next.iter().any(|e| e.len() > 3) {
            return DynkinType::Unknown;
        }
        let multiple: Vec<_> = self.edges.iter().filter(|e| e.2 > 1).collect();
        let branches: Vec<usize> = (0..n).filter(|&v| next[v].len() == 3).collect();
        match (multiple.as_slice(), branches.as_slice()) {
            ([], []) => DynkinType::A(n),
            ([], &[centre]) => {
                let mut arms: Vec<usize> = next[centre]
                    .iter()
                    .map(|&(mut v, _)| {
                        let (mut from, mut length) = (centre, 1);
                        while let Some(&(w, _)) = next[v].iter().find(|e| e.0 != from) {
                            (from, v, length) = (v, w, length + 1);
                        }
                        length
                    })
                    .collect();
                arms.sort_unstable();
                match arms.as_slice() {
                    [1, 1, _] => DynkinType::D(n),
                    [1, 2, k @ 2..=4] => DynkinType::E(*k as u8 + 4),
                    _ => DynkinType::Unknown,
                }
            }
            (&[&(_, _, 3)], []) if n == 2 => DynkinType::G2,
            (&[&(i, j, 2)], []) => {
                if next[i].len() == 1 || next[j].len() == 1 {
                    DynkinType::B(n)
                } else if n == 4 {
                    DynkinType::F4
                } else {
                    DynkinType::Unknown
                }
            }
            _ => DynkinType::Unknown,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub enum DynkinType {
    A(usize),
    B(usize),
    C(usize),
    D(usize),
    E(u8),
    F4,
    G2,
    Unknown,
}

// ── Root system constructors ──

pub fn sl2_root_system() -> RootSystem {
    // sl(2) has one simple root α = [1, -1] in R²
    // Positive root: α, negative root: -α
    let simple = vec![vec![1.0, -1.0]];
    let roots = vec![vec![1.0, -1.0], vec![-1.0, 1.0]];
    RootSystem {
        roots,
        simple_roots: simple,
    }
}

pub fn sl_n_root_system(n: usize) -> RootSystem {
    if n == 0 {
        return RootSystem {
            roots: vec![],
            simple_roots: vec![],
        };
    }
    let mut simple = Vec::new();
    // at most 200: there are n² roots of n coordinates
    let n = if n > 200 { 0 } else { n };
    for i in 0..n.saturating_sub(1) {
        let mut alpha = vec![0.0; n];
        alpha[i] = 1.0;
        alpha[i + 1] = -1.0;
        simple.push(alpha);
    }
    let mut roots = Vec::new();
    for i in 0..n {
        for j in 0..n {
            if i != j {
                let mut r = vec![0.0; n];
                r[i] = 1.0;
                r[j] = -1.0;
                roots.push(r);
            }
        }
    }
    RootSystem {
        roots,
        simple_roots: simple,
    }
}

pub fn sl2_fundamental_representation() -> LieRepresentation {
    let alg = sl2();
    let rho_e = DenseMatrix::from_vec(vec![vec![0.0, 1.0], vec![0.0, 0.0]]);
    let rho_h = DenseMatrix::from_vec(vec![vec![1.0, 0.0], vec![0.0, -1.0]]);
    let rho_f = DenseMatrix::from_vec(vec![vec![0.0, 0.0], vec![1.0, 0.0]]);
    LieRepresentation::new(alg, 2, vec![rho_e, rho_h, rho_f])
}

// ── Helpers ──

pub(crate) fn unit_vec(i: usize, n: usize) -> Vec<f64> {
    let mut v = vec![0.0; n];
    v[i] = 1.0;
    v
}

fn dot_product(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn row_span(vectors: &[Vec<f64>], n: usize, eps: f64) -> Vec<Vec<f64>> {
    let mut mat: Vec<Vec<f64>> = vectors.to_vec();
    let largest = mat.iter().flatten().fold(0.0f64, |a, x| a.max(x.abs()));
    let tol = eps * largest.max(1.0);
    let mut row = 0;
    for col in 0..n {
        let best =
            (row..mat.len()).max_by(|&a, &b| mat[a][col].abs().total_cmp(&mat[b][col].abs()));
        let Some(pivot_row) = best.filter(|&r| mat[r][col].abs() > tol) else {
            continue;
        };
        mat.swap(row, pivot_row);
        let scale = mat[row][col];
        for j in 0..n {
            mat[row][j] /= scale;
        }
        for r in 0..mat.len() {
            if r != row {
                let factor = mat[r][col];
                for j in 0..n {
                    mat[r][j] -= factor * mat[row][j];
                }
            }
        }
        row += 1;
    }
    mat.truncate(row);
    mat
}

/// Find null space of a system of equations (rows are equations, n is the number of variables)
fn row_null_space(equations: &[Vec<f64>], n: usize, eps: f64) -> Vec<Vec<f64>> {
    if equations.is_empty() {
        return (0..n).map(|i| unit_vec(i, n)).collect();
    }
    // Augmented matrix: rows are equations, cols are variables
    // Row reduce, then identify free variables and construct null space basis
    let mut mat: Vec<Vec<f64>> = equations.to_vec();
    let num_eq = mat.len();
    let mut pivot_cols: Vec<usize> = Vec::new();
    let mut row = 0;
    for col in 0..n {
        if row >= num_eq {
            break;
        }
        let mut found = None;
        for r in row..num_eq {
            if mat[r][col].abs() > eps {
                found = Some(r);
                break;
            }
        }
        if let Some(pivot_row) = found {
            mat.swap(row, pivot_row);
            let scale = mat[row][col];
            for j in 0..n {
                mat[row][j] /= scale;
            }
            for r in 0..num_eq {
                if r != row && mat[r][col].abs() > eps {
                    let factor = mat[r][col];
                    for j in 0..n {
                        mat[r][j] -= factor * mat[row][j];
                    }
                }
            }
            pivot_cols.push(col);
            row += 1;
        }
    }
    // pivot_cols are the pivot columns; free variables are the rest
    let pivot_set: std::collections::HashSet<usize> = pivot_cols.iter().copied().collect();
    let free_cols: Vec<usize> = (0..n).filter(|c| !pivot_set.contains(c)).collect();
    // For each free variable, construct a null space vector
    let mut basis = Vec::new();
    for fc in &free_cols {
        let mut v = vec![0.0; n];
        v[*fc] = 1.0;
        // Set pivot variables from row-reduced equations
        for (i, &pc) in pivot_cols.iter().enumerate() {
            v[pc] = -mat[i][*fc];
        }
        basis.push(v);
    }
    basis
}

#[cfg(test)]
mod tests;
