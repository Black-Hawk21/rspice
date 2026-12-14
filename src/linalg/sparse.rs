//! Sparse matrix and sparse LU factorisation.
//!
//! The matrix is stored by columns (compressed sparse column). Its pattern,
//! the positions of the stored entries, lives in a shared [`Pattern`]:
//! cloning a matrix, or building a new one from the same pattern with
//! [`Matrix::with_pattern`], copies only the values. Stamping an entry that
//! is in the pattern adds to it in place; an entry outside it is kept aside
//! until [`Matrix::compress`] (or the factorisation) merges it into a new,
//! larger pattern.
//!
//! The factorisation follows KLU (Davis and Palamadai Natarajan, 2010):
//!
//! 1. **Ordering**, once per pattern: minimum degree on `A + Aᵀ`
//!    ([`super::order::min_degree`]) gives a symmetric column order that
//!    keeps fill low.
//! 2. **Full factorisation**: left-looking Gilbert–Peierls LU, column by
//!    column in that order. Each column is a sparse triangular solve whose
//!    nonzero pattern is found by a depth-first search of `L`'s graph, then a
//!    row pivot is chosen by threshold partial pivoting: the diagonal if it
//!    is at least [`PIVOT_TOL`] times the largest candidate, else the largest.
//! 3. **Refactorisation**: the pivot sequence and the patterns of `L` and `U`
//!    are cached on the pattern. Later matrices with the same pattern (the
//!    next Newton iteration, time step, sweep point or frequency) only
//!    recompute values, which needs no searching or pivoting. If a reused
//!    pivot fails the same threshold test against its column, the matrix is
//!    factored afresh (with the same ordering) and the new pivot sequence is
//!    cached, as ngspice's Sparse1.3 reorders when a pivot gets too small.

use super::{dense, order, Scalar, SingularMatrix, Solver, SINGULAR_RTOL};
use std::fmt;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

/// Partial-pivoting threshold (KLU's default): a pivot is acceptable if it
/// is at least this fraction of the largest candidate in its column.
pub const PIVOT_TOL: f64 = 1e-3;

const NONE: usize = usize::MAX;

/// Positions of the stored entries of an `n`-by-`n` sparse matrix, by
/// column, with the factorisation data that depends only on them.
pub struct Pattern {
    n: usize,
    colptr: Vec<usize>,
    rowidx: Vec<usize>,
    ordering: OnceLock<Vec<usize>>,
    symbolic: Mutex<Option<Arc<Symbolic>>>,
    transposed: OnceLock<(Arc<Pattern>, Vec<usize>)>,
    full: AtomicUsize,
    refactors: AtomicUsize,
}

/// How often matrices with a pattern were factored from scratch (choosing
/// pivots) and refactored (reusing the cached pivot sequence).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct FactorStats {
    pub full: usize,
    pub refactors: usize,
}

impl Pattern {
    fn new(n: usize, colptr: Vec<usize>, rowidx: Vec<usize>) -> Pattern {
        Pattern {
            n,
            colptr,
            rowidx,
            ordering: OnceLock::new(),
            symbolic: Mutex::new(None),
            transposed: OnceLock::new(),
            full: AtomicUsize::new(0),
            refactors: AtomicUsize::new(0),
        }
    }

    fn empty(n: usize) -> Pattern {
        Pattern::new(n, vec![0; n + 1], Vec::new())
    }

    pub fn n(&self) -> usize {
        self.n
    }

    /// Number of stored entries.
    pub fn nnz(&self) -> usize {
        self.rowidx.len()
    }

    pub fn stats(&self) -> FactorStats {
        FactorStats {
            full: self.full.load(Ordering::Relaxed),
            refactors: self.refactors.load(Ordering::Relaxed),
        }
    }

    /// Index of entry (r, c) in the value array.
    #[inline]
    fn find(&self, r: usize, c: usize) -> Option<usize> {
        let (a, b) = (self.colptr[c], self.colptr[c + 1]);
        self.rowidx[a..b].binary_search(&r).ok().map(|k| a + k)
    }

    fn ordering(&self) -> &[usize] {
        self.ordering
            .get_or_init(|| order::min_degree(self.n, &self.colptr, &self.rowidx))
    }

    /// Pattern of the transpose, and for each of its entries the index of
    /// the same entry in this pattern.
    fn transposed(&self) -> &(Arc<Pattern>, Vec<usize>) {
        self.transposed.get_or_init(|| {
            let n = self.n;
            let mut colptr = vec![0; n + 1];
            for &r in &self.rowidx {
                colptr[r + 1] += 1;
            }
            for c in 0..n {
                colptr[c + 1] += colptr[c];
            }
            let mut next = colptr.clone();
            let mut rowidx = vec![0; self.nnz()];
            let mut map = vec![0; self.nnz()];
            for c in 0..n {
                for k in self.colptr[c]..self.colptr[c + 1] {
                    let r = self.rowidx[k];
                    rowidx[next[r]] = c;
                    map[next[r]] = k;
                    next[r] += 1;
                }
            }
            (Arc::new(Pattern::new(n, colptr, rowidx)), map)
        })
    }
}

impl fmt::Debug for Pattern {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Pattern")
            .field("n", &self.n)
            .field("nnz", &self.nnz())
            .finish()
    }
}

/// Sparse square matrix: the matrix every analysis stamps into.
#[derive(Debug, Clone)]
pub struct Matrix<T = f64> {
    pub n: usize,
    pattern: Arc<Pattern>,
    vals: Vec<T>,
    /// Entries outside the pattern, merged in by [`Matrix::compress`].
    extra: Vec<(usize, usize, T)>,
    solver: Solver,
}

impl<T: Scalar> Matrix<T> {
    pub fn zeros(n: usize) -> Self {
        Matrix::with_pattern(Arc::new(Pattern::empty(n)))
    }

    /// All-zero matrix whose stored entries are those of `pattern`, so that
    /// stamping them needs no allocation, and factoring reuses whatever was
    /// cached on the pattern.
    pub fn with_pattern(pattern: Arc<Pattern>) -> Self {
        Matrix {
            n: pattern.n,
            vals: vec![T::ZERO; pattern.nnz()],
            pattern,
            extra: Vec::new(),
            solver: Solver::default(),
        }
    }

    pub fn solver(&self) -> Solver {
        self.solver
    }

    pub fn set_solver(&mut self, s: Solver) {
        self.solver = s;
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> T {
        let mut v = self.pattern.find(r, c).map_or(T::ZERO, |k| self.vals[k]);
        for &(er, ec, ev) in &self.extra {
            if (er, ec) == (r, c) {
                v = v + ev;
            }
        }
        v
    }

    #[inline]
    pub fn add(&mut self, r: usize, c: usize, v: T) {
        debug_assert!(r < self.n && c < self.n);
        match self.pattern.find(r, c) {
            Some(k) => self.vals[k] = self.vals[k] + v,
            None => self.extra.push((r, c, v)),
        }
    }

    /// The pattern of the stored entries (not including entries stamped
    /// outside it since the last [`Matrix::compress`]).
    pub fn pattern(&self) -> &Arc<Pattern> {
        &self.pattern
    }

    /// Number of stored entries.
    pub fn nnz(&self) -> usize {
        self.pattern.nnz() + self.extra.len()
    }

    /// Every stored entry as `(row, column, value)`: the pattern's by
    /// column, then any stamped outside it (which may repeat a position).
    pub fn entries(&self) -> impl Iterator<Item = (usize, usize, T)> + '_ {
        let p = &self.pattern;
        (0..self.n)
            .flat_map(move |c| {
                (p.colptr[c]..p.colptr[c + 1]).map(move |k| (p.rowidx[k], c, self.vals[k]))
            })
            .chain(self.extra.iter().copied())
    }

    /// Merge entries stamped outside the pattern into a new pattern. A
    /// no-op (keeping the shared pattern) when there are none.
    pub fn compress(&mut self) {
        if self.extra.is_empty() {
            return;
        }
        let mut extra = std::mem::take(&mut self.extra);
        extra.sort_by_key(|&(r, c, _)| (c, r));
        let p = &self.pattern;
        let n = self.n;
        let mut colptr = Vec::with_capacity(n + 1);
        colptr.push(0);
        let mut rowidx = Vec::with_capacity(p.nnz() + extra.len());
        let mut vals = Vec::with_capacity(p.nnz() + extra.len());
        let mut e = 0;
        for c in 0..n {
            let mut k = p.colptr[c];
            let end = p.colptr[c + 1];
            loop {
                let old = (k < end).then(|| p.rowidx[k]);
                let new = (e < extra.len() && extra[e].1 == c).then(|| extra[e].0);
                let (r, v) = match (old, new) {
                    (None, None) => break,
                    (Some(ro), Some(rn)) if rn < ro => {
                        e += 1;
                        (rn, extra[e - 1].2)
                    }
                    (Some(ro), _) => {
                        k += 1;
                        (ro, self.vals[k - 1])
                    }
                    (None, Some(rn)) => {
                        e += 1;
                        (rn, extra[e - 1].2)
                    }
                };
                if rowidx.len() > colptr[c] && *rowidx.last().unwrap() == r {
                    let last = vals.len() - 1;
                    vals[last] = vals[last] + v;
                } else {
                    rowidx.push(r);
                    vals.push(v);
                }
            }
            colptr.push(rowidx.len());
        }
        self.pattern = Arc::new(Pattern::new(n, colptr, rowidx));
        self.vals = vals;
    }

    /// The transposed matrix (not conjugated), for adjoint solves. Its
    /// pattern is cached, so transposing many matrices of one pattern shares
    /// one transposed pattern (and its factorisation data).
    pub fn transpose(&self) -> Self {
        let compressed;
        let m = if self.extra.is_empty() {
            self
        } else {
            compressed = {
                let mut m = self.clone();
                m.compress();
                m
            };
            &compressed
        };
        let (tp, map) = m.pattern.transposed();
        Matrix {
            n: m.n,
            pattern: tp.clone(),
            vals: map.iter().map(|&k| m.vals[k]).collect(),
            extra: Vec::new(),
            solver: m.solver,
        }
    }

    /// The same matrix in dense storage.
    pub fn to_dense(&self) -> dense::Matrix<T> {
        let mut d = dense::Matrix::zeros(self.n);
        for (r, c, v) in self.entries() {
            d.add(r, c, v);
        }
        d
    }
}

/// Pivot sequence and the patterns of `L` and `U`, shared by every
/// factorisation that reuses them. Indices in `L` and `U` are pivot steps.
#[derive(Debug)]
pub struct Symbolic {
    n: usize,
    /// Column eliminated at each step.
    q: Vec<usize>,
    /// Step at which each row is the pivot row.
    pinv: Vec<usize>,
    /// Strictly lower part of `L` (unit diagonal implied), by column.
    lp: Vec<usize>,
    li: Vec<usize>,
    /// Strictly upper part of `U`, by column, rows ascending.
    up: Vec<usize>,
    ui: Vec<usize>,
}

/// Sparse LU factors: `A[pinv, q] = L U`.
#[derive(Debug, Clone)]
pub struct SparseLu<T = f64> {
    sym: Arc<Symbolic>,
    lx: Vec<T>,
    ux: Vec<T>,
    udiag: Vec<T>,
}

impl<T: Scalar> SparseLu<T> {
    /// Factor `m`, reusing the pivot sequence cached on its pattern when the
    /// pivots are still acceptable.
    pub fn factor(m: &Matrix<T>) -> Result<SparseLu<T>, SingularMatrix> {
        let compressed;
        let m = if m.extra.is_empty() {
            m
        } else {
            compressed = {
                let mut c = m.clone();
                c.compress();
                c
            };
            &compressed
        };
        let p = &*m.pattern;
        let scale = m
            .vals
            .iter()
            .fold(0.0f64, |s, v| s.max(v.modulus()))
            .max(1e-300);
        let cached = p.symbolic.lock().unwrap().clone();
        if let Some(sym) = cached {
            if let Some(lu) = refactor(sym, p, &m.vals, scale) {
                p.refactors.fetch_add(1, Ordering::Relaxed);
                return Ok(lu);
            }
        }
        let lu = factor_full(p, &m.vals, scale)?;
        p.full.fetch_add(1, Ordering::Relaxed);
        *p.symbolic.lock().unwrap() = Some(lu.sym.clone());
        Ok(lu)
    }

    /// Stored entries of `L` (strictly lower) and `U` (including the
    /// diagonal).
    pub fn nnz(&self) -> (usize, usize) {
        (self.lx.len(), self.ux.len() + self.udiag.len())
    }

    pub fn solve(&self, b: &[T]) -> Vec<T> {
        let s = &*self.sym;
        let n = s.n;
        let mut y = vec![T::ZERO; n];
        for (i, &bi) in b.iter().enumerate() {
            y[s.pinv[i]] = bi;
        }
        for j in 0..n {
            let yj = y[j];
            if yj == T::ZERO {
                continue;
            }
            for p in s.lp[j]..s.lp[j + 1] {
                let r = s.li[p];
                y[r] = y[r] - self.lx[p] * yj;
            }
        }
        for k in (0..n).rev() {
            let yk = y[k] / self.udiag[k];
            y[k] = yk;
            if yk == T::ZERO {
                continue;
            }
            for p in s.up[k]..s.up[k + 1] {
                let r = s.ui[p];
                y[r] = y[r] - self.ux[p] * yk;
            }
        }
        let mut x = vec![T::ZERO; n];
        for k in 0..n {
            x[s.q[k]] = y[k];
        }
        x
    }
}

/// Factor from scratch with threshold partial pivoting, in the pattern's
/// fill-reducing column order.
fn factor_full<T: Scalar>(
    p: &Pattern,
    vals: &[T],
    scale: f64,
) -> Result<SparseLu<T>, SingularMatrix> {
    let n = p.n;
    let q = p.ordering().to_vec();
    let mut x = vec![T::ZERO; n];
    let mut pinv = vec![NONE; n];
    let mut lp = Vec::with_capacity(n + 1);
    let mut up = Vec::with_capacity(n + 1);
    lp.push(0);
    up.push(0);
    let (mut li, mut lx, mut ui, mut ux) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut udiag = Vec::with_capacity(n);
    let mut mark = vec![NONE; n];
    let mut xi = vec![0usize; n];
    let mut stack: Vec<(usize, usize)> = Vec::new();

    for (k, &col) in q.iter().enumerate() {
        let (a0, a1) = (p.colptr[col], p.colptr[col + 1]);

        // Rows reachable from A(:, col) through L's graph, in topological
        // order in xi[top..n].
        let mut top = n;
        for &r0 in &p.rowidx[a0..a1] {
            if mark[r0] == k {
                continue;
            }
            mark[r0] = k;
            let start = |i: usize| if pinv[i] == NONE { 0 } else { lp[pinv[i]] };
            stack.push((r0, start(r0)));
            'dfs: while let Some(&(i, ptr)) = stack.last() {
                let j = pinv[i];
                if j != NONE {
                    let mut pp = ptr;
                    while pp < lp[j + 1] {
                        let child = li[pp];
                        pp += 1;
                        if mark[child] != k {
                            mark[child] = k;
                            stack.last_mut().unwrap().1 = pp;
                            stack.push((child, start(child)));
                            continue 'dfs;
                        }
                    }
                }
                stack.pop();
                top -= 1;
                xi[top] = i;
            }
        }

        // Sparse triangular solve L x = A(:, col).
        for k2 in a0..a1 {
            x[p.rowidx[k2]] = vals[k2];
        }
        for &i in &xi[top..n] {
            let j = pinv[i];
            if j == NONE {
                continue;
            }
            let xj = x[i];
            for pp in lp[j]..lp[j + 1] {
                let r = li[pp];
                x[r] = x[r] - lx[pp] * xj;
            }
        }

        // Threshold partial pivoting, preferring the diagonal.
        let mut ipiv = NONE;
        let mut amax = -1.0;
        for &i in &xi[top..n] {
            if pinv[i] == NONE {
                let a = x[i].modulus();
                if a > amax {
                    amax = a;
                    ipiv = i;
                }
            }
        }
        if ipiv == NONE || amax <= SINGULAR_RTOL * scale {
            return Err(SingularMatrix { column: col });
        }
        if mark[col] == k && pinv[col] == NONE && x[col].modulus() >= PIVOT_TOL * amax {
            ipiv = col;
        }
        let pivot = x[ipiv];
        pinv[ipiv] = k;
        udiag.push(pivot);
        for &i in &xi[top..n] {
            if i != ipiv {
                let j = pinv[i];
                if j != NONE {
                    ui.push(j);
                    ux.push(x[i]);
                } else {
                    li.push(i);
                    lx.push(x[i] / pivot);
                }
            }
            x[i] = T::ZERO;
        }
        lp.push(li.len());
        up.push(ui.len());
    }

    // L's rows as pivot steps; U's columns sorted by row, the order the
    // refactorisation needs.
    for r in &mut li {
        *r = pinv[*r];
    }
    let mut col: Vec<(usize, T)> = Vec::new();
    for k in 0..n {
        let (a, b) = (up[k], up[k + 1]);
        col.clear();
        col.extend(ui[a..b].iter().copied().zip(ux[a..b].iter().copied()));
        col.sort_unstable_by_key(|e| e.0);
        for (t, (r, v)) in col.iter().enumerate() {
            ui[a + t] = *r;
            ux[a + t] = *v;
        }
    }

    let sym = Symbolic {
        n,
        q,
        pinv,
        lp,
        li,
        up,
        ui,
    };
    Ok(SparseLu {
        sym: Arc::new(sym),
        lx,
        ux,
        udiag,
    })
}

/// Recompute the factors with a cached pivot sequence. `None` if a pivot
/// fails the threshold test (or is zero), so the caller pivots afresh.
#[allow(clippy::needless_range_loop)] // index loops read clearer in sparse kernels
fn refactor<T: Scalar>(
    sym: Arc<Symbolic>,
    p: &Pattern,
    vals: &[T],
    scale: f64,
) -> Option<SparseLu<T>> {
    let s = &*sym;
    let n = s.n;
    let mut x = vec![T::ZERO; n];
    let mut lx = vec![T::ZERO; s.li.len()];
    let mut ux = vec![T::ZERO; s.ui.len()];
    let mut udiag = vec![T::ZERO; n];
    for k in 0..n {
        let col = s.q[k];
        for k2 in p.colptr[col]..p.colptr[col + 1] {
            x[s.pinv[p.rowidx[k2]]] = vals[k2];
        }
        for pu in s.up[k]..s.up[k + 1] {
            let j = s.ui[pu];
            let ujk = x[j];
            ux[pu] = ujk;
            x[j] = T::ZERO;
            if ujk == T::ZERO {
                continue;
            }
            for pl in s.lp[j]..s.lp[j + 1] {
                let r = s.li[pl];
                x[r] = x[r] - lx[pl] * ujk;
            }
        }
        let pivot = x[k];
        x[k] = T::ZERO;
        let pmag = pivot.modulus();
        let mut amax = pmag;
        for pl in s.lp[k]..s.lp[k + 1] {
            amax = amax.max(x[s.li[pl]].modulus());
        }
        // Written so that a NaN pivot is rejected too.
        let acceptable = pmag >= PIVOT_TOL * amax && pmag > SINGULAR_RTOL * scale;
        if !acceptable {
            return None;
        }
        udiag[k] = pivot;
        for pl in s.lp[k]..s.lp[k + 1] {
            let r = s.li[pl];
            lx[pl] = x[r] / pivot;
            x[r] = T::ZERO;
        }
    }
    Some(SparseLu { sym, lx, ux, udiag })
}

#[cfg(test)]
mod tests {
    use super::super::Lu;
    use super::*;
    use crate::complex::Complex;

    /// Small deterministic generator (xorshift64*).
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }
        fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
    }

    /// Random sparse matrix with a nonzero-free diagonal in places (like
    /// MNA branch rows) so pivoting has work to do.
    fn random<T: Scalar>(
        rng: &mut Rng,
        n: usize,
        per_col: usize,
        val: impl Fn(&mut Rng) -> T,
    ) -> Matrix<T> {
        let mut m = Matrix::zeros(n);
        for c in 0..n {
            if rng.below(4) != 0 {
                m.add(c, c, val(rng));
            }
            for _ in 0..per_col {
                m.add(rng.below(n), c, val(rng));
            }
        }
        m.compress();
        m
    }

    fn residual<T: Scalar>(m: &Matrix<T>, x: &[T], b: &[T]) -> f64 {
        let d = m.to_dense();
        (0..m.n)
            .map(|r| {
                let ax = (0..m.n).fold(T::ZERO, |s, c| s + d.get(r, c) * x[c]);
                (ax - b[r]).modulus()
            })
            .fold(0.0, f64::max)
    }

    fn real(rng: &mut Rng) -> f64 {
        rng.unit() * 2.0 - 1.0
    }

    fn cplx(rng: &mut Rng) -> Complex {
        Complex::new(real(rng), real(rng))
    }

    /// Whether the sparse and dense solutions of `m x = b` agree. `None`
    /// when the comparison is meaningless: the matrix is numerically
    /// singular (the solution is enormous next to `b`, whose entries are at
    /// most 1) or one solver calls it singular.
    fn agree_with_dense<T: Scalar>(m: &Matrix<T>, b: &[T]) -> Option<bool> {
        let dense = dense::Lu::factor(&m.to_dense());
        let sparse = SparseLu::factor(m);
        match (dense, sparse) {
            (Ok(d), Ok(s)) => {
                let xd = d.solve(b);
                let xs = s.solve(b);
                let norm = xd.iter().fold(1.0f64, |a, v| a.max(v.modulus()));
                if norm > 1e6 {
                    return None;
                }
                let diff = xd
                    .iter()
                    .zip(&xs)
                    .fold(0.0f64, |a, (p, q)| a.max((*p - *q).modulus()));
                Some(diff < 1e-9 * norm && residual(m, &xs, b) < 1e-11 * norm)
            }
            (Err(_), Err(_)) => Some(true),
            _ => None,
        }
    }

    #[test]
    fn random_real_matrices_match_dense() {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        let mut skipped = 0;
        for trial in 0..300 {
            let n = 1 + rng.below(60);
            let m = random(&mut rng, n, 1 + trial % 4, real);
            let b: Vec<f64> = (0..n).map(|_| real(&mut rng)).collect();
            match agree_with_dense(&m, &b) {
                Some(ok) => assert!(ok, "trial {trial}, n = {n}"),
                None => skipped += 1,
            }
        }
        assert!(skipped < 15, "{skipped} ill-conditioned cases");
    }

    #[test]
    fn random_complex_matrices_match_dense() {
        let mut rng = Rng(0xdead_beef_cafe_f00d);
        let mut skipped = 0;
        for trial in 0..200 {
            let n = 1 + rng.below(50);
            let m = random(&mut rng, n, 1 + trial % 3, cplx);
            let b: Vec<Complex> = (0..n).map(|_| cplx(&mut rng)).collect();
            match agree_with_dense(&m, &b) {
                Some(ok) => assert!(ok, "trial {trial}, n = {n}"),
                None => skipped += 1,
            }
        }
        assert!(skipped < 10, "{skipped} ill-conditioned cases");
    }

    #[test]
    fn refactor_reuses_pivots_and_matches_dense() {
        let mut rng = Rng(42);
        let n = 40;
        let base = random(&mut rng, n, 3, real);
        let b: Vec<f64> = (0..n).map(|_| real(&mut rng)).collect();
        // Nudge every value by up to 1%: the pivots stay acceptable.
        for _ in 0..20 {
            let mut m = Matrix::with_pattern(base.pattern().clone());
            let p = base.pattern();
            for c in 0..n {
                for k in p.colptr[c]..p.colptr[c + 1] {
                    let r = p.rowidx[k];
                    m.add(r, c, base.get(r, c) * (1.0 + 0.01 * real(&mut rng)));
                }
            }
            assert_eq!(agree_with_dense(&m, &b), Some(true));
        }
        let st = base.pattern().stats();
        assert_eq!(st.full, 1, "{st:?}");
        assert_eq!(st.refactors, 19, "{st:?}");
    }

    #[test]
    fn small_reused_pivot_triggers_fresh_pivoting() {
        // [[a, 1], [1, 1]]: first with a = 1 (diagonal pivot), then a = 0,
        // where the cached diagonal pivot is zero.
        let mut m = Matrix::zeros(2);
        for (r, c) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            m.add(r, c, 1.0);
        }
        m.add(0, 0, 1.0);
        m.compress();
        let lu = Lu::factor(&m).unwrap();
        let x = lu.solve(&[3.0, 2.0]);
        assert!((x[0] - 1.0).abs() < 1e-15 && (x[1] - 1.0).abs() < 1e-15);
        let mut m2 = Matrix::with_pattern(m.pattern().clone());
        m2.add(0, 1, 1.0);
        m2.add(1, 0, 1.0);
        m2.add(1, 1, 1.0);
        let x = Lu::factor(&m2).unwrap().solve(&[2.0, 5.0]);
        assert!((x[0] - 3.0).abs() < 1e-15 && (x[1] - 2.0).abs() < 1e-15);
        assert_eq!(m.pattern().stats().full, 2);
    }

    #[test]
    fn zero_diagonal_needs_pivoting() {
        // A voltage source between node 0 and ground with a resistor:
        // [[g, 1], [1, 0]] has a zero diagonal on the branch row.
        let mut m = Matrix::zeros(2);
        m.add(0, 0, 1e-3);
        m.add(0, 1, 1.0);
        m.add(1, 0, 1.0);
        let x = SparseLu::factor(&m).unwrap().solve(&[0.0, 5.0]);
        assert!((x[0] - 5.0).abs() < 1e-12);
        assert!((x[1] + 5e-3).abs() < 1e-15);
    }

    #[test]
    fn detects_singular_and_names_the_column() {
        let mut m = Matrix::zeros(3);
        m.add(0, 0, 1.0);
        m.add(2, 2, 1.0);
        m.add(0, 2, 1.0);
        assert_eq!(
            SparseLu::factor(&m).unwrap_err(),
            SingularMatrix { column: 1 }
        );
        let mut m = Matrix::zeros(2);
        for (r, c) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            m.add(r, c, 1.0);
        }
        assert!(SparseLu::factor(&m).is_err());
    }

    #[test]
    fn compress_merges_duplicates_and_keeps_values() {
        let mut m: Matrix<f64> = Matrix::zeros(3);
        m.add(2, 1, 1.0);
        m.add(0, 1, 2.0);
        m.add(2, 1, 3.0);
        m.compress();
        assert_eq!(m.pattern().nnz(), 2);
        m.add(1, 1, 5.0);
        m.add(0, 1, 1.0);
        assert_eq!(m.get(1, 1), 5.0);
        m.compress();
        assert_eq!(m.pattern().nnz(), 3);
        assert_eq!((m.get(0, 1), m.get(1, 1), m.get(2, 1)), (3.0, 5.0, 4.0));
    }

    #[test]
    fn transpose_matches_dense() {
        let mut rng = Rng(7);
        let m = random(&mut rng, 25, 3, cplx);
        let t = m.transpose();
        for r in 0..25 {
            for c in 0..25 {
                assert_eq!(t.get(r, c), m.get(c, r));
            }
        }
        // Transposes of matrices with the same pattern share a pattern.
        assert!(Arc::ptr_eq(t.pattern(), m.transpose().pattern()));
    }
}
