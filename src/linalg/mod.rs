//! Linear algebra for the MNA equations.
//!
//! [`Matrix`] is the matrix every analysis stamps into, and [`Lu`] its
//! factorisation. Both are sparse by default ([`sparse`]): the matrix keeps a
//! compressed-column pattern that is shared by every matrix built for the same
//! circuit, and the factorisation caches its fill-reducing ordering, pivot
//! sequence and the structure of `L` and `U` on that pattern, so a Newton
//! iteration, time step, sweep point or frequency after the first only
//! recomputes numbers (as ngspice's Sparse1.3 and KLU do).
//!
//! The original dense solver ([`dense`]) stays available: it is the oracle the
//! sparse solver is tested against, and `.options dense` selects it for a
//! whole simulation. The same code factors real matrices (DC, transient) and
//! complex ones (AC small-signal).

pub mod dense;
pub mod order;
pub mod sparse;

use crate::complex::Complex;
use std::ops::{Add, Div, Mul, Sub};

pub use sparse::{Matrix, Pattern};

/// Element type of a [`Matrix`]: `f64` or [`Complex`].
pub trait Scalar:
    Copy
    + PartialEq
    + std::fmt::Debug
    + Send
    + Sync
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
{
    const ZERO: Self;
    /// Magnitude, used for pivoting.
    fn modulus(self) -> f64;
}

impl Scalar for f64 {
    const ZERO: f64 = 0.0;
    #[inline]
    fn modulus(self) -> f64 {
        self.abs()
    }
}

impl Scalar for Complex {
    const ZERO: Complex = Complex::ZERO;
    #[inline]
    fn modulus(self) -> f64 {
        self.abs()
    }
}

/// Complex matrix for the AC analysis.
pub type CMatrix = Matrix<Complex>;

/// Which linear solver factors the MNA matrix (`.options sparse|dense`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Solver {
    /// Sparse LU with a cached ordering and pivot sequence (the default).
    #[default]
    Sparse,
    /// Dense LU with partial pivoting: the original solver, slow for large
    /// circuits but simple enough to serve as a reference.
    Dense,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SingularMatrix {
    /// Unknown (column) at which elimination broke down.
    pub column: usize,
}

/// Relative size below which a pivot counts as zero: a pivot column whose
/// largest candidate is at most this times the largest entry of the matrix
/// makes the matrix singular (the same test in both solvers).
pub(crate) const SINGULAR_RTOL: f64 = 1e-18;

/// LU factors of a [`Matrix`], by the solver the matrix asks for.
#[derive(Debug, Clone)]
pub enum Lu<T = f64> {
    Sparse(sparse::SparseLu<T>),
    Dense(dense::Lu<T>),
}

impl<T: Scalar> Lu<T> {
    /// Factor `m`. With the sparse solver, a matrix whose pattern was
    /// factored before reuses that ordering and pivot sequence and only
    /// recomputes values, unless a reused pivot has become too small, in
    /// which case it pivots afresh.
    pub fn factor(m: &Matrix<T>) -> Result<Lu<T>, SingularMatrix> {
        match m.solver() {
            Solver::Sparse => sparse::SparseLu::factor(m).map(Lu::Sparse),
            Solver::Dense => dense::Lu::factor(&m.to_dense()).map(Lu::Dense),
        }
    }

    /// Solve `A x = b`.
    pub fn solve(&self, b: &[T]) -> Vec<T> {
        match self {
            Lu::Sparse(lu) => lu.solve(b),
            Lu::Dense(lu) => lu.solve(b),
        }
    }
}
