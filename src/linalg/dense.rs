//! Dense LU factorisation with partial pivoting.
//!
//! The simulator's original solver. It is kept as the reference the sparse
//! solver is tested against, and as a fallback selected with
//! `.options dense`. The same code factors real matrices (DC, transient) and
//! complex ones (AC small-signal).

use super::{Scalar, SingularMatrix};
use crate::complex::Complex;

/// Dense square matrix, row-major.
#[derive(Debug, Clone)]
pub struct Matrix<T = f64> {
    pub n: usize,
    data: Vec<T>,
}

/// Complex matrix for the AC analysis.
pub type CMatrix = Matrix<Complex>;

impl<T: Scalar> Matrix<T> {
    pub fn zeros(n: usize) -> Self {
        Matrix {
            n,
            data: vec![T::ZERO; n * n],
        }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> T {
        self.data[r * self.n + c]
    }

    #[inline]
    pub fn add(&mut self, r: usize, c: usize, v: T) {
        let e = &mut self.data[r * self.n + c];
        *e = *e + v;
    }

    /// The transposed matrix (not conjugated), for adjoint solves.
    pub fn transpose(&self) -> Self {
        let mut t = Matrix::zeros(self.n);
        for r in 0..self.n {
            for c in 0..self.n {
                t.data[c * self.n + r] = self.data[r * self.n + c];
            }
        }
        t
    }
}

#[derive(Debug, Clone)]
pub struct Lu<T = f64> {
    n: usize,
    lu: Vec<T>,
    perm: Vec<usize>,
}

impl<T: Scalar> Lu<T> {
    pub fn factor(m: &Matrix<T>) -> Result<Lu<T>, SingularMatrix> {
        let n = m.n;
        let mut a = m.data.clone();
        let mut perm: Vec<usize> = (0..n).collect();
        let scale = a.iter().fold(0.0f64, |s, v| s.max(v.modulus())).max(1e-300);

        for k in 0..n {
            let (p, pmax) =
                (k..n)
                    .map(|r| (r, a[r * n + k].modulus()))
                    .fold(
                        (k, -1.0),
                        |best, cur| if cur.1 > best.1 { cur } else { best },
                    );
            if pmax <= 1e-18 * scale {
                return Err(SingularMatrix { column: k });
            }
            if p != k {
                for c in 0..n {
                    a.swap(k * n + c, p * n + c);
                }
                perm.swap(k, p);
            }
            let pivot = a[k * n + k];
            for r in (k + 1)..n {
                if a[r * n + k] == T::ZERO {
                    continue;
                }
                let f = a[r * n + k] / pivot;
                a[r * n + k] = f;
                for c in (k + 1)..n {
                    a[r * n + c] = a[r * n + c] - f * a[k * n + c];
                }
            }
        }
        Ok(Lu { n, lu: a, perm })
    }

    pub fn solve(&self, b: &[T]) -> Vec<T> {
        let n = self.n;
        let dot = |row: &[T], x: &[T]| row.iter().zip(x).fold(T::ZERO, |s, (&a, &b)| s + a * b);
        let mut x: Vec<T> = self.perm.iter().map(|&p| b[p]).collect();
        for r in 0..n {
            let s = dot(&self.lu[r * n..r * n + r], &x[..r]);
            x[r] = x[r] - s;
        }
        for r in (0..n).rev() {
            let s = dot(&self.lu[r * n + r + 1..(r + 1) * n], &x[r + 1..]);
            x[r] = (x[r] - s) / self.lu[r * n + r];
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_with_pivoting() {
        let mut m = Matrix::zeros(3);
        let rows = [[0.0, 2.0, 1.0], [1.0, 1.0, 0.0], [3.0, 0.0, 1.0]];
        for (r, row) in rows.iter().enumerate() {
            for (c, v) in row.iter().enumerate() {
                m.add(r, c, *v);
            }
        }
        let x_true = [1.0, -2.0, 3.0];
        let b: Vec<f64> = (0..3)
            .map(|r| (0..3).map(|c| m.get(r, c) * x_true[c]).sum())
            .collect();
        let x = Lu::factor(&m).unwrap().solve(&b);
        for i in 0..3 {
            assert!((x[i] - x_true[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn solves_complex() {
        let mut m = CMatrix::zeros(2);
        m.add(0, 0, Complex::new(0.0, 1.0));
        m.add(0, 1, Complex::new(2.0, 0.0));
        m.add(1, 0, Complex::new(1.0, -1.0));
        m.add(1, 1, Complex::new(0.0, 0.0));
        let x_true = [Complex::new(1.0, 2.0), Complex::new(-3.0, 0.5)];
        let b: Vec<Complex> = (0..2)
            .map(|r| m.get(r, 0) * x_true[0] + m.get(r, 1) * x_true[1])
            .collect();
        let x = Lu::factor(&m).unwrap().solve(&b);
        for i in 0..2 {
            assert!((x[i] - x_true[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn detects_singular() {
        let mut m = Matrix::zeros(2);
        m.add(0, 0, 1.0);
        m.add(0, 1, 1.0);
        m.add(1, 0, 1.0);
        m.add(1, 1, 1.0);
        assert!(Lu::factor(&m).is_err());
    }
}
