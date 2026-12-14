//! Forward-mode automatic differentiation with `N` partial derivatives.
//!
//! Device equations are written once with [`Dual`] numbers and give exact
//! derivatives for the Newton-Raphson Jacobian and the small-signal model,
//! with no hand-derived (and easily wrong) derivative code.

use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dual<const N: usize> {
    pub v: f64,
    pub d: [f64; N],
}

impl<const N: usize> Dual<N> {
    pub fn cst(v: f64) -> Self {
        Dual { v, d: [0.0; N] }
    }

    /// The `i`-th independent variable, with value `v`.
    pub fn var(i: usize, v: f64) -> Self {
        let mut d = [0.0; N];
        d[i] = 1.0;
        Dual { v, d }
    }

    fn chain(self, v: f64, dv: f64) -> Self {
        Dual {
            v,
            d: self.d.map(|x| x * dv),
        }
    }

    pub fn exp(self) -> Self {
        let e = self.v.exp();
        self.chain(e, e)
    }

    pub fn ln(self) -> Self {
        self.chain(self.v.ln(), 1.0 / self.v)
    }

    pub fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        self.chain(s, 0.5 / s)
    }

    pub fn powf(self, p: f64) -> Self {
        self.chain(self.v.powf(p), p * self.v.powf(p - 1.0))
    }

    pub fn max(self, o: Self) -> Self {
        if self.v >= o.v {
            self
        } else {
            o
        }
    }

    pub fn min(self, o: Self) -> Self {
        if self.v <= o.v {
            self
        } else {
            o
        }
    }
}

impl<const N: usize> Add for Dual<N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut d = self.d;
        for (a, b) in d.iter_mut().zip(o.d) {
            *a += b;
        }
        Dual { v: self.v + o.v, d }
    }
}

impl<const N: usize> Sub for Dual<N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}

impl<const N: usize> Neg for Dual<N> {
    type Output = Self;
    fn neg(self) -> Self {
        Dual {
            v: -self.v,
            d: self.d.map(|x| -x),
        }
    }
}

impl<const N: usize> Mul for Dual<N> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let mut d = [0.0; N];
        for (k, x) in d.iter_mut().enumerate() {
            *x = self.d[k] * o.v + self.v * o.d[k];
        }
        Dual { v: self.v * o.v, d }
    }
}

impl<const N: usize> Div for Dual<N> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let mut d = [0.0; N];
        for (k, x) in d.iter_mut().enumerate() {
            *x = (self.d[k] * o.v - self.v * o.d[k]) / (o.v * o.v);
        }
        Dual { v: self.v / o.v, d }
    }
}

macro_rules! scalar_ops {
    ($($tr:ident $f:ident),*) => {$(
        impl<const N: usize> $tr<f64> for Dual<N> {
            type Output = Self;
            fn $f(self, o: f64) -> Self {
                self.$f(Dual::cst(o))
            }
        }
        impl<const N: usize> $tr<Dual<N>> for f64 {
            type Output = Dual<N>;
            fn $f(self, o: Dual<N>) -> Dual<N> {
                Dual::cst(self).$f(o)
            }
        }
    )*};
}
scalar_ops!(Add add, Sub sub, Mul mul);

impl<const N: usize> Div<f64> for Dual<N> {
    type Output = Self;
    /// Division by a constant; dividing by infinity (an absent Early voltage
    /// or knee current) gives exactly zero.
    fn div(self, o: f64) -> Self {
        let r = 1.0 / o;
        Dual {
            v: self.v * r,
            d: self.d.map(|x| x * r),
        }
    }
}

impl<const N: usize> Div<Dual<N>> for f64 {
    type Output = Dual<N>;
    fn div(self, o: Dual<N>) -> Dual<N> {
        Dual::cst(self) / o
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivatives() {
        let x = Dual::<2>::var(0, 2.0);
        let y = Dual::<2>::var(1, 3.0);
        let f = x * y + (x / y).exp() - y.sqrt() * 2.0 + x.powf(3.0) - (1.0 - x).max(y.ln());
        let dfdx = 3.0 + (2.0f64 / 3.0).exp() / 3.0 + 12.0; // max picks ln(y)
        let dfdy = 2.0 - (2.0f64 / 3.0).exp() * 2.0 / 9.0 - 1.0 / 3.0f64.sqrt() - 1.0 / 3.0;
        assert!((f.d[0] - dfdx).abs() < 1e-12);
        assert!((f.d[1] - dfdy).abs() < 1e-12);
    }
}
