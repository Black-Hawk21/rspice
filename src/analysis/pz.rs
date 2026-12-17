//! `.pz`: poles and zeros of a transfer function, as ngspice's pole-zero
//! analysis defines them (`pzan.c`, `cktpzset.c`, `cktpzld.c`; Berkeley
//! SPICE3, BSD licence).
//!
//! The circuit is linearised at its operating point into `Y(s) = G + sC`.
//! As in ngspice, an independent voltage source with an `AC` value is
//! opened and one without is shorted; current sources are open. A unit
//! current is driven into the input port, and by Cramer's rule:
//! - the zeros are the roots of `det` of `Y` with the output column
//!   replaced by the drive (`Vo/Ii`);
//! - the poles of a current input (`CUR`) are the roots of `det Y`, and of
//!   a voltage input (`VOL`) the roots of `det` of `Y` with the input
//!   column replaced by the drive (`Vi/Ii`).
//!
//! ngspice finds these roots with Muller's method on the determinant;
//! here they are the finite generalised eigenvalues of the pencil
//! `(G', C')`, computed by shift-and-invert (`det(K + (s - s0) C') = 0`
//! with `K = G' + s0 C'`) and the Hessenberg QR algorithm, then polished by
//! Newton steps on the determinant. Roots are in rad/s, sorted by real
//! part with complex ones followed by their conjugates, as ngspice lists
//! them.

use super::mna::Layout;
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, ElementKind, PzInput};
use crate::complex::Complex;
use crate::linalg::dense;

/// The roots found: poles, then zeros.
#[derive(Debug, Clone, PartialEq)]
pub struct PzResult {
    pub poles: Vec<Complex>,
    pub zeros: Vec<Complex>,
}

impl PzResult {
    /// One row: `re(pole(1))`, `im(pole(1))`, ..., `re(zero(1))`, ...
    pub fn to_waveforms(&self) -> Waveforms {
        let mut names = Vec::new();
        let mut data = Vec::new();
        for (kind, roots) in [("pole", &self.poles), ("zero", &self.zeros)] {
            for (k, z) in roots.iter().enumerate() {
                names.push(format!("re({}({}))", kind, k + 1));
                data.push(vec![z.re]);
                names.push(format!("im({}({}))", kind, k + 1));
                data.push(vec![z.im]);
            }
        }
        Waveforms {
            scale: String::new(),
            time: vec![0.0],
            names,
            data,
        }
    }
}

/// Dense real matrix, row-major.
#[derive(Clone)]
struct Dense {
    n: usize,
    a: Vec<f64>,
}

impl Dense {
    fn zeros(n: usize) -> Dense {
        Dense {
            n,
            a: vec![0.0; n * n],
        }
    }
    fn at(&self, r: usize, c: usize) -> f64 {
        self.a[r * self.n + c]
    }
    fn at_mut(&mut self, r: usize, c: usize) -> &mut f64 {
        &mut self.a[r * self.n + c]
    }
    fn zero_col(&mut self, c: usize) {
        for r in 0..self.n {
            *self.at_mut(r, c) = 0.0;
        }
    }
    fn add_col(&mut self, to: usize, from: usize) {
        for r in 0..self.n {
            let v = self.at(r, from);
            *self.at_mut(r, to) += v;
        }
    }
    fn zero_row(&mut self, r: usize) {
        for c in 0..self.n {
            *self.at_mut(r, c) = 0.0;
        }
    }
}

/// Run the deck's `.pz` analysis.
pub fn pz(c: &Circuit) -> Result<PzResult, SimError> {
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.pz.as_ref().ok_or(SimError::NoAnalysis)?;
    if c.elements
        .iter()
        .any(|e| matches!(e.kind, ElementKind::TLine { .. } | ElementKind::Ltra { .. }))
    {
        return Err(SimError::BadAnalysis(
            ".pz: transmission lines are not supported (as in ngspice)".into(),
        ));
    }
    let (layout, op) = super::ac::small_signal_op(c, ".pz")?;
    let (g, cm) = pencil(c, &layout, &op);
    let node = |name: &str| Layout::row(c.node_index[name]);
    let (ip, in_) = (node(&spec.in_pos), node(&spec.in_neg));
    let (op_, on) = (node(&spec.out_pos), node(&spec.out_neg));
    let mut result = PzResult {
        poles: Vec::new(),
        zeros: Vec::new(),
    };
    if spec.poles {
        let (g2, c2) = match spec.input {
            PzInput::Current => (g.clone(), cm.clone()),
            PzInput::Voltage => drive(&g, &cm, (ip, in_), (ip, in_)),
        };
        result.poles = roots(&g2, &c2).map_err(SimError::BadAnalysis)?;
    }
    if spec.zeros {
        let (g2, c2) = drive(&g, &cm, (ip, in_), (op_, on));
        result.zeros = roots(&g2, &c2).map_err(SimError::BadAnalysis)?;
    }
    Ok(result)
}

/// `G` and `C` of the linearised circuit with ngspice's pole-zero source
/// treatment.
fn pencil(c: &Circuit, layout: &Layout, op: &[f64]) -> (Dense, Dense) {
    let n = layout.size;
    let mut g = Dense::zeros(n);
    let mut cm = Dense::zeros(n);
    // Every element is affine in jw: Y(j0) = G, Y(j1) = G + jC.
    let (y0, _) = layout.ac_system_undelayed(c, op, 0.0);
    for (r, k, v) in y0.entries() {
        *g.at_mut(r, k) += v.re;
    }
    let (y1, _) = layout.ac_system_undelayed(c, op, 1.0);
    for (r, k, v) in y1.entries() {
        *cm.at_mut(r, k) += v.im;
    }
    for (e, br) in c.elements.iter().zip(&layout.branch) {
        if let (ElementKind::VoltageSource { ac: Some(_), .. }, Some(b)) = (&e.kind, br) {
            // An AC source is opened: its branch current is zero.
            g.zero_row(*b);
            cm.zero_row(*b);
            *g.at_mut(*b, *b) = 1.0;
        }
    }
    (g, cm)
}

/// `cktpzset.c`/`cktpzld.c`: replace the solution column (the positive
/// output node, or the negative one if that is ground, with the negative
/// one's column absorbing it) by a unit current drive into the input port.
fn drive(
    g: &Dense,
    cm: &Dense,
    input: (Option<usize>, Option<usize>),
    output: (Option<usize>, Option<usize>),
) -> (Dense, Dense) {
    let (mut g, mut cm) = (g.clone(), cm.clone());
    let (sol, balance) = match output {
        (Some(p), n) => (p, n),
        (None, Some(n)) => (n, None),
        (None, None) => unreachable!("checked by the parser"),
    };
    if let Some(b) = balance {
        g.add_col(b, sol);
        cm.add_col(b, sol);
    }
    g.zero_col(sol);
    cm.zero_col(sol);
    if let Some(p) = input.0 {
        *g.at_mut(p, sol) = 1.0;
    }
    if let Some(n) = input.1 {
        *g.at_mut(n, sol) = -1.0;
    }
    (g, cm)
}

/// Finite roots of `det(G + sC)`.
fn roots(g: &Dense, cm: &Dense) -> Result<Vec<Complex>, String> {
    let n = g.n;
    if n == 0 {
        return Ok(Vec::new());
    }
    let gmax = g.a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let cmax = cm.a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    if cmax == 0.0 {
        return Ok(Vec::new());
    }
    let scale = if gmax > 0.0 { gmax / cmax } else { 1.0 };
    // Shift: a real s0 where G + s0 C is well conditioned. Positive shifts
    // first (most circuits have their poles in the left half plane).
    let mut fact = None;
    for f in [
        0.7317, 1.913, 0.2113, 5.371, 0.0471, 23.9, -0.613, -3.17, 0.00731, 97.3,
    ] {
        let s0 = f * scale;
        let mut k = dense::Matrix::<f64>::zeros(n);
        for r in 0..n {
            for col in 0..n {
                let v = g.at(r, col) + s0 * cm.at(r, col);
                if v != 0.0 {
                    k.add(r, col, v);
                }
            }
        }
        if let Ok(lu) = dense::Lu::factor(&k) {
            if let Some(rc) = rcond_ok(&lu, n) {
                if rc {
                    fact = Some((s0, lu));
                    break;
                }
            }
        }
    }
    let Some((s0, lu)) = fact else {
        return Err(".pz: the transfer function is degenerate (det is zero for every s)".into());
    };
    // B = K^-1 C, column by column.
    let mut b = Dense::zeros(n);
    let mut col = vec![0.0; n];
    for j in 0..n {
        for (r, v) in col.iter_mut().enumerate() {
            *v = cm.at(r, j);
        }
        let x = lu.solve(&col);
        for (r, v) in x.into_iter().enumerate() {
            *b.at_mut(r, j) = v;
        }
    }
    let mu = eigenvalues(b).ok_or(".pz: eigenvalue iteration did not converge")?;
    let mumax = mu.iter().fold(0.0f64, |m, z| m.max(z.abs()));
    let mut out: Vec<Complex> = mu
        .into_iter()
        .filter(|z| z.abs() > 1e-9 * mumax && z.abs() > 0.0)
        .map(|m| Complex::from(s0) - Complex::from(1.0) / m)
        .filter(|s| s.im >= 0.0)
        .map(|s| polish(g, cm, s))
        .collect();
    out.sort_by(|a, b| (a.re, -a.im).partial_cmp(&(b.re, -b.im)).unwrap());
    let mut with_conj = Vec::new();
    for s in out {
        let tiny = 1e-9 * s.abs();
        if s.im.abs() <= tiny {
            with_conj.push(Complex::new(s.re, 0.0));
        } else {
            with_conj.push(s);
            with_conj.push(Complex::new(s.re, -s.im));
        }
    }
    Ok(with_conj)
}

/// Whether a factored matrix is far enough from singular to shift with.
fn rcond_ok(lu: &dense::Lu<f64>, n: usize) -> Option<bool> {
    // Estimate with a few solves: the solution of K x = e must stay finite
    // and not explode.
    let mut worst: f64 = 0.0;
    for k in 0..n.min(8) {
        let mut e = vec![0.0; n];
        e[(k * 7919) % n] = 1.0;
        let x = lu.solve(&e);
        if x.iter().any(|v| !v.is_finite()) {
            return Some(false);
        }
        worst = worst.max(x.iter().fold(0.0f64, |m, v| m.max(v.abs())));
    }
    Some(worst < 1e14)
}

/// A few Newton steps on `det(G + sC)`, using `d/ds ln det = tr((G+sC)^-1 C)`.
fn polish(g: &Dense, cm: &Dense, s: Complex) -> Complex {
    let n = g.n;
    let mut s = s;
    for _ in 0..3 {
        let mut a = dense::Matrix::<Complex>::zeros(n);
        for r in 0..n {
            for col in 0..n {
                let v = Complex::from(g.at(r, col)) + s * Complex::from(cm.at(r, col));
                if v.re != 0.0 || v.im != 0.0 {
                    a.add(r, col, v);
                }
            }
        }
        let Ok(lu) = dense::Lu::factor(&a) else {
            return s; // exactly singular: s is a root
        };
        let mut tr = Complex::ZERO;
        for j in 0..n {
            let colv: Vec<Complex> = (0..n).map(|r| Complex::from(cm.at(r, j))).collect();
            if colv.iter().all(|v| v.re == 0.0 && v.im == 0.0) {
                continue;
            }
            tr += lu.solve(&colv)[j];
        }
        if tr.abs() == 0.0 || !tr.re.is_finite() || !tr.im.is_finite() {
            return s;
        }
        let step = Complex::from(1.0) / tr;
        let next = s - step;
        if !(next.re.is_finite() && next.im.is_finite()) || step.abs() > 1e-3 * s.abs().max(1e-30) {
            // Newton would move far: keep the eigenvalue estimate.
            return s;
        }
        s = next;
        if step.abs() <= 1e-15 * s.abs() {
            break;
        }
    }
    s
}

/// Eigenvalues of a real matrix: balancing, reduction to Hessenberg form
/// by elimination and the Francis double-shift QR algorithm (EISPACK's
/// `balanc`, `elmhes` and `hqr`).
fn eigenvalues(mut m: Dense) -> Option<Vec<Complex>> {
    balance(&mut m);
    hessenberg(&mut m);
    hqr(&mut m)
}

fn balance(m: &mut Dense) {
    const RADIX: f64 = 2.0;
    let n = m.n;
    let sqrdx = RADIX * RADIX;
    let mut done = false;
    while !done {
        done = true;
        for i in 0..n {
            let (mut r, mut c) = (0.0, 0.0);
            for j in 0..n {
                if j != i {
                    c += m.at(j, i).abs();
                    r += m.at(i, j).abs();
                }
            }
            if c != 0.0 && r != 0.0 {
                let mut g = r / RADIX;
                let mut f = 1.0;
                let s = c + r;
                while c < g {
                    f *= RADIX;
                    c *= sqrdx;
                }
                g = r * RADIX;
                while c > g {
                    f /= RADIX;
                    c /= sqrdx;
                }
                if (c + r) / f < 0.95 * s {
                    done = false;
                    let g = 1.0 / f;
                    for j in 0..n {
                        *m.at_mut(i, j) *= g;
                    }
                    for j in 0..n {
                        *m.at_mut(j, i) *= f;
                    }
                }
            }
        }
    }
}

fn hessenberg(m: &mut Dense) {
    let n = m.n;
    for mm in 1..n.saturating_sub(1) {
        let mut x: f64 = 0.0;
        let mut i = mm;
        for j in mm..n {
            if m.at(j, mm - 1).abs() > x.abs() {
                x = m.at(j, mm - 1);
                i = j;
            }
        }
        if i != mm {
            for j in (mm - 1)..n {
                let (a, b) = (m.at(i, j), m.at(mm, j));
                *m.at_mut(i, j) = b;
                *m.at_mut(mm, j) = a;
            }
            for j in 0..n {
                let (a, b) = (m.at(j, i), m.at(j, mm));
                *m.at_mut(j, i) = b;
                *m.at_mut(j, mm) = a;
            }
        }
        if x != 0.0 {
            for i in (mm + 1)..n {
                let mut y = m.at(i, mm - 1);
                if y != 0.0 {
                    y /= x;
                    *m.at_mut(i, mm - 1) = y;
                    for j in mm..n {
                        let v = m.at(mm, j);
                        *m.at_mut(i, j) -= y * v;
                    }
                    for j in 0..n {
                        let v = m.at(j, i);
                        *m.at_mut(j, mm) += y * v;
                    }
                }
            }
        }
    }
    // Clear the multipliers left below the subdiagonal.
    for r in 0..n {
        for c in 0..r.saturating_sub(1) {
            *m.at_mut(r, c) = 0.0;
        }
    }
}

/// `hqr` with 1-based indices as in the original.
#[allow(unused_assignments, clippy::needless_range_loop)]
fn hqr(m: &mut Dense) -> Option<Vec<Complex>> {
    let n = m.n;
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    for i in 0..n {
        for j in 0..n {
            a[i + 1][j + 1] = m.at(i, j);
        }
    }
    let mut wr = vec![0.0; n + 1];
    let mut wi = vec![0.0; n + 1];
    let sign = |a: f64, b: f64| if b >= 0.0 { a.abs() } else { -a.abs() };
    let mut anorm = 0.0;
    for i in 1..=n {
        for j in (i.max(2) - 1)..=n {
            anorm += a[i][j].abs();
        }
    }
    let mut nn = n as isize;
    let mut t = 0.0;
    let (mut p, mut q, mut r, mut s, mut w, mut x, mut y, mut z): (
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
    ) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    while nn >= 1 {
        let mut its = 0;
        loop {
            let nu = nn as usize;
            let mut l = nu;
            while l >= 2 {
                s = a[l - 1][l - 1].abs() + a[l][l].abs();
                if s == 0.0 {
                    s = anorm;
                }
                if a[l][l - 1].abs() + s == s {
                    a[l][l - 1] = 0.0;
                    break;
                }
                l -= 1;
            }
            x = a[nu][nu];
            if l == nu {
                wr[nu] = x + t;
                wi[nu] = 0.0;
                nn -= 1;
            } else {
                y = a[nu - 1][nu - 1];
                w = a[nu][nu - 1] * a[nu - 1][nu];
                if l == nu - 1 {
                    p = 0.5 * (y - x);
                    q = p * p + w;
                    z = q.abs().sqrt();
                    x += t;
                    if q >= 0.0 {
                        z = p + sign(z, p);
                        wr[nu - 1] = x + z;
                        wr[nu] = x + z;
                        if z != 0.0 {
                            wr[nu] = x - w / z;
                        }
                        wi[nu - 1] = 0.0;
                        wi[nu] = 0.0;
                    } else {
                        wr[nu - 1] = x + p;
                        wr[nu] = x + p;
                        wi[nu - 1] = -z;
                        wi[nu] = z;
                    }
                    nn -= 2;
                } else {
                    if its == 60 {
                        return None;
                    }
                    if its > 0 && its % 10 == 0 {
                        t += x;
                        for i in 1..=nu {
                            a[i][i] -= x;
                        }
                        s = a[nu][nu - 1].abs() + a[nu - 1][nu - 2].abs();
                        x = 0.75 * s;
                        y = x;
                        w = -0.4375 * s * s;
                    }
                    its += 1;
                    let mut mm = nu - 2;
                    loop {
                        z = a[mm][mm];
                        r = x - z;
                        s = y - z;
                        p = (r * s - w) / a[mm + 1][mm] + a[mm][mm + 1];
                        q = a[mm + 1][mm + 1] - z - r - s;
                        r = a[mm + 2][mm + 1];
                        s = p.abs() + q.abs() + r.abs();
                        p /= s;
                        q /= s;
                        r /= s;
                        if mm == l {
                            break;
                        }
                        let u = a[mm][mm - 1].abs() * (q.abs() + r.abs());
                        let v =
                            p.abs() * (a[mm - 1][mm - 1].abs() + z.abs() + a[mm + 1][mm + 1].abs());
                        if u + v == v {
                            break;
                        }
                        mm -= 1;
                    }
                    for i in (mm + 2)..=nu {
                        a[i][i - 2] = 0.0;
                        if i != mm + 2 {
                            a[i][i - 3] = 0.0;
                        }
                    }
                    let mut k = mm;
                    while k < nu {
                        if k != mm {
                            p = a[k][k - 1];
                            q = a[k + 1][k - 1];
                            r = 0.0;
                            if k != nu - 1 {
                                r = a[k + 2][k - 1];
                            }
                            x = p.abs() + q.abs() + r.abs();
                            if x != 0.0 {
                                p /= x;
                                q /= x;
                                r /= x;
                            }
                        }
                        s = sign((p * p + q * q + r * r).sqrt(), p);
                        if s != 0.0 {
                            if k == mm {
                                if l != mm {
                                    a[k][k - 1] = -a[k][k - 1];
                                }
                            } else {
                                a[k][k - 1] = -s * x;
                            }
                            p += s;
                            x = p / s;
                            y = q / s;
                            z = r / s;
                            q /= p;
                            r /= p;
                            for j in k..=nu {
                                p = a[k][j] + q * a[k + 1][j];
                                if k != nu - 1 {
                                    p += r * a[k + 2][j];
                                    a[k + 2][j] -= p * z;
                                }
                                a[k + 1][j] -= p * y;
                                a[k][j] -= p * x;
                            }
                            let mmin = if nu < k + 3 { nu } else { k + 3 };
                            for i in l..=mmin {
                                p = x * a[i][k] + y * a[i][k + 1];
                                if k != nu - 1 {
                                    p += z * a[i][k + 2];
                                    a[i][k + 2] -= p * r;
                                }
                                a[i][k + 1] -= p * q;
                                a[i][k] -= p;
                            }
                        }
                        k += 1;
                    }
                }
            }
            if nn < 1 || l as isize >= nn - 1 {
                break;
            }
        }
    }
    Some((1..=n).map(|i| Complex::new(wr[i], wi[i])).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigenvalues_of_known_matrices() {
        // Companion matrix of (x - 1)(x - 2)(x^2 + 4).
        // x^4 - 3x^3 + 6x^2 - 12x + 8
        let mut m = Dense::zeros(4);
        let coef = [-8.0, 12.0, -6.0, 3.0];
        for i in 1..4 {
            *m.at_mut(i, i - 1) = 1.0;
        }
        for (i, c) in coef.iter().enumerate() {
            *m.at_mut(i, 3) = *c;
        }
        let mut ev = eigenvalues(m).unwrap();
        ev.sort_by(|a, b| (a.re, a.im).partial_cmp(&(b.re, b.im)).unwrap());
        let want = [(0.0, -2.0), (0.0, 2.0), (1.0, 0.0), (2.0, 0.0)];
        for (z, w) in ev.iter().zip(want) {
            assert!(
                (z.re - w.0).abs() < 1e-9 && (z.im - w.1).abs() < 1e-9,
                "{:?}",
                ev
            );
        }
    }
}
