//! Small-signal distortion `.disto` (ngspice's `distoan.c`): second and
//! third harmonics of sources with `DISTOF1`, or with `DISTOF2` too the
//! intermodulation products at f1 + f2, f1 - f2 and 2 f1 - f2 (f2 fixed at
//! FSTART * F2OVERF1 while f1 sweeps, as in ngspice), by a
//! Volterra-series expansion around the operating point.
//!
//! ngspice expands each device model in its own `*disto.c` code. Here
//! every device takes part through its conductance and capacitance
//! matrices, differentiated numerically along the first- and second-order
//! solutions: currents `i(v)` contribute `(1/2) d2i[a, b]` and `(1/6)
//! d3i[a, b, c]`, capacitances `C(v) dv/dt` contribute `dC[a] (jw_b b)` and
//! `(1/2) d2C[a, b] (jw_c c)` for every ordering of the tones that sums to
//! the output frequency. Results are amplitudes of the output sinusoids,
//! as ngspice reports them: sources excite half-amplitude phasors and the
//! responses are doubled (f1 + f2 and f1 - f2 by four, 2 f1 - f2 by six in
//! ngspice's scaling, which these products match).

use super::ac::small_signal_op;
use super::mna::Layout;
use super::{AcResult, SimError};
use crate::circuit::{AcVariation, Circuit, ElementKind, NodeId};
use crate::complex::Complex;
use crate::devices::bjt::VBE_DELAYED;
use crate::devices::{terminal_voltages, Device, Mat, MAX_TERMINALS};
use crate::linalg::Lu;
use std::f64::consts::PI;

/// `.disto DEC|OCT|LIN N FSTART FSTOP [F2OVERF1]`.
#[derive(Debug, Clone, PartialEq)]
pub struct DistoSpec {
    pub variation: AcVariation,
    pub points: usize,
    pub fstart: f64,
    pub fstop: f64,
    pub f2overf1: Option<f64>,
}

impl DistoSpec {
    /// The frequencies of `DISTOan` (its own stepping, not `.ac`'s).
    pub fn frequencies(&self, reltol: f64) -> Vec<f64> {
        let n = self.points as f64;
        let (delta, tol) = match self.variation {
            AcVariation::Dec => {
                let d = (10f64.ln() / n).exp();
                (d, d * self.fstop * reltol)
            }
            AcVariation::Oct => {
                let d = (2f64.ln() / n).exp();
                (d, d * self.fstop * reltol)
            }
            AcVariation::Lin => {
                let d = (self.fstop - self.fstart) / (n + 1.0);
                (d, d * reltol)
            }
        };
        let mut out = Vec::new();
        let mut f = self.fstart;
        while f <= self.fstop + tol {
            out.push(f);
            match self.variation {
                AcVariation::Lin => {
                    if delta == 0.0 {
                        break;
                    }
                    f += delta;
                }
                _ => {
                    if delta == 1.0 {
                        break;
                    }
                    f *= delta;
                }
            }
            if out.len() > 10_000_000 {
                break;
            }
        }
        out
    }
}

/// A source's `DISTOF1` / `DISTOF2` input: element index, which (1 or 2),
/// magnitude and phase in degrees.
#[derive(Debug, Clone, PartialEq)]
pub struct DistoSource {
    pub element: usize,
    pub which: u8,
    pub mag: f64,
    pub phase: f64,
}

/// The `.disto` results: harmonics, or intermodulation products.
#[derive(Debug, Clone)]
pub enum DistoResult {
    Harmonics {
        second: AcResult,
        third: AcResult,
    },
    Intermod {
        sum: AcResult,
        diff: AcResult,
        third: AcResult,
    },
}

/// Step for the numerical derivatives of device matrices (volts).
const H: f64 = 2e-5;

/// Conductance and capacitance (with Meyer) matrices of `d` at terminal
/// voltages `v`. A BJT with excess phase has one more unknown, its delayed
/// base-emitter voltage ([`VBE_DELAYED`]).
fn matrices(d: &Device, v: &[f64; MAX_TERMINALS]) -> (Mat, Mat) {
    let mut e = d.eval(v);
    if let Some(q) = d.excess_phase() {
        q.delayed_conductances(&mut e, v);
    }
    let mut c = e.c;
    for (row, m) in c.iter_mut().zip(e.meyer) {
        for (a, b) in row.iter_mut().zip(m) {
            *a += b;
        }
    }
    (e.g, c)
}

type CMat = [[Complex; MAX_TERMINALS]; MAX_TERMINALS];

fn czero() -> CMat {
    [[Complex::ZERO; MAX_TERMINALS]; MAX_TERMINALS]
}

/// Derivatives of one device's matrices around its operating point.
struct DevDeriv<'a> {
    d: &'a Device,
    v0: [f64; MAX_TERMINALS],
    g0: Mat,
    c0: Mat,
    n: usize,
}

impl DevDeriv<'_> {
    fn at(&self, dir: &[f64; MAX_TERMINALS], s: f64) -> (Mat, Mat) {
        let mut v = self.v0;
        for k in 0..self.n {
            v[k] += s * dir[k];
        }
        matrices(self.d, &v)
    }

    /// First and second directional differences along the real direction
    /// `z`: (dG, dC) and (d2G, d2C), scaled to `z`.
    fn real_diffs(&self, z: &[f64; MAX_TERMINALS]) -> ((Mat, Mat), (Mat, Mat)) {
        let norm = z[..self.n].iter().map(|x| x * x).sum::<f64>().sqrt();
        let zero = [[0.0; MAX_TERMINALS]; MAX_TERMINALS];
        if norm == 0.0 {
            return ((zero, zero), (zero, zero));
        }
        let mut u = [0.0; MAX_TERMINALS];
        for k in 0..self.n {
            u[k] = z[k] / norm;
        }
        let (gp, cp) = self.at(&u, H);
        let (gm, cm) = self.at(&u, -H);
        let mut d1 = (zero, zero);
        let mut d2 = (zero, zero);
        for i in 0..self.n {
            for j in 0..self.n {
                d1.0[i][j] = norm * (gp[i][j] - gm[i][j]) / (2.0 * H);
                d1.1[i][j] = norm * (cp[i][j] - cm[i][j]) / (2.0 * H);
                d2.0[i][j] = norm * norm * (gp[i][j] - 2.0 * self.g0[i][j] + gm[i][j]) / (H * H);
                d2.1[i][j] = norm * norm * (cp[i][j] - 2.0 * self.c0[i][j] + cm[i][j]) / (H * H);
            }
        }
        (d1, d2)
    }

    /// dG[a], dC[a] for complex `a`.
    fn first(&self, a: &[Complex; MAX_TERMINALS]) -> (CMat, CMat) {
        let re = a.map(|z| z.re);
        let im = a.map(|z| z.im);
        let ((gr, cr), _) = self.real_diffs(&re);
        let ((gi, ci), _) = self.real_diffs(&im);
        let mut g = czero();
        let mut c = czero();
        for i in 0..self.n {
            for j in 0..self.n {
                g[i][j] = Complex::new(gr[i][j], gi[i][j]);
                c[i][j] = Complex::new(cr[i][j], ci[i][j]);
            }
        }
        (g, c)
    }

    /// Symmetric second differences d2J[x, y] of real directions, by
    /// polarisation.
    fn second_real(&self, x: &[f64; MAX_TERMINALS], y: &[f64; MAX_TERMINALS]) -> (Mat, Mat) {
        let mut s = [0.0; MAX_TERMINALS];
        let mut t = [0.0; MAX_TERMINALS];
        for k in 0..self.n {
            s[k] = x[k] + y[k];
            t[k] = x[k] - y[k];
        }
        let (_, (gs, cs)) = self.real_diffs(&s);
        let (_, (gt, ct)) = self.real_diffs(&t);
        let mut g = [[0.0; MAX_TERMINALS]; MAX_TERMINALS];
        let mut c = g;
        for i in 0..self.n {
            for j in 0..self.n {
                g[i][j] = 0.25 * (gs[i][j] - gt[i][j]);
                c[i][j] = 0.25 * (cs[i][j] - ct[i][j]);
            }
        }
        (g, c)
    }

    /// d2G[a, b], d2C[a, b] for complex `a`, `b`.
    fn second(&self, a: &[Complex; MAX_TERMINALS], b: &[Complex; MAX_TERMINALS]) -> (CMat, CMat) {
        let (ar, ai) = (a.map(|z| z.re), a.map(|z| z.im));
        let (br, bi) = (b.map(|z| z.re), b.map(|z| z.im));
        let rr = self.second_real(&ar, &br);
        let ii = self.second_real(&ai, &bi);
        let ri = self.second_real(&ar, &bi);
        let ir = self.second_real(&ai, &br);
        let mut g = czero();
        let mut c = czero();
        for i in 0..self.n {
            for j in 0..self.n {
                g[i][j] = Complex::new(rr.0[i][j] - ii.0[i][j], ri.0[i][j] + ir.0[i][j]);
                c[i][j] = Complex::new(rr.1[i][j] - ii.1[i][j], ri.1[i][j] + ir.1[i][j]);
            }
        }
        (g, c)
    }
}

/// A component of the response: terminal-voltage phasors of every device
/// (from the node solution) at angular frequency `w`.
#[derive(Clone)]
struct Tone {
    x: Vec<Complex>,
    w: f64,
}

impl Tone {
    fn conj(&self) -> Tone {
        Tone {
            x: self.x.iter().map(|z| z.conj()).collect(),
            w: -self.w,
        }
    }

    fn at(&self, d: &Device) -> [Complex; MAX_TERMINALS] {
        let mut v = [Complex::ZERO; MAX_TERMINALS];
        for (k, &n) in d.nodes.iter().enumerate() {
            v[k] = voltage(&self.x, n);
        }
        if let Some(q) = d.excess_phase() {
            let (sin, cos) = (self.w * q.excess_delay()).sin_cos();
            v[VBE_DELAYED] = (v[1] - v[2]) * Complex::new(cos, -sin);
        }
        v
    }
}

fn voltage(x: &[Complex], n: NodeId) -> Complex {
    if n == 0 {
        Complex::ZERO
    } else {
        x[n - 1]
    }
}

fn mat_vec(m: &CMat, v: &[Complex; MAX_TERMINALS], n: usize) -> [Complex; MAX_TERMINALS] {
    let mut out = [Complex::ZERO; MAX_TERMINALS];
    for i in 0..n {
        for j in 0..n {
            out[i] += m[i][j] * v[j];
        }
    }
    out
}

/// Device currents of second order for the ordered pairs `pairs`, and of
/// third order for the ordered triples `triples`, added into the
/// right-hand side `b` (with the sign of an excitation).
fn nonlinear_rhs(
    c: &Circuit,
    op: &[f64],
    pairs: &[(&Tone, &Tone)],
    triples: &[(&Tone, &Tone, &Tone)],
    b: &mut [Complex],
) {
    for d in &c.devices {
        let mut n = d.nodes.len();
        let mut v0 = terminal_voltages(d, op);
        if d.excess_phase().is_some() {
            n = VBE_DELAYED + 1;
            v0[VBE_DELAYED] = v0[1] - v0[2];
        }
        let (g0, c0) = matrices(d, &v0);
        let dd = DevDeriv { d, v0, g0, c0, n };
        let mut cur = [Complex::ZERO; MAX_TERMINALS];
        for (k, l) in pairs {
            let (vk, vl) = (k.at(d), l.at(d));
            let (dg, dc) = dd.first(&vk);
            let a = mat_vec(&dg, &vl, n);
            let q = mat_vec(&dc, &vl, n);
            let jw = Complex::new(0.0, l.w);
            for t in 0..n {
                cur[t] += a[t] * 0.5 + jw * q[t];
            }
        }
        for (k, l, m) in triples {
            let (vk, vl, vm) = (k.at(d), l.at(d), m.at(d));
            let (d2g, d2c) = dd.second(&vk, &vl);
            let a = mat_vec(&d2g, &vm, n);
            let q = mat_vec(&d2c, &vm, n);
            let jw = Complex::new(0.0, m.w);
            for t in 0..n {
                cur[t] += a[t] * (1.0 / 6.0) + jw * q[t] * 0.5;
            }
        }
        for (t, &node) in d.nodes.iter().enumerate() {
            if let Some(r) = Layout::row(node) {
                b[r] -= cur[t];
            }
        }
    }
}

/// Right-hand side of the `which` (1 or 2) distortion inputs.
fn source_rhs(c: &Circuit, layout: &Layout, which: u8) -> Vec<Complex> {
    let mut b = vec![Complex::ZERO; layout.size];
    for s in c.disto_sources.iter().filter(|s| s.which == which) {
        let e = &c.elements[s.element];
        let p = Complex::from_polar_deg(0.5 * s.mag, s.phase);
        match e.kind {
            ElementKind::VoltageSource { .. } => b[layout.branch[s.element].unwrap()] = p,
            ElementKind::CurrentSource { .. } => {
                if let Some(r) = Layout::row(e.pos) {
                    b[r] -= p;
                }
                if let Some(r) = Layout::row(e.neg) {
                    b[r] += p;
                }
            }
            _ => {}
        }
    }
    b
}

/// Solve the small-signal system at angular frequency `w` for `b`.
fn solve(
    c: &Circuit,
    layout: &Layout,
    op: &[f64],
    w: f64,
    b: &[Complex],
) -> Result<Vec<Complex>, SimError> {
    let (m, _) = layout.ac_system(c, op, w);
    let lu = Lu::factor(&m).map_err(|e| SimError::SingularAc {
        unknown: layout.unknown_name(c, e.column),
        freq: w / (2.0 * PI),
    })?;
    Ok(lu.solve(b))
}

/// Run `.disto`.
pub fn disto(c: &Circuit) -> Result<DistoResult, SimError> {
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.disto.as_ref().ok_or(SimError::NoAnalysis)?;
    let (layout, op) = small_signal_op(c, ".disto")?;
    let (names, cols) = super::ac::signals(c, &layout);
    let freqs = spec.frequencies(c.options.reltol);
    let f2 = spec
        .f2overf1
        .filter(|_| c.disto_sources.iter().any(|s| s.which == 2));
    if spec.f2overf1.is_some() && f2.is_none() {
        return Err(SimError::BadAnalysis(
            ".disto: no source with f2 distortion input (DISTOF2)".into(),
        ));
    }
    let b1 = source_rhs(c, &layout, 1);
    let b2 = source_rhs(c, &layout, 2);
    let mut out: Vec<Vec<Vec<Complex>>> =
        vec![vec![Vec::new(); names.len()]; if f2.is_some() { 3 } else { 2 }];
    // f2 stays at FSTART * F2OVERF1 over the sweep (ngspice keeps it
    // constant, "to be compatible with spectre").
    let omega2 = f2.map(|r| 2.0 * PI * spec.fstart * r);
    let tone = |x: Vec<Complex>, w: f64| Tone { x, w };
    let tones_of = |x: &[Complex]| x[..c.num_nodes() - 1].to_vec();
    for &f in &freqs {
        let w1 = 2.0 * PI * f;
        let x1 = solve(c, &layout, &op, w1, &b1)?;
        let t1 = tone(tones_of(&x1), w1);
        let mut put = |set: usize, x: &[Complex], scale: f64| {
            for (col, &k) in out[set].iter_mut().zip(&cols) {
                col.push(x[k] * scale);
            }
        };
        match omega2 {
            None => {
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(c, &op, &[(&t1, &t1)], &[], &mut b);
                let x2 = solve(c, &layout, &op, 2.0 * w1, &b)?;
                let t2 = tone(tones_of(&x2), 2.0 * w1);
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(
                    c,
                    &op,
                    &[(&t1, &t2), (&t2, &t1)],
                    &[(&t1, &t1, &t1)],
                    &mut b,
                );
                let x3 = solve(c, &layout, &op, 3.0 * w1, &b)?;
                put(0, &x2, 2.0);
                put(1, &x3, 2.0);
            }
            Some(w2) => {
                let xb = solve(c, &layout, &op, w2, &b2)?;
                let tb = tone(tones_of(&xb), w2);
                let tbc = tb.conj();
                // f1 + f2
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(c, &op, &[(&t1, &tb), (&tb, &t1)], &[], &mut b);
                let xs = solve(c, &layout, &op, w1 + w2, &b)?;
                // f1 - f2
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(c, &op, &[(&t1, &tbc), (&tbc, &t1)], &[], &mut b);
                let xd = solve(c, &layout, &op, w1 - w2, &b)?;
                let td = tone(tones_of(&xd), w1 - w2);
                // 2 f1 (for 2 f1 - f2)
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(c, &op, &[(&t1, &t1)], &[], &mut b);
                let x2 = solve(c, &layout, &op, 2.0 * w1, &b)?;
                let t2 = tone(tones_of(&x2), 2.0 * w1);
                // 2 f1 - f2
                let mut b = vec![Complex::ZERO; layout.size];
                nonlinear_rhs(
                    c,
                    &op,
                    &[(&t2, &tbc), (&tbc, &t2), (&t1, &td), (&td, &t1)],
                    &[(&t1, &t1, &tbc), (&t1, &tbc, &t1), (&tbc, &t1, &t1)],
                    &mut b,
                );
                let x3 = solve(c, &layout, &op, 2.0 * w1 - w2, &b)?;
                put(0, &xs, 2.0);
                put(1, &xd, 2.0);
                put(2, &x3, 2.0);
            }
        }
    }
    let mk = |data: Vec<Vec<Complex>>| AcResult {
        freq: freqs.clone(),
        names: names.clone(),
        data,
    };
    let mut it = out.into_iter();
    Ok(if f2.is_some() {
        DistoResult::Intermod {
            sum: mk(it.next().unwrap()),
            diff: mk(it.next().unwrap()),
            third: mk(it.next().unwrap()),
        }
    } else {
        DistoResult::Harmonics {
            second: mk(it.next().unwrap()),
            third: mk(it.next().unwrap()),
        }
    })
}
