//! Modified nodal analysis: unknown layout and element stamps.
//!
//! Unknowns are the voltages of every non-ground node, followed by one branch
//! current for each voltage source and each inductor. A branch current is
//! positive when it flows into the element's positive terminal, through the
//! element, and out of the negative terminal (the SPICE convention, so a
//! battery delivering power reports a negative current).

use crate::circuit::{Circuit, ElementKind, NodeId, TimeScale};
use crate::complex::Complex;
use crate::linalg::{CMatrix, Matrix, Pattern, Scalar};
use std::sync::{Arc, Mutex};

/// Conductance from every node to ground in the DC operating point, so nodes
/// that only touch capacitors still have a defined voltage.
pub const GMIN: f64 = 1e-12;

/// Highest Gear (BDF) order, as in ngspice.
pub const MAX_ORDER: usize = 6;

/// Integration formula of a transient step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Formula {
    /// Trapezoidal rule (order 2; order 1 is backward Euler).
    Trapezoidal,
    /// Gear / backward differentiation formula of order 1 to 6 (order 1 is
    /// backward Euler).
    Gear,
}

/// Integration of one transient step, as ngspice's `NIcomCof` and
/// `NIintegrate`: the current of a charge `q` (or the voltage of an
/// inductor's flux) at the end of the step is `ag[0] * q + history`, where
/// the history term ([`Step::history`]) depends only on earlier points. The
/// companion conductance of a capacitor is therefore `ag[0] * C`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Step {
    pub h: f64,
    pub formula: Formula,
    pub order: usize,
    pub ag: [f64; MAX_ORDER + 1],
}

impl Step {
    /// Coefficients for a step of `deltas[0]`, where `deltas[k]` (k = 1 to
    /// `order - 1`) are the accepted steps before it, newest first.
    /// Trapezoidal order 2 uses ngspice's `xmu` (0.5 is the plain
    /// trapezoidal rule; smaller values blend in backward Euler).
    pub fn new(formula: Formula, order: usize, deltas: &[f64], xmu: f64) -> Step {
        let h = deltas[0];
        let mut ag = [0.0; MAX_ORDER + 1];
        match (formula, order) {
            (_, 1) => {
                ag[0] = 1.0 / h;
                ag[1] = -1.0 / h;
            }
            (Formula::Trapezoidal, 2) => {
                ag[0] = 1.0 / h / (1.0 - xmu);
                ag[1] = xmu / (1.0 - xmu);
            }
            (Formula::Gear, n) if n <= MAX_ORDER => {
                // q'(t_n) = sum ag[i] q(t_n - s_i), exact for polynomials of
                // degree n, with s_i the distance back to point n - i. The
                // rows are scaled by h^j as in ngspice to avoid underflow.
                let mut m = [[0.0; MAX_ORDER + 2]; MAX_ORDER + 1];
                for (j, row) in m.iter_mut().enumerate().take(n + 1) {
                    let mut back = 0.0;
                    for i in 0..=n {
                        if i > 0 {
                            back += deltas[i - 1];
                        }
                        row[i] = if j == 0 {
                            1.0
                        } else {
                            (back / h).powi(j as i32)
                        };
                    }
                }
                m[1][n + 1] = -1.0 / h;
                ag[..=n].copy_from_slice(&solve_small(&mut m, n + 1)[..=n]);
            }
            _ => panic!("unsupported integration order {order} for {formula:?}"),
        }
        Step {
            h,
            formula,
            order,
            ag,
        }
    }

    /// The history term of `ag[0] * q + history`: `past[k]` is the charge
    /// (or flux) `k + 1` accepted points back and `last` its current (or
    /// voltage) at the last accepted point, which only the trapezoidal rule
    /// uses.
    pub fn history(&self, past: &[f64], last: f64) -> f64 {
        match (self.formula, self.order) {
            (Formula::Trapezoidal, 2) => -self.ag[0] * past[0] - self.ag[1] * last,
            _ => (1..=self.order).map(|k| self.ag[k] * past[k - 1]).sum(),
        }
    }
}

/// Solve the `n` x `n` system in `m`, whose column `n` is the right-hand
/// side, by Gaussian elimination with partial pivoting.
fn solve_small(m: &mut [[f64; MAX_ORDER + 2]; MAX_ORDER + 1], n: usize) -> [f64; MAX_ORDER + 1] {
    for col in 0..n {
        let piv = (col..n)
            .max_by(|&a, &b| m[a][col].abs().total_cmp(&m[b][col].abs()))
            .unwrap();
        m.swap(col, piv);
        let pivot = m[col];
        for row in m.iter_mut().take(n).skip(col + 1) {
            let f = row[col] / pivot[col];
            for (a, b) in row[col..=n].iter_mut().zip(&pivot[col..=n]) {
                *a -= f * b;
            }
        }
    }
    let mut x = [0.0; MAX_ORDER + 1];
    for r in (0..n).rev() {
        let mut v = m[r][n];
        for k in r + 1..n {
            v -= m[r][k] * x[k];
        }
        x[r] = v / m[r][r];
    }
    x
}

/// Initial state of a capacitor or inductor at the start of a transient.
#[derive(Debug, Clone, Copy, Default)]
pub struct History {
    /// Voltage across the element (pos minus neg).
    pub v: f64,
    /// Current through the element.
    pub i: f64,
}

#[derive(Debug, Clone)]
pub struct Layout {
    /// Number of non-ground nodes.
    pub nodes: usize,
    /// Branch-current unknown index for each element, if it has one.
    pub branch: Vec<Option<usize>>,
    /// Total number of unknowns.
    pub size: usize,
    /// Extra voltage sources pinning nodes (used for `.ic` in the DC solve).
    pub pins: Vec<(NodeId, f64)>,
    pin_base: usize,
    /// Sparsity pattern of the matrices built so far, shared by every
    /// matrix this layout builds (real or complex), so the sparse solver's
    /// ordering and pivot sequence are worked out once per circuit.
    pattern: Arc<Mutex<Option<Arc<Pattern>>>>,
}

impl Layout {
    pub fn new(c: &Circuit, pins: &[(NodeId, f64)]) -> Layout {
        let nodes = c.num_nodes() - 1;
        let mut next = nodes;
        let branch = c
            .elements
            .iter()
            .map(|e| {
                e.kind.has_branch().then(|| {
                    next += 1;
                    next - 1
                })
            })
            .collect();
        Layout {
            nodes,
            branch,
            size: next + pins.len(),
            pins: pins.to_vec(),
            pin_base: next,
            pattern: Arc::default(),
        }
    }

    #[inline]
    pub fn row(node: NodeId) -> Option<usize> {
        node.checked_sub(1)
    }

    /// Voltage of `node` in solution `x`.
    #[inline]
    pub fn voltage(x: &[f64], node: NodeId) -> f64 {
        Layout::row(node).map_or(0.0, |r| x[r])
    }

    /// Human-readable name of unknown `k`, for error messages.
    pub fn unknown_name(&self, c: &Circuit, k: usize) -> String {
        if k < self.nodes {
            return format!("v({})", c.node_names[k + 1]);
        }
        for (e, b) in c.elements.iter().zip(&self.branch) {
            if *b == Some(k) {
                return format!("i({})", e.name);
            }
        }
        "internal .ic source".to_string()
    }

    /// An all-zero matrix on this layout's pattern, using the solver the
    /// deck asks for.
    fn blank<T: Scalar>(&self, c: &Circuit) -> Matrix<T> {
        let mut m = match &*self.pattern.lock().unwrap() {
            Some(p) => Matrix::with_pattern(p.clone()),
            None => Matrix::zeros(self.size),
        };
        m.set_solver(c.options.solver);
        m
    }

    /// Give `m` its final pattern: every position any analysis of this
    /// circuit stamps is stored (zero if unused here), so the DC, transient
    /// and AC matrices and every Newton iteration share one pattern.
    fn finish<T: Scalar>(&self, c: &Circuit, mut m: Matrix<T>) -> Matrix<T> {
        for i in 0..self.nodes {
            m.add(i, i, T::ZERO);
        }
        for (idx, (e, br)) in c.elements.iter().zip(&self.branch).enumerate() {
            match e.kind {
                ElementKind::Capacitor { .. } => {
                    let (ra, rb) = (Layout::row(e.pos), Layout::row(e.neg));
                    if let (Some(i), Some(j)) = (ra, rb) {
                        m.add(i, j, T::ZERO);
                        m.add(j, i, T::ZERO);
                    }
                }
                ElementKind::Inductor { .. } => {
                    let k = br.unwrap();
                    m.add(k, k, T::ZERO);
                }
                ElementKind::Mutual { l1, l2, .. } => {
                    let (k1, k2) = (self.branch[l1].unwrap(), self.branch[l2].unwrap());
                    m.add(k1, k2, T::ZERO);
                    m.add(k2, k1, T::ZERO);
                }
                ElementKind::Switch { .. } => {
                    let (ra, rb) = (Layout::row(e.pos), Layout::row(e.neg));
                    if let (Some(i), Some(j)) = (ra, rb) {
                        m.add(i, j, T::ZERO);
                        m.add(j, i, T::ZERO);
                    }
                }
                ElementKind::Behavioral { .. } => {
                    for (r, k) in crate::devices::behavioral::pattern(c, self, idx) {
                        m.add(r, k, T::ZERO);
                    }
                }
                ElementKind::Ltra { .. } => {
                    for (r, k) in super::ltra::pattern(c, self, idx) {
                        m.add(r, k, T::ZERO);
                    }
                }
                _ => {}
            }
        }
        // Nonlinear devices stamp a full terminal-by-terminal block.
        for d in &c.devices {
            for &nt in &d.nodes {
                for &nu in &d.nodes {
                    if let (Some(r), Some(k)) = (Layout::row(nt), Layout::row(nu)) {
                        m.add(r, k, T::ZERO);
                    }
                }
            }
        }
        m.compress();
        let mut shared = self.pattern.lock().unwrap();
        if shared.as_ref().is_none_or(|p| !Arc::ptr_eq(p, m.pattern())) {
            *shared = Some(m.pattern().clone());
        }
        m
    }

    /// Build the MNA matrix. `step` is `None` for the DC operating point
    /// (capacitors open, inductors shorted).
    pub fn matrix(&self, c: &Circuit, step: Option<Step>) -> Matrix {
        let mut m = self.blank(c);
        let stamp_g = |m: &mut Matrix, a: NodeId, b: NodeId, g: f64| {
            let (ra, rb) = (Layout::row(a), Layout::row(b));
            if let Some(i) = ra {
                m.add(i, i, g);
            }
            if let Some(j) = rb {
                m.add(j, j, g);
            }
            if let (Some(i), Some(j)) = (ra, rb) {
                m.add(i, j, -g);
                m.add(j, i, -g);
            }
        };
        let stamp_branch = |m: &mut Matrix, a: NodeId, b: NodeId, k: usize| {
            if let Some(i) = Layout::row(a) {
                m.add(i, k, 1.0);
                m.add(k, i, 1.0);
            }
            if let Some(j) = Layout::row(b) {
                m.add(j, k, -1.0);
                m.add(k, j, -1.0);
            }
        };

        let stamp_vccs = |m: &mut Matrix, p: NodeId, n: NodeId, cp: NodeId, cn: NodeId, g: f64| {
            for (out, so) in [(p, g), (n, -g)] {
                for (ctl, sc) in [(cp, 1.0), (cn, -1.0)] {
                    if let (Some(r), Some(k)) = (Layout::row(out), Layout::row(ctl)) {
                        m.add(r, k, so * sc);
                    }
                }
            }
        };
        for (idx, (e, br)) in c.elements.iter().zip(&self.branch).enumerate() {
            match e.kind {
                ElementKind::Ltra { .. } => {
                    // The time-varying convolution weights of a step are
                    // added by the transient.
                    for (r, k, v) in super::ltra::fixed_entries(c, self, idx, step.is_none()) {
                        m.add(r, k, v);
                    }
                }
                ElementKind::Resistor { r } => stamp_g(&mut m, e.pos, e.neg, 1.0 / r),
                ElementKind::Vcvs { cp, cn, gain } => {
                    let k = br.unwrap();
                    stamp_branch(&mut m, e.pos, e.neg, k);
                    for (ctl, s) in [(cp, -gain), (cn, gain)] {
                        if let Some(j) = Layout::row(ctl) {
                            m.add(k, j, s);
                        }
                    }
                }
                ElementKind::Vccs { cp, cn, gm } => stamp_vccs(&mut m, e.pos, e.neg, cp, cn, gm),
                ElementKind::Cccs { ctrl, gain } => {
                    let kc = self.branch[ctrl].unwrap();
                    if let Some(i) = Layout::row(e.pos) {
                        m.add(i, kc, gain);
                    }
                    if let Some(j) = Layout::row(e.neg) {
                        m.add(j, kc, -gain);
                    }
                }
                ElementKind::Ccvs { ctrl, r } => {
                    let k = br.unwrap();
                    stamp_branch(&mut m, e.pos, e.neg, k);
                    m.add(k, self.branch[ctrl].unwrap(), -r);
                }
                ElementKind::Behavioral { voltage, .. } => {
                    if voltage {
                        stamp_branch(&mut m, e.pos, e.neg, br.unwrap());
                    }
                }
                // Switches depend on their state: stamped by Newton.
                ElementKind::Switch { .. } => {}
                ElementKind::Mutual { l1, l2, k } => {
                    if let Some(s) = step {
                        let mutual = k * (inductance(c, l1) * inductance(c, l2)).sqrt();
                        let (k1, k2) = (self.branch[l1].unwrap(), self.branch[l2].unwrap());
                        m.add(k1, k2, -s.ag[0] * mutual);
                        m.add(k2, k1, -s.ag[0] * mutual);
                    }
                }
                ElementKind::Capacitor { c: cap, .. } => {
                    if let Some(s) = step {
                        stamp_g(&mut m, e.pos, e.neg, cap_geq(cap, s));
                    }
                }
                ElementKind::Inductor { l, .. } => {
                    let k = br.unwrap();
                    stamp_branch(&mut m, e.pos, e.neg, k);
                    if let Some(s) = step {
                        m.add(k, k, -ind_req(l, s));
                    }
                }
                ElementKind::VoltageSource { .. } => {
                    stamp_branch(&mut m, e.pos, e.neg, br.unwrap())
                }
                ElementKind::CurrentSource { .. } => {}
                ElementKind::TLine {
                    cp,
                    cn,
                    partner,
                    z0,
                    ..
                } => {
                    let k = br.unwrap();
                    stamp_branch(&mut m, e.pos, e.neg, k);
                    if step.is_none() {
                        // DC: the line is a wire with a tiny series
                        // resistance, as in ngspice's `traload.c`.
                        for (ctl, s) in [(cp, -1.0), (cn, 1.0)] {
                            if let Some(j) = Layout::row(ctl) {
                                m.add(k, j, s);
                            }
                        }
                        m.add(k, self.branch[partner].unwrap(), -(1.0 - GMIN) * z0);
                    }
                }
            }
        }
        for (n, &(node, _)) in self.pins.iter().enumerate() {
            stamp_branch(&mut m, node, 0, self.pin_base + n);
        }
        self.finish(c, m)
    }

    /// Build the right-hand side at time `t`. During a transient step,
    /// `hist[idx]` is the history term ([`Step::history`]) of element `idx`:
    /// a current for a capacitor, a voltage for an inductor.
    pub fn rhs(
        &self,
        c: &Circuit,
        t: f64,
        ts: TimeScale,
        step: Option<Step>,
        hist: &[f64],
    ) -> Vec<f64> {
        let mut b = vec![0.0; self.size];
        let inject = |b: &mut [f64], a: NodeId, n: NodeId, i: f64| {
            // Current `i` enters node `a` and leaves node `n`.
            if let Some(r) = Layout::row(a) {
                b[r] += i;
            }
            if let Some(r) = Layout::row(n) {
                b[r] -= i;
            }
        };
        for (idx, (e, br)) in c.elements.iter().zip(&self.branch).enumerate() {
            match e.kind {
                ElementKind::Resistor { .. }
                | ElementKind::Vcvs { .. }
                | ElementKind::Vccs { .. }
                | ElementKind::Cccs { .. }
                | ElementKind::Ccvs { .. }
                | ElementKind::Behavioral { .. }
                | ElementKind::Switch { .. }
                | ElementKind::Mutual { .. } => {}
                ElementKind::Capacitor { .. } => {
                    // i = geq v + hist: the history part is a current
                    // source from pos to neg.
                    if step.is_some() {
                        inject(&mut b, e.neg, e.pos, hist[idx]);
                    }
                }
                ElementKind::Inductor { .. } => {
                    // v = req i + hist.
                    if step.is_some() {
                        b[br.unwrap()] = hist[idx];
                    }
                }
                ElementKind::VoltageSource { ref wave, .. } => b[br.unwrap()] = wave.eval(t, ts),
                ElementKind::CurrentSource { ref wave, .. } => {
                    inject(&mut b, e.neg, e.pos, wave.eval(t, ts))
                }
                // In a transient step the incoming (delayed) wave, or the
                // lossy line's convolution input.
                ElementKind::TLine { .. } | ElementKind::Ltra { .. } => {
                    if step.is_some() {
                        b[br.unwrap()] = hist[idx];
                    }
                }
            }
        }
        for (n, &(_, v)) in self.pins.iter().enumerate() {
            b[self.pin_base + n] = v;
        }
        b
    }
}

impl Layout {
    /// Build the complex small-signal system `Y(jw) x = b` at angular
    /// frequency `omega`, linearised around the DC operating point `op` (the
    /// full real solution vector from the `.op` solve, same layout). Every
    /// element contributes through [`stamp_ac`].
    pub fn ac_system(&self, c: &Circuit, op: &[f64], omega: f64) -> (CMatrix, Vec<Complex>) {
        self.linearised(c, op, omega, true)
    }

    /// [`Layout::ac_system`] without the BJTs' excess phase, so that it is
    /// affine in `jw`: the system of `.pz`, where ngspice leaves it out.
    pub fn ac_system_undelayed(
        &self,
        c: &Circuit,
        op: &[f64],
        omega: f64,
    ) -> (CMatrix, Vec<Complex>) {
        self.linearised(c, op, omega, false)
    }

    fn linearised(
        &self,
        c: &Circuit,
        op: &[f64],
        omega: f64,
        delays: bool,
    ) -> (CMatrix, Vec<Complex>) {
        let mut m: CMatrix = self.blank(c);
        let mut b = vec![Complex::ZERO; self.size];
        let mut st = AcStamper {
            m: &mut m,
            b: &mut b,
        };
        for (idx, br) in self.branch.iter().enumerate() {
            stamp_ac(c, self, idx, *br, op, omega, &mut st);
            crate::devices::behavioral::ac_entries(c, self, idx, op, |r, k, v| st.entry(r, k, v));
        }
        // Nonlinear devices: terminal admittances g + jwC at the operating
        // point. Entry (t, u) is the current into terminal t per volt on u.
        for ss in crate::devices::small_signal(c, op) {
            for (t, &nt) in ss.nodes.iter().enumerate() {
                for (u, &nu) in ss.nodes.iter().enumerate() {
                    let y = Complex::new(ss.g[t][u], omega * ss.c[t][u]);
                    if let (Some(r), Some(k)) = (Layout::row(nt), Layout::row(nu)) {
                        st.entry(r, k, y);
                    }
                }
            }
            if let Some(d) = ss.delayed.filter(|_| delays) {
                // gm (exp(-jw delay) - 1) on top of the gm in `ss.g`.
                let (sin, cos) = (omega * d.delay).sin_cos();
                let n = &ss.nodes;
                st.transadmittance(
                    n[d.out.0],
                    n[d.out.1],
                    n[d.ctl.0],
                    n[d.ctl.1],
                    Complex::new(d.gm * (cos - 1.0), -d.gm * sin),
                );
            }
        }
        (self.finish(c, m), b)
    }
}

/// Writes small-signal contributions into the complex MNA matrix and
/// right-hand side. Node arguments are circuit node ids (0 is ground, whose
/// row and column are dropped); branch arguments are unknown indices from
/// [`Layout::branch`].
pub struct AcStamper<'a> {
    m: &'a mut CMatrix,
    b: &'a mut [Complex],
}

impl AcStamper<'_> {
    /// Admittance `y` between nodes `a` and `b`.
    pub fn admittance(&mut self, a: NodeId, b: NodeId, y: Complex) {
        self.transadmittance(a, b, a, b, y);
    }

    /// Voltage-controlled current `y * (v(cp) - v(cn))` flowing out of node
    /// `p`, through the element, into node `n`. This is the general
    /// linearised two-port entry: a MOSFET's `gm`, a BJT's `gm` and `gpi`,
    /// and junction capacitances (`y = jwC`) are all stamped this way.
    pub fn transadmittance(&mut self, p: NodeId, n: NodeId, cp: NodeId, cn: NodeId, y: Complex) {
        for (out, so) in [(p, 1.0), (n, -1.0)] {
            for (ctl, sc) in [(cp, 1.0), (cn, -1.0)] {
                if let (Some(r), Some(k)) = (Layout::row(out), Layout::row(ctl)) {
                    self.m.add(r, k, y * (so * sc));
                }
            }
        }
    }

    /// Incidence of branch current `k` flowing from node `a` through the
    /// element to node `b` (KCL), and the matching `v(a) - v(b)` terms of the
    /// branch equation in row `k`.
    pub fn branch(&mut self, a: NodeId, b: NodeId, k: usize) {
        for (node, s) in [(a, 1.0), (b, -1.0)] {
            if let Some(r) = Layout::row(node) {
                self.m.add(r, k, Complex::from(s));
                self.m.add(k, r, Complex::from(s));
            }
        }
    }

    /// Raw matrix entry, e.g. `-jwL` on an inductor's branch row.
    pub fn entry(&mut self, row: usize, col: usize, v: Complex) {
        self.m.add(row, col, v);
    }

    /// Independent current `i` entering node `a` and leaving node `n`.
    pub fn inject(&mut self, a: NodeId, n: NodeId, i: Complex) {
        if let Some(r) = Layout::row(a) {
            self.b[r] += i;
        }
        if let Some(r) = Layout::row(n) {
            self.b[r] -= i;
        }
    }

    /// Right-hand side of branch equation `k` (a source's AC voltage).
    pub fn branch_rhs(&mut self, k: usize, v: Complex) {
        self.b[k] += v;
    }
}

/// Small-signal stamp of one element at angular frequency `omega`. `br` is
/// the element's branch-current unknown, if it has one, and `op` the DC
/// operating point. Linear elements ignore `op`; nonlinear devices evaluate
/// their small-signal parameters (conductances, transconductances and
/// capacitances) at `op` and stamp them with
/// [`AcStamper::transadmittance`].
pub fn stamp_ac(
    c: &Circuit,
    layout: &Layout,
    idx: usize,
    br: Option<usize>,
    op: &[f64],
    omega: f64,
    st: &mut AcStamper,
) {
    let e = &c.elements[idx];
    let jw = Complex::new(0.0, omega);
    match e.kind {
        ElementKind::Ltra { .. } => {
            for (r, k, (re, im)) in super::ltra::ac_entries(c, layout, idx, omega) {
                st.entry(r, k, Complex::new(re, im));
            }
        }
        ElementKind::Vcvs { cp, cn, gain } => {
            let k = br.unwrap();
            st.branch(e.pos, e.neg, k);
            for (ctl, s) in [(cp, -gain), (cn, gain)] {
                if let Some(j) = Layout::row(ctl) {
                    st.entry(k, j, Complex::from(s));
                }
            }
        }
        ElementKind::Vccs { cp, cn, gm } => {
            st.transadmittance(e.pos, e.neg, cp, cn, Complex::from(gm))
        }
        ElementKind::Cccs { ctrl, gain } => {
            let kc = layout.branch[ctrl].unwrap();
            for (node, s) in [(e.pos, gain), (e.neg, -gain)] {
                if let Some(r) = Layout::row(node) {
                    st.entry(r, kc, Complex::from(s));
                }
            }
        }
        ElementKind::Ccvs { ctrl, r } => {
            let k = br.unwrap();
            st.branch(e.pos, e.neg, k);
            st.entry(k, layout.branch[ctrl].unwrap(), Complex::from(-r));
        }
        ElementKind::Switch { .. } => {
            let g = crate::devices::switch::small_signal_conductance(c, &layout.branch, idx, op);
            st.admittance(e.pos, e.neg, Complex::from(g));
        }
        ElementKind::Behavioral { voltage, .. } => {
            // The derivatives are stamped by `behavioral::ac_entries`.
            if voltage {
                st.branch(e.pos, e.neg, br.unwrap());
            }
        }
        ElementKind::Mutual { l1, l2, k } => {
            let m = k * (inductance(c, l1) * inductance(c, l2)).sqrt();
            let (k1, k2) = (layout.branch[l1].unwrap(), layout.branch[l2].unwrap());
            st.entry(k1, k2, -(jw * m));
            st.entry(k2, k1, -(jw * m));
        }
        ElementKind::TLine {
            cp,
            cn,
            partner,
            z0,
            td,
            ..
        } => {
            // v(pos, neg) = exp(-jw td) (v(cp, cn) + z0 i(partner)).
            let k = br.unwrap();
            st.branch(e.pos, e.neg, k);
            let delay = Complex::new((omega * td).cos(), -(omega * td).sin());
            for (ctl, s) in [(cp, -1.0), (cn, 1.0)] {
                if let Some(j) = Layout::row(ctl) {
                    st.entry(k, j, delay * s);
                }
            }
            st.entry(k, layout.branch[partner].unwrap(), delay * (-z0));
        }
        ElementKind::Resistor { r } => st.admittance(e.pos, e.neg, Complex::from(1.0 / r)),
        ElementKind::Capacitor { c, .. } => st.admittance(e.pos, e.neg, jw * c),
        ElementKind::Inductor { l, .. } => {
            let k = br.expect("inductor has a branch current");
            st.branch(e.pos, e.neg, k);
            st.entry(k, k, -(jw * l));
        }
        ElementKind::VoltageSource { ac, .. } => {
            let k = br.expect("voltage source has a branch current");
            st.branch(e.pos, e.neg, k);
            if let Some(ac) = ac {
                st.branch_rhs(k, ac.value());
            }
        }
        ElementKind::CurrentSource { ac, .. } => {
            if let Some(ac) = ac {
                // Flows from `pos` through the source into `neg`.
                st.inject(e.neg, e.pos, ac.value());
            }
        }
    }
}

/// Inductance of the inductor at element index `idx`.
fn inductance(c: &Circuit, idx: usize) -> f64 {
    match c.elements[idx].kind {
        ElementKind::Inductor { l, .. } => l,
        _ => unreachable!("K couples inductors only"),
    }
}

/// Companion conductance of a capacitor.
pub fn cap_geq(c: f64, s: Step) -> f64 {
    s.ag[0] * c
}

/// Companion resistance of an inductor.
pub fn ind_req(l: f64, s: Step) -> f64 {
    s.ag[0] * l
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &[f64], b: &[f64]) {
        for (x, y) in a.iter().zip(b) {
            assert!((x - y).abs() < 1e-9 * y.abs().max(1.0), "{a:?} vs {b:?}");
        }
    }

    #[test]
    fn gear_coefficients_on_uniform_steps_are_bdf() {
        // h * ag for BDF1..BDF6 with a constant step.
        let table: [&[f64]; 6] = [
            &[1.0, -1.0],
            &[1.5, -2.0, 0.5],
            &[11.0 / 6.0, -3.0, 1.5, -1.0 / 3.0],
            &[25.0 / 12.0, -4.0, 3.0, -4.0 / 3.0, 0.25],
            &[137.0 / 60.0, -5.0, 5.0, -10.0 / 3.0, 1.25, -0.2],
            &[147.0 / 60.0, -6.0, 7.5, -20.0 / 3.0, 3.75, -1.2, 1.0 / 6.0],
        ];
        let h = 1e-9;
        for (k, want) in table.iter().enumerate() {
            let s = Step::new(Formula::Gear, k + 1, &[h; MAX_ORDER + 1], 0.5);
            let got: Vec<f64> = s.ag[..=k + 1].iter().map(|a| a * h).collect();
            close(&got, want);
        }
    }

    #[test]
    fn gear_is_exact_for_polynomials_on_variable_steps() {
        // q(t) = (t - t0)^p for p <= order: ag[0] q_n + history = q'(t_n).
        let deltas = [2e-6, 1e-6, 3e-6, 0.5e-6, 4e-6, 1.5e-6, 2.5e-6];
        let mut t = [0.0; MAX_ORDER + 1];
        for k in 1..=MAX_ORDER {
            t[k] = t[k - 1] - deltas[k - 1];
        }
        let t0 = -7e-6;
        for order in 1..=MAX_ORDER {
            let s = Step::new(Formula::Gear, order, &deltas, 0.5);
            for p in 0..=order as i32 {
                let q = |x: f64| ((x - t0) * 1e6).powi(p);
                let past: Vec<f64> = (1..=MAX_ORDER).map(|k| q(t[k])).collect();
                let got = s.ag[0] * q(t[0]) + s.history(&past, 0.0);
                let want = if p == 0 {
                    0.0
                } else {
                    p as f64 * 1e6 * ((t[0] - t0) * 1e6).powi(p - 1)
                };
                assert!(
                    (got - want).abs() < 1e-6 * want.abs().max(1e6),
                    "order {order} p {p}: {got} vs {want}"
                );
            }
        }
    }

    #[test]
    fn trapezoidal_coefficients() {
        let h = 2e-6;
        let s = Step::new(Formula::Trapezoidal, 2, &[h, 1.0], 0.5);
        close(&s.ag[..2], &[2.0 / h, 1.0]);
        // i = 2/h (q - q1) - i1
        close(&[s.history(&[3.0], 5.0)], &[-2.0 / h * 3.0 - 5.0]);
        let s = Step::new(Formula::Trapezoidal, 2, &[h, 1.0], 0.25);
        close(&s.ag[..2], &[1.0 / h / 0.75, 1.0 / 3.0]);
        let s = Step::new(Formula::Trapezoidal, 1, &[h, 1.0], 0.5);
        close(&s.ag[..2], &[1.0 / h, -1.0 / h]);
    }
}
