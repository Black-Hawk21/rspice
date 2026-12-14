//! Modified nodal analysis: unknown layout and element stamps.
//!
//! Unknowns are the voltages of every non-ground node, followed by one branch
//! current for each voltage source and each inductor. A branch current is
//! positive when it flows into the element's positive terminal, through the
//! element, and out of the negative terminal (the SPICE convention, so a
//! battery delivering power reports a negative current).

use crate::circuit::{Circuit, ElementKind, Method, NodeId, TimeScale};
use crate::linalg::Matrix;

/// Conductance from every node to ground in the DC operating point, so nodes
/// that only touch capacitors still have a defined voltage.
pub const GMIN: f64 = 1e-12;

/// Integration settings for one transient step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Step {
    pub h: f64,
    pub method: Method,
}

/// Dynamic-element history needed by the companion models.
#[derive(Debug, Clone, Copy, Default)]
pub struct History {
    /// Voltage across the element (pos minus neg) at the previous time point.
    pub v: f64,
    /// Current through the element at the previous time point.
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
}

impl Layout {
    pub fn new(c: &Circuit, pins: &[(NodeId, f64)]) -> Layout {
        let nodes = c.num_nodes() - 1;
        let mut next = nodes;
        let branch = c
            .elements
            .iter()
            .map(|e| match e.kind {
                ElementKind::VoltageSource { .. } | ElementKind::Inductor { .. } => {
                    next += 1;
                    Some(next - 1)
                }
                _ => None,
            })
            .collect();
        Layout {
            nodes,
            branch,
            size: next + pins.len(),
            pins: pins.to_vec(),
            pin_base: next,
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

    /// Build the MNA matrix. `step` is `None` for the DC operating point
    /// (capacitors open, inductors shorted, GMIN to ground on every node).
    pub fn matrix(&self, c: &Circuit, step: Option<Step>) -> Matrix {
        let mut m = Matrix::zeros(self.size);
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

        for (e, br) in c.elements.iter().zip(&self.branch) {
            match e.kind {
                ElementKind::Resistor { r } => stamp_g(&mut m, e.pos, e.neg, 1.0 / r),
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
            }
        }
        for (n, &(node, _)) in self.pins.iter().enumerate() {
            stamp_branch(&mut m, node, 0, self.pin_base + n);
        }
        if step.is_none() {
            for i in 0..self.nodes {
                m.add(i, i, GMIN);
            }
        }
        m
    }

    /// Build the right-hand side at time `t`. `hist` holds the previous state
    /// of capacitors and inductors (indexed like `c.elements`).
    pub fn rhs(
        &self,
        c: &Circuit,
        t: f64,
        ts: TimeScale,
        step: Option<Step>,
        hist: &[History],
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
                ElementKind::Resistor { .. } => {}
                ElementKind::Capacitor { c: cap, .. } => {
                    if let Some(s) = step {
                        let g = cap_geq(cap, s);
                        let h = hist[idx];
                        let j = match s.method {
                            Method::BackwardEuler => g * h.v,
                            Method::Trapezoidal => g * h.v + h.i,
                        };
                        inject(&mut b, e.pos, e.neg, j);
                    }
                }
                ElementKind::Inductor { l, .. } => {
                    if let Some(s) = step {
                        let req = ind_req(l, s);
                        let h = hist[idx];
                        b[br.unwrap()] = match s.method {
                            Method::BackwardEuler => -req * h.i,
                            Method::Trapezoidal => -req * h.i - h.v,
                        };
                    }
                }
                ElementKind::VoltageSource { ref wave } => b[br.unwrap()] = wave.eval(t, ts),
                ElementKind::CurrentSource { ref wave } => {
                    inject(&mut b, e.neg, e.pos, wave.eval(t, ts))
                }
            }
        }
        for (n, &(_, v)) in self.pins.iter().enumerate() {
            b[self.pin_base + n] = v;
        }
        b
    }
}

/// Companion conductance of a capacitor.
pub fn cap_geq(c: f64, s: Step) -> f64 {
    match s.method {
        Method::BackwardEuler => c / s.h,
        Method::Trapezoidal => 2.0 * c / s.h,
    }
}

/// Companion resistance of an inductor.
pub fn ind_req(l: f64, s: Step) -> f64 {
    match s.method {
        Method::BackwardEuler => l / s.h,
        Method::Trapezoidal => 2.0 * l / s.h,
    }
}
