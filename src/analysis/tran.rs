//! Transient analysis with fixed-step trapezoidal / backward-Euler
//! integration.
//!
//! Each capacitor and inductor is replaced by its companion model for the
//! step, which turns the circuit into a linear resistive network that is
//! solved with MNA. Because every element is linear, the MNA matrix only
//! depends on the step size and method, so its LU factors are cached and each
//! step costs one forward/back substitution.
//!
//! Time points land exactly on source breakpoints (pulse corners, PWL points),
//! and the step right after a breakpoint uses backward Euler, as ngspice does,
//! to damp the trapezoidal rule's ringing at discontinuities.

use super::mna::{History, Layout, Step};
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, ElementKind, Method, TimeScale, Waveform};
use crate::linalg::{Lu, Matrix};
use std::collections::HashMap;

/// DC operating point at time `t` (sources evaluated at `t`), with optional
/// node voltages pinned as for `.ic`. Returns the full MNA solution vector.
pub fn operating_point(
    c: &Circuit,
    t: f64,
    ts: TimeScale,
    pins: &[(usize, f64)],
) -> Result<(Layout, Vec<f64>), SimError> {
    let layout = Layout::new(c, pins);
    let m = layout.matrix(c, None);
    let lu = factor(&layout, c, &m, t)?;
    let b = layout.rhs(c, t, ts, None, &[]);
    Ok((layout, lu.solve(&b)))
}

fn factor(layout: &Layout, c: &Circuit, m: &Matrix, t: f64) -> Result<Lu, SimError> {
    Lu::factor(m).map_err(|e| SimError::Singular {
        unknown: layout.unknown_name(c, e.column),
        time: t,
    })
}

pub fn transient(c: &Circuit) -> Result<Waveforms, SimError> {
    let spec = c.tran.as_ref().ok_or(SimError::NoAnalysis)?;
    let ts = TimeScale {
        tstep: spec.tstep,
        tstop: spec.tstop,
    };

    // Step size: as ngspice's default TMAX, never coarser than 1/50 of the
    // simulated interval.
    let mut h_nom = spec.tstep.min((spec.tstop - spec.tstart) / 50.0);
    if let Some(tmax) = spec.tmax {
        if tmax > 0.0 {
            h_nom = h_nom.min(tmax);
        }
    }
    let eps = 1e-9 * h_nom;

    // Breakpoints from all sources, plus TSTOP.
    let mut bps: Vec<f64> = c
        .elements
        .iter()
        .flat_map(|e| match &e.kind {
            ElementKind::VoltageSource { wave } | ElementKind::CurrentSource { wave } => {
                wave.breakpoints(ts)
            }
            _ => Vec::new(),
        })
        .collect();
    bps.push(spec.tstop);
    bps.sort_by(f64::total_cmp);
    bps.dedup_by(|a, b| (*a - *b).abs() <= eps);

    // Initial state.
    let layout = Layout::new(c, &[]);
    let mut hist = vec![History::default(); c.elements.len()];
    let mut x = if spec.uic {
        let mut x = vec![0.0; layout.size];
        for &(node, v) in &c.initial_conditions {
            if let Some(r) = Layout::row(node) {
                x[r] = v;
            }
        }
        for (idx, e) in c.elements.iter().enumerate() {
            match e.kind {
                ElementKind::Capacitor { ic, .. } => {
                    hist[idx].v = ic
                        .unwrap_or_else(|| Layout::voltage(&x, e.pos) - Layout::voltage(&x, e.neg));
                }
                ElementKind::Inductor { ic, .. } => {
                    let i = ic.unwrap_or(0.0);
                    hist[idx].i = i;
                    x[layout.branch[idx].unwrap()] = i;
                }
                _ => {}
            }
        }
        // Report node voltages consistent with the initial capacitor
        // voltages and inductor currents when that is solvable.
        consistent_uic_point(c, &layout, &hist, ts).unwrap_or(x)
    } else {
        let (op_layout, xop) = operating_point(c, 0.0, ts, &c.initial_conditions)?;
        // Drop the extra .ic pin unknowns; the rest share the same layout.
        let x: Vec<f64> = xop[..layout.size].to_vec();
        debug_assert_eq!(op_layout.size, layout.size + c.initial_conditions.len());
        for (idx, e) in c.elements.iter().enumerate() {
            let v = Layout::voltage(&x, e.pos) - Layout::voltage(&x, e.neg);
            match e.kind {
                ElementKind::Capacitor { .. } => hist[idx] = History { v, i: 0.0 },
                ElementKind::Inductor { .. } => {
                    hist[idx] = History {
                        v,
                        i: x[layout.branch[idx].unwrap()],
                    }
                }
                _ => {}
            }
        }
        x
    };

    let mut out = Output::new(c, &layout);
    if spec.tstart <= 0.0 {
        out.record(0.0, &x);
    }

    let mut cache: HashMap<(u64, bool), Lu> = HashMap::new();
    let mut t = 0.0;
    let mut bp = 0;
    let mut after_breakpoint = true; // first step uses backward Euler
                                     // Step size limit that restarts small after every breakpoint and doubles
                                     // each step up to `h_nom` (ngspice restarts at a tenth of the step or of
                                     // the gap to the next breakpoint, whichever is smaller).
    let mut h_limit = 0.1 * h_nom.min(bps[0]);
    while t < spec.tstop - eps {
        while bps[bp] <= t + eps {
            bp += 1;
        }
        let next_bp = bps[bp];
        let mut h = h_nom.min(h_limit);
        let hits = t + h >= next_bp - eps;
        if hits {
            h = next_bp - t;
        } else if next_bp - (t + h) < 0.5 * h {
            // Avoid a sliver step right before the breakpoint.
            h = 0.5 * (next_bp - t);
        }
        let t_new = if hits { next_bp } else { t + h };

        let method = if after_breakpoint {
            Method::BackwardEuler
        } else {
            c.method
        };
        let step = Step { h, method };

        let key = (h.to_bits(), method == Method::Trapezoidal);
        if !cache.contains_key(&key) {
            if cache.len() > 32 {
                cache.clear();
            }
            let m = layout.matrix(c, Some(step));
            cache.insert(key, factor(&layout, c, &m, t_new)?);
        }
        let b = layout.rhs(c, t_new, ts, Some(step), &hist);
        x = cache[&key].solve(&b);

        // Advance companion-model history.
        for (idx, e) in c.elements.iter().enumerate() {
            let v = Layout::voltage(&x, e.pos) - Layout::voltage(&x, e.neg);
            match e.kind {
                ElementKind::Capacitor { c: cap, .. } => {
                    let g = super::mna::cap_geq(cap, step);
                    let old = hist[idx];
                    let i = match method {
                        Method::BackwardEuler => g * (v - old.v),
                        Method::Trapezoidal => g * (v - old.v) - old.i,
                    };
                    hist[idx] = History { v, i };
                }
                ElementKind::Inductor { .. } => {
                    hist[idx] = History {
                        v,
                        i: x[layout.branch[idx].unwrap()],
                    }
                }
                _ => {}
            }
        }

        t = t_new;
        after_breakpoint = hits;
        h_limit = if hits {
            let gap = bps.get(bp + 1).map_or(h_nom, |&b| b - t);
            0.1 * h_nom.min(gap)
        } else {
            2.0 * h
        };
        if t >= spec.tstart - eps {
            out.record(t, &x);
        }
    }
    Ok(out.finish())
}

/// With UIC there is no operating point, so the t = 0 node voltages are found
/// by solving the circuit with every capacitor replaced by a voltage source
/// at its initial voltage and every inductor by a current source at its
/// initial current. Returns `None` if that circuit is singular (for example a
/// loop of capacitors), in which case the caller falls back to the raw
/// initial guesses. Only affects the reported t = 0 point: the integration
/// itself starts from `hist`.
fn consistent_uic_point(
    c: &Circuit,
    layout: &Layout,
    hist: &[History],
    ts: TimeScale,
) -> Option<Vec<f64>> {
    let mut sub = c.clone();
    sub.initial_conditions.clear();
    for (e, h) in sub.elements.iter_mut().zip(hist) {
        e.kind = match e.kind {
            ElementKind::Capacitor { .. } => ElementKind::VoltageSource {
                wave: Waveform::Dc(h.v),
            },
            ElementKind::Inductor { .. } => ElementKind::CurrentSource {
                wave: Waveform::Dc(h.i),
            },
            ref k => k.clone(),
        };
    }
    let (sub_layout, xs) = operating_point(&sub, 0.0, ts, &[]).ok()?;
    let mut x = vec![0.0; layout.size];
    x[..layout.nodes].copy_from_slice(&xs[..layout.nodes]);
    for (idx, e) in c.elements.iter().enumerate() {
        if let Some(k) = layout.branch[idx] {
            x[k] = match e.kind {
                ElementKind::Inductor { .. } => hist[idx].i,
                _ => xs[sub_layout.branch[idx].unwrap()],
            };
        }
    }
    Some(x)
}

/// Collects node voltages and branch currents at each time (or sweep) point.
pub(super) struct Output {
    cols: Vec<usize>,
    w: Waveforms,
}

impl Output {
    pub(super) fn new(c: &Circuit, layout: &Layout) -> Output {
        let mut names = Vec::new();
        let mut cols = Vec::new();
        for n in 1..c.num_nodes() {
            names.push(format!("v({})", c.node_names[n]));
            cols.push(n - 1);
        }
        for (e, br) in c.elements.iter().zip(&layout.branch) {
            if let Some(k) = br {
                names.push(format!("i({})", e.name));
                cols.push(*k);
            }
        }
        let data = vec![Vec::new(); names.len()];
        Output {
            cols,
            w: Waveforms {
                scale: "time".to_string(),
                time: Vec::new(),
                names,
                data,
            },
        }
    }

    pub(super) fn record(&mut self, t: f64, x: &[f64]) {
        self.w.time.push(t);
        for (col, &k) in self.w.data.iter_mut().zip(&self.cols) {
            col.push(x[k]);
        }
    }

    pub(super) fn finish(self) -> Waveforms {
        self.w
    }
}
