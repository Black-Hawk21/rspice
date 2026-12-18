//! Transient state of lossless transmission lines (`T`): the table of
//! waves leaving each port, interpolated `TD` later at the other port.
//! Port of ngspice's `traload.c` (prediction), `tratrunc.c` (step limit)
//! and `traacct.c` (table update and breakpoints): Berkeley SPICE3 /
//! ngspice, BSD licence; Thomas L. Quarles.

use super::mna::Layout;
use crate::circuit::{Circuit, ElementKind};

/// Accepted values of the wave `v(cp, cn) + z0 i(partner)` that one port
/// of a line receives `td` later: `(time, value)`, oldest first.
#[derive(Debug, Clone)]
pub(super) struct Delay {
    idx: usize,
    td: f64,
    reltol: f64,
    abstol: f64,
    pts: Vec<(f64, f64)>,
}

/// The wave at the far end that feeds port element `idx`, from solution `x`.
fn wave(c: &Circuit, layout: &Layout, idx: usize, x: &[f64]) -> f64 {
    let ElementKind::TLine {
        cp,
        cn,
        partner,
        z0,
        ..
    } = c.elements[idx].kind
    else {
        unreachable!("not a transmission line port")
    };
    Layout::voltage(x, cp) - Layout::voltage(x, cn) + z0 * x[layout.branch[partner].unwrap()]
}

/// Tables for every line port at the start of a transient (ngspice's
/// `MODEINITTRAN`): the value at the starting point `x`, or the `IC=`
/// value with UIC, held at t = -2 TD, -TD and 0.
pub(super) fn start(c: &Circuit, layout: &Layout, x: &[f64], uic: bool) -> Vec<Delay> {
    c.elements
        .iter()
        .enumerate()
        .filter_map(|(idx, e)| match e.kind {
            ElementKind::TLine {
                td,
                uic: v0,
                reltol,
                abstol,
                ..
            } => {
                let v = if uic { v0 } else { wave(c, layout, idx, x) };
                Some(Delay {
                    idx,
                    td,
                    reltol,
                    abstol,
                    pts: vec![(-2.0 * td, v), (-td, v), (0.0, v)],
                })
            }
            _ => None,
        })
        .collect()
}

/// Set the incoming wave of every port for a step ending at `t` into the
/// element terms of the right-hand side: quadratic interpolation through
/// three table points around `t - TD` (ngspice's `MODEINITPRED`).
pub(super) fn inputs(lines: &[Delay], t: f64, terms: &mut [f64]) {
    for d in lines {
        let p = &d.pts;
        let size = p.len() - 1;
        let at = t - d.td;
        let i = p.partition_point(|q| q.0 <= at).clamp(2, size);
        let (t1, t2, t3) = (p[i - 2].0, p[i - 1].0, p[i].0);
        if t2 - t1 == 0.0 || t3 - t2 == 0.0 {
            continue;
        }
        let mut f1 = (at - t2) * (at - t3);
        let mut f2 = (at - t1) * (at - t3);
        let mut f3 = (at - t1) * (at - t2);
        f1 /= t1 - t2;
        f2 /= t2 - t1;
        f2 /= t2 - t3;
        f3 /= t2 - t3;
        if t3 - t1 == 0.0 {
            f1 = 0.0;
            f2 = 0.0;
        } else {
            f1 /= t1 - t3;
            f3 /= t1 - t3;
        }
        terms[d.idx] = f1 * p[i - 2].1 + f2 * p[i - 1].1 + f3 * p[i].1;
    }
}

/// Whether the slope of a port's wave changes between the two intervals
/// (`d1`, `d2`), by more than the line's tolerances.
fn bends(d: &Delay, d1: f64, d2: f64) -> bool {
    (d1 - d2).abs() >= d.reltol * d1.abs().max(d2.abs()) + d.abstol
}

/// Step limit from the lines for a trial step to `t` with solution `x`
/// (ngspice's `TRAtrunc`): when a wave bends, the step may not pass the
/// last table point plus TD. `deltas[1]`, `deltas[2]` are the last two
/// accepted steps (ngspice's `CKTdeltaOld[1]`, `[2]`).
pub(super) fn step_limit(
    c: &Circuit,
    layout: &Layout,
    lines: &[Delay],
    x: &[f64],
    t: f64,
    deltas: &[f64],
) -> f64 {
    let mut limit = f64::INFINITY;
    for d in lines {
        let n = d.pts.len();
        let (v2, v3) = (d.pts[n - 1].1, d.pts[n - 2].1);
        let v1 = wave(c, layout, d.idx, x);
        let d1 = (v1 - v2) / deltas[1];
        let d2 = (v2 - v3) / deltas[2];
        // Both ports of a line are tested together in ngspice; testing
        // each separately gives the same minimum.
        if bends(d, d1, d2) {
            limit = limit.min(d.pts[n - 1].0 + d.td - t);
        }
    }
    limit
}

/// Record the accepted point `t` (solution `x`; `deltas[0]`, `deltas[1]`
/// the step just taken and the one before) and return the breakpoints a
/// bending wave needs (ngspice's `TRAaccept`).
pub(super) fn accept(
    c: &Circuit,
    layout: &Layout,
    lines: &mut [Delay],
    x: &[f64],
    t: f64,
    deltas: &[f64],
    min_break: f64,
) -> Vec<f64> {
    let mut breaks = Vec::new();
    for d in lines.iter_mut() {
        // Drop points no interpolation can reach any more.
        if t - d.td > d.pts[2].0 {
            let size = d.pts.len() - 1;
            let i = d.pts.partition_point(|p| t - d.td > p.0);
            d.pts.drain(..i.clamp(2, size) - 2);
        }
        let last = d.pts[d.pts.len() - 1].0;
        if t - last > min_break {
            let v = wave(c, layout, d.idx, x);
            d.pts.push((t, v));
            let n = d.pts.len();
            let (v1, v2, v3) = (d.pts[n - 1].1, d.pts[n - 2].1, d.pts[n - 3].1);
            let d1 = (v1 - v2) / deltas[0];
            let d2 = (v2 - v3) / deltas[1];
            if bends(d, d1, d2) {
                // The bend arrives at the far end TD after the previous point.
                breaks.push(d.pts[n - 2].0 + d.td);
            }
        }
    }
    breaks
}

/// Insert breakpoint `time` into the sorted list `bps` as ngspice's
/// `CKTsetBreak` does: one within `min_break` after an existing breakpoint
/// is dropped, one within `min_break` before replaces it. `now` is the
/// present time (a breakpoint within 3 ulps of it is ignored); breakpoints at
/// or beyond `tstop` are not needed.
pub(super) fn set_break(bps: &mut Vec<f64>, time: f64, now: f64, min_break: f64, tstop: f64) {
    // `AlmostEqualUlps(time, now, 3)`, for positive times.
    let ignored = time.to_bits() <= now.to_bits() + 3;
    if time <= now || ignored || time >= tstop {
        return;
    }
    let i = bps.partition_point(|&b| b <= time);
    let Some(&next) = bps.get(i) else { return };
    if next - time <= min_break {
        if next < tstop {
            bps[i] = time;
        }
    } else if i == 0 || time - bps[i - 1] > min_break {
        bps.insert(i, time);
    }
}

/// Guards against line breakpoints that breed. A wave's slope test fires
/// wherever the slope changes sign, so on a settled line with nonlinear loads
/// it fires on Newton's round-off; every such breakpoint brings a dozen short
/// steps, which fire again a delay later. ngspice then needs millions of
/// points, or stops with "Timestep too small". Runs that ngspice finishes in
/// reasonable time have well under 100 breakpoints pending.
pub(super) struct Guard {
    /// Pending breakpoints at which the guard steps in.
    limit: usize,
    /// Distance it then keeps between a line's breakpoint and any other.
    spacing: f64,
    tripped: bool,
}

/// Pending breakpoints per line that count as breeding.
const BREEDING: usize = 1000;

impl Guard {
    /// For the given lines and `sources` breakpoints known from the start.
    pub(super) fn new(lines: &[Delay], sources: usize, tstop: f64) -> Guard {
        let td = lines.iter().map(|d| d.td).fold(f64::INFINITY, f64::min);
        Guard {
            limit: sources + BREEDING * lines.len().div_ceil(2).max(1),
            spacing: (tstop / 2e4).max(if td.is_finite() { td / 50.0 } else { 0.0 }),
            tripped: false,
        }
    }

    /// Whether a line's breakpoint at `time` may be set with `pending` ones
    /// still ahead in `bps`.
    pub(super) fn allows(&mut self, bps: &[f64], pending: usize, time: f64) -> bool {
        self.tripped |= pending > self.limit;
        if !self.tripped {
            return true;
        }
        let i = bps.partition_point(|&b| b <= time);
        let near = |b: Option<&f64>| b.is_some_and(|b| (b - time).abs() < self.spacing);
        !near(bps.get(i)) && !near(i.checked_sub(1).and_then(|i| bps.get(i)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guard_spaces_breakpoints_once_they_breed() {
        let mut g = Guard::new(&[], 0, 1.0);
        let mut bps = vec![0.5, 1.0];
        // Below the limit every breakpoint goes through, however close.
        assert!(g.allows(&bps, 2, 0.5 + 1e-9));
        assert!(!g.allows(&bps, BREEDING + 1, 0.5 + 1e-9));
        // Tripped for good, also after the backlog is gone.
        assert!(!g.allows(&bps, 2, 0.5 - 1e-9));
        assert!(g.allows(&bps, 2, 0.6));
        set_break(&mut bps, 0.6, 0.1, 1e-12, 1.0);
        assert_eq!(bps, [0.5, 0.6, 1.0]);
    }

    #[test]
    fn breakpoints_are_merged_like_ngspice() {
        let mut bps = vec![1.0, 2.0];
        let mut set = |t: f64| {
            set_break(&mut bps, t, 0.5, 0.01, 2.0);
            bps.clone()
        };
        assert_eq!(set(1.005), [1.0, 2.0]); // just after one: dropped
        assert_eq!(set(0.995), [0.995, 2.0]); // just before: replaces it
        assert_eq!(set(1.5), [0.995, 1.5, 2.0]);
        assert_eq!(set(0.4), [0.995, 1.5, 2.0]); // in the past
        assert_eq!(set(2.5), [0.995, 1.5, 2.0]); // after TSTOP
        assert_eq!(set(1.995), [0.995, 1.5, 2.0]); // TSTOP stays
    }
}
