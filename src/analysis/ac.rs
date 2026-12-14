//! AC small-signal analysis (`.ac`).
//!
//! The circuit is first solved for its DC operating point, as in `.op`. At
//! each frequency every element is then replaced by its small-signal model
//! around that point (see [`stamp_ac`](super::mna::stamp_ac)) and the complex
//! MNA system `Y(jw) x = b` is solved, where `b` holds the `AC` phasors of the
//! independent sources. Sources without an `AC` spec are zero in this
//! analysis: a voltage source becomes a short, a current source an open.

use super::dc::time_scale;
use super::mna::Layout;
use super::tran::operating_point;
use super::{AcResult, SimError};
use crate::circuit::Circuit;
use crate::linalg::Lu;
use std::f64::consts::PI;

/// Run the deck's `.ac` sweep.
pub fn ac(c: &Circuit) -> Result<AcResult, SimError> {
    // Sources with a DC value and a waveform use the DC value here.
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.ac.as_ref().ok_or(SimError::NoAnalysis)?;
    let (layout, op) = small_signal_op(c, ".ac")?;

    let (names, cols) = signals(c, &layout);
    let freqs = spec.frequencies();
    let mut data = vec![Vec::with_capacity(freqs.len()); names.len()];
    for &f in &freqs {
        let (m, b) = layout.ac_system(c, &op, 2.0 * PI * f);
        let lu = Lu::factor(&m).map_err(|e| SimError::SingularAc {
            unknown: layout.unknown_name(c, e.column),
            freq: f,
        })?;
        let x = lu.solve(&b);
        for (col, &k) in data.iter_mut().zip(&cols) {
            col.push(x[k]);
        }
    }
    Ok(AcResult {
        freq: freqs,
        names,
        data,
    })
}

/// DC operating point for a small-signal analysis (`what` names it in
/// error messages, e.g. `.ac`).
pub(super) fn small_signal_op(c: &Circuit, what: &str) -> Result<(Layout, Vec<f64>), SimError> {
    operating_point(c, 0.0, time_scale(c), &[]).map_err(|e| match e {
        SimError::Singular { unknown, .. } => SimError::SingularDc {
            unknown,
            at: format!("the operating point of the {} analysis", what),
        },
        e => e,
    })
}

/// Output signals, `v(node)` for every node then `i(name)` for every
/// branch current, with their unknown indices.
pub(super) fn signals(c: &Circuit, layout: &Layout) -> (Vec<String>, Vec<usize>) {
    let mut names = Vec::new();
    let mut cols = Vec::new();
    for n in (1..c.num_nodes()).filter(|&n| !c.is_internal(n)) {
        names.push(format!("v({})", c.node_names[n]));
        cols.push(n - 1);
    }
    for (e, br) in c.elements.iter().zip(&layout.branch) {
        // Internal branches (named with '#', like a line's ports) are not
        // printed, as in ngspice.
        if let (Some(k), false) = (br, e.name.contains('#')) {
            names.push(format!("i({})", e.name));
            cols.push(*k);
        }
    }
    (names, cols)
}
