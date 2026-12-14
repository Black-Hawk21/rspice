//! DC small-signal transfer function (`.tf OUTVAR INSRC`).
//!
//! The circuit is linearised at its DC operating point, as for `.ac` at
//! zero frequency (capacitors open, inductors shorted), and three numbers are
//! reported as ngspice does:
//! - `transfer_function`: the output (`v(out[,ref])` or `i(vsrc)`) per unit
//!   of the input source;
//! - `<insrc>#input_impedance`: the small-signal resistance the input source
//!   sees;
//! - `output_impedance_at_v(...)` or `<vsrc>#output_impedance`: the
//!   resistance seen at the output with the input source zeroed.
//!
//! One deliberate difference: for a current output `i(vsrc)` ngspice divides
//! by the branch current with the wrong sign and always reports 1e20; here
//! the result is the resistance seen in series with `vsrc`.

use super::ac::small_signal_op;
use super::mna::Layout;
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, ElementKind, NodeId, OutputVar};
use crate::complex::Complex;
use crate::linalg::Lu;

/// Value reported for an infinite resistance, as ngspice.
const INFINITE: f64 = 1e20;

/// Run the deck's `.tf` analysis. The result has one row and no scale
/// column.
pub fn tf(c: &Circuit) -> Result<Waveforms, SimError> {
    // Sources with a DC value and a waveform use the DC value here.
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.tf.as_ref().ok_or(SimError::NoAnalysis)?;
    let (layout, op) = small_signal_op(c, ".tf")?;
    let (m, _) = layout.ac_system(c, &op, 0.0);
    let lu = Lu::factor(&m).map_err(|e| SimError::SingularDc {
        unknown: layout.unknown_name(c, e.column),
        at: "the .tf small-signal solve".to_string(),
    })?;
    let solve = |b: &[Complex]| -> Vec<f64> { lu.solve(b).into_iter().map(|z| z.re).collect() };

    let input = Port::input(c, &layout, &spec.input)?;
    let output = Port::output(c, &layout, &spec.output)?;

    // Unit excitation of the input source.
    let mut b = vec![Complex::ZERO; layout.size];
    input.excite(&mut b);
    let x = solve(&b);
    let gain = output.read(&x);
    let zin = input.impedance(&x);

    let zout = match (&output, &input) {
        (Port::Branch { k: ko, .. }, Port::Branch { k: ki, .. }) if ko == ki => zin,
        _ => {
            let mut b = vec![Complex::ZERO; layout.size];
            output.excite(&mut b);
            output.impedance(&solve(&b))
        }
    };

    let out_name = match &spec.output {
        OutputVar::Voltage { .. } => format!("output_impedance_at_{}", spec.output.name()),
        OutputVar::Current { source } => format!("{}#output_impedance", source),
    };
    Ok(Waveforms {
        scale: String::new(),
        time: vec![0.0],
        names: vec![
            "transfer_function".to_string(),
            format!("{}#input_impedance", spec.input),
            out_name,
        ],
        data: vec![vec![gain], vec![zin], vec![zout]],
    })
}

/// A place where a unit stimulus is applied and a response read: a node
/// pair or a voltage-source branch.
enum Port {
    /// Node pair: stimulus is a unit current into `pos`, out of `neg`.
    Nodes { pos: NodeId, neg: NodeId },
    /// Voltage-source branch `k`: stimulus is a unit source voltage.
    Branch { k: usize },
}

impl Port {
    fn input(c: &Circuit, layout: &Layout, name: &str) -> Result<Port, SimError> {
        let idx = c.element_index(name).ok_or_else(|| {
            SimError::BadAnalysis(format!(".tf input source '{}' not found", name))
        })?;
        let e = &c.elements[idx];
        match e.kind {
            ElementKind::VoltageSource { .. } => Ok(Port::Branch {
                k: layout.branch[idx].expect("voltage source has a branch"),
            }),
            // A SPICE current source drives current from `pos` through
            // itself into `neg`.
            ElementKind::CurrentSource { .. } => Ok(Port::Nodes {
                pos: e.neg,
                neg: e.pos,
            }),
            _ => Err(SimError::BadAnalysis(format!(
                ".tf input '{}' must be a V or I source",
                name
            ))),
        }
    }

    fn output(c: &Circuit, layout: &Layout, out: &OutputVar) -> Result<Port, SimError> {
        match out {
            OutputVar::Voltage { pos, neg } => Ok(Port::Nodes {
                pos: node(c, pos)?,
                neg: neg.as_deref().map_or(Ok(0), |n| node(c, n))?,
            }),
            OutputVar::Current { source } => {
                let idx = c
                    .element_index(source)
                    .filter(|&i| matches!(c.elements[i].kind, ElementKind::VoltageSource { .. }))
                    .ok_or_else(|| {
                        SimError::BadAnalysis(format!(
                            "i({}) is not a voltage source current",
                            source
                        ))
                    })?;
                Ok(Port::Branch {
                    k: layout.branch[idx].unwrap(),
                })
            }
        }
    }

    fn excite(&self, b: &mut [Complex]) {
        match *self {
            Port::Nodes { pos, neg } => {
                if let Some(r) = Layout::row(pos) {
                    b[r] += Complex::from(1.0);
                }
                if let Some(r) = Layout::row(neg) {
                    b[r] -= Complex::from(1.0);
                }
            }
            Port::Branch { k } => b[k] += Complex::from(1.0),
        }
    }

    /// The port's voltage (node pair) or current (branch) in solution `x`.
    fn read(&self, x: &[f64]) -> f64 {
        match *self {
            Port::Nodes { pos, neg } => Layout::voltage(x, pos) - Layout::voltage(x, neg),
            Port::Branch { k } => x[k],
        }
    }

    /// Resistance at the port after [`Port::excite`]: volts per unit
    /// current, or unit volts per ampere drawn from the source.
    fn impedance(&self, x: &[f64]) -> f64 {
        match self {
            Port::Nodes { .. } => self.read(x),
            Port::Branch { k } => {
                // The branch current flows into the source's + terminal, so
                // a source delivering current reports a negative one.
                if x[*k].abs() < 1e-20 {
                    INFINITE
                } else {
                    -1.0 / x[*k]
                }
            }
        }
    }
}

pub(super) fn node(c: &Circuit, name: &str) -> Result<NodeId, SimError> {
    c.node_index
        .get(name)
        .copied()
        .ok_or_else(|| SimError::BadAnalysis(format!("node '{}' not found", name)))
}
