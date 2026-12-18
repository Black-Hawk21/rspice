//! DC analyses: the operating point (`.op`) and DC transfer curves (`.dc`).
//!
//! Both solve the circuit with capacitors open and inductors shorted, the
//! same way the transient analysis finds its initial operating point. A
//! `.dc` sweep sets the swept source (or resistor) to each value in turn and
//! solves again. Sweeping a source only changes the right-hand side, so the
//! matrix is factored once for the whole sweep; sweeping a resistor
//! refactors at every point.

use super::mna::Layout;
use super::newton;
use super::tran::{operating_point, Output};
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, DcSweep, ElementKind, TimeScale, Waveform};
use crate::linalg::Lu;

/// Sources are evaluated at t = 0 for DC; only their waveform defaults
/// depend on the time scale, so use the `.tran` one when there is one.
pub(super) fn time_scale(c: &Circuit) -> TimeScale {
    c.tran.as_ref().map_or(
        TimeScale {
            tstep: 1.0,
            tstop: 1.0,
        },
        |t| TimeScale {
            tstep: t.tstep,
            tstop: t.tstop,
        },
    )
}

/// `.op`: node voltages and branch currents at the DC operating point, as a
/// single row with an empty scale.
pub fn op(c: &Circuit) -> Result<Waveforms, SimError> {
    // Sources with a DC value and a waveform use the DC value here.
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let (layout, x) = operating_point(c, 0.0, time_scale(c), &[]).map_err(|e| match e {
        SimError::Singular { unknown, .. } => SimError::SingularDc {
            unknown,
            at: "the operating point".to_string(),
        },
        e => e,
    })?;
    let mut out = Output::new(c, &layout);
    out.record(0.0, &x);
    let mut w = out.finish();
    w.scale = String::new();
    Ok(w)
}

/// `.dc`: the operating point at every value of the swept source. The scale
/// is the inner source's name and holds its values; for a nested sweep the
/// outer source's value is an extra first signal column named after it.
pub fn dc_sweep(c: &Circuit) -> Result<Waveforms, SimError> {
    // Sources with a DC value and a waveform use the DC value here.
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.dc.as_ref().ok_or(SimError::NoAnalysis)?;
    let inner = swept_element(c, &spec.inner)?;
    let outer = match &spec.outer {
        Some(s) => Some((swept_element(c, s)?, s)),
        None => None,
    };
    let refactor = [Some(inner), outer.map(|o| o.0)]
        .into_iter()
        .flatten()
        .any(|i| i == TEMP || matches!(c.elements[i].kind, ElementKind::Resistor { .. }));

    let ts = time_scale(c);
    let mut sub = c.clone();
    let layout = Layout::new(&sub, &[]);
    let mut out = Output::new(c, &layout);
    let mut outer_col = Vec::new();
    let mut lu: Option<Lu> = None;
    // Previous sweep point: the starting guess for the next (nonlinear only).
    let mut prev: Option<Vec<f64>> = None;
    let mut sw = crate::devices::switch::SwitchStates::new(c);

    let outer_values: Vec<Option<f64>> = match outer {
        Some((_, s)) => s.values().into_iter().map(Some).collect(),
        None => vec![None],
    };
    let inner_values = spec.inner.values();
    let mut loads = newton::Loads::default();
    for ov in outer_values {
        if let (Some(v), Some((idx, _))) = (ov, outer) {
            set_value(&mut sub, idx, v)?;
        }
        for &iv in &inner_values {
            set_value(&mut sub, inner, iv)?;
            if sub.is_nonlinear() {
                let m = layout.matrix(&sub, None);
                let b = layout.rhs(&sub, 0.0, ts, None, &[]);
                let first_point = prev.is_none();
                let start = prev.take().unwrap_or_else(|| vec![0.0; layout.size]);
                // The first point starts the switches from their ON/OFF
                // flags, later ones from the previous point.
                sw.first = if !first_point {
                    crate::devices::switch::FirstMode::Pred
                } else {
                    crate::devices::switch::FirstMode::Init
                };
                let x = match newton::solve_dc_last(&sub, &m, &b, start, &mut sw, &mut loads) {
                    Ok(x) => Ok(x),
                    // ngspice's last resort, as for an operating point.
                    Err((e, last)) => {
                        sw.commit();
                        match super::tran::transient_op(&sub, &layout, 0.0, last, sw.clone()) {
                            Ok((x, s, _)) => {
                                sw = s;
                                Ok(x)
                            }
                            Err(_) => Err(e),
                        }
                    }
                }
                .map_err(|e| {
                    let at = point_name(spec.inner.source.as_str(), iv, outer.zip(ov));
                    match e {
                        newton::NrFailure::Singular(col) => SimError::SingularDc {
                            unknown: layout.unknown_name(c, col),
                            at,
                        },
                        newton::NrFailure::NoConvergence => SimError::NoConvergence { at },
                    }
                })?;
                out.record(iv, &x);
                sw.commit();
                prev = Some(x);
                if let Some(v) = ov {
                    outer_col.push(v);
                }
                continue;
            }
            if refactor || lu.is_none() {
                let m = layout.matrix(&sub, None);
                let f = Lu::factor(&m).map_err(|e| SimError::SingularDc {
                    unknown: layout.unknown_name(c, e.column),
                    at: point_name(spec.inner.source.as_str(), iv, outer.zip(ov)),
                })?;
                lu = Some(f);
            }
            let b = layout.rhs(&sub, 0.0, ts, None, &[]);
            let x = lu.as_ref().unwrap().solve(&b);
            out.record(iv, &x);
            if let Some(v) = ov {
                outer_col.push(v);
            }
        }
    }

    let mut w = out.finish();
    w.scale = spec.inner.source.to_ascii_lowercase();
    if let Some((_, s)) = outer {
        w.names.insert(0, s.source.to_ascii_lowercase());
        w.data.insert(0, outer_col);
    }
    Ok(w)
}

fn point_name(inner: &str, iv: f64, outer: Option<((usize, &DcSweep), f64)>) -> String {
    match outer {
        Some(((_, s), ov)) => format!("{} = {:e}, {} = {:e}", inner, iv, s.source, ov),
        None => format!("{} = {:e}", inner, iv),
    }
}

/// Stands for the circuit temperature (`.dc TEMP ...`, Celsius) where a
/// swept element index is expected.
const TEMP: usize = usize::MAX;

/// Index of the element a sweep acts on (a source or resistor), or
/// [`TEMP`].
fn swept_element(c: &Circuit, s: &DcSweep) -> Result<usize, SimError> {
    if s.source == "temp" {
        return Ok(TEMP);
    }
    let idx = c
        .element_index(&s.source)
        .ok_or_else(|| SimError::BadSweep(format!(".dc source '{}' not found", s.source)))?;
    match c.elements[idx].kind {
        ElementKind::VoltageSource { .. } | ElementKind::CurrentSource { .. } => Ok(idx),
        ElementKind::Resistor { .. } if s.values().iter().all(|&r| r != 0.0) => Ok(idx),
        _ => Err(SimError::BadSweep(format!(
            ".dc cannot sweep '{}' over these values",
            s.source
        ))),
    }
}

fn set_value(c: &mut Circuit, idx: usize, v: f64) -> Result<(), SimError> {
    if idx == TEMP {
        return c
            .set_temperature(v + crate::devices::temp::CELSIUS0)
            .map_err(SimError::BadSweep);
    }
    match &mut c.elements[idx].kind {
        ElementKind::VoltageSource { wave, .. } | ElementKind::CurrentSource { wave, .. } => {
            *wave = Waveform::Dc(v)
        }
        ElementKind::Resistor { r } => *r = v,
        _ => unreachable!("checked by swept_element"),
    }
    Ok(())
}
