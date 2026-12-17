//! Small-signal noise analysis (`.noise v(out[,ref]) src DEC|OCT|LIN N
//! FSTART FSTOP [PTS_PER_SUMMARY]`), following ngspice.
//!
//! Every resistor is a thermal noise current `4kT/R`; diodes, BJTs and
//! MOSFETs add shot, channel-thermal and flicker generators evaluated at the
//! DC operating point (see [`Device::noise`](crate::devices::Device::noise)).
//! At each frequency one adjoint solve `Y(jw)^T z = e_out` gives the transfer
//! impedance from every node pair to the output, so a generator of density
//! `S` (A^2/Hz) between nodes `a` and `b` contributes `|z_a - z_b|^2 S`
//! (V^2/Hz) at the output. The output density is the sum over generators
//! (they are uncorrelated). The input-referred density divides it by the
//! squared gain from the input source to the output, where the gain is the
//! `.ac` response of the deck at the output, so the input source's `AC`
//! value matters as it does in ngspice.
//!
//! Spectra are reported as root densities (V/sqrt(Hz), or A/sqrt(Hz) at the
//! input of a current source). Totals integrate each generator's density
//! over the sweep with ngspice's piecewise power-law rule and are reported
//! as RMS values (V or A).

use super::ac::small_signal_op;
use super::mna::Layout;
use super::tf::node;
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, ElementKind, NodeId};
use crate::complex::Complex;
use crate::devices::{terminal_voltages, DeviceKind, BOLTZ};
use crate::linalg::Lu;
use std::f64::consts::PI;

/// Smallest density whose logarithm is taken, as ngspice's `N_MINLOG`.
const MIN_LOG: f64 = 1e-38;
/// Smallest squared gain, as ngspice's `N_MINGAIN`.
const MIN_GAIN: f64 = 1e-20;
/// Slope below which a log-log segment counts as flat (`N_INTFTHRESH`).
const INT_FLAT: f64 = 1e-10;

/// One noise generator's contribution at the output.
#[derive(Debug, Clone)]
pub struct Contribution {
    /// Element or device name, e.g. `r1` or `q1`.
    pub element: String,
    /// Generator: `thermal` for a resistor; `id`, `ic`, `ib`, `1overf` for
    /// devices (ngspice's names).
    pub source: String,
    /// Separator in the vector names: `_`, or `.` for the devices whose
    /// ngspice models name their vectors so (BSIM3: `onoise.m1.id`).
    pub separator: char,
    /// Output noise density at each frequency, V^2/Hz.
    pub density: Vec<f64>,
    /// Output noise integrated over the sweep, V^2.
    pub onoise_total: f64,
    /// Input-referred noise integrated over the sweep, V^2 or A^2.
    pub inoise_total: f64,
}

/// `.noise` output.
#[derive(Debug, Clone)]
pub struct NoiseResult {
    pub freq: Vec<f64>,
    /// Total output noise, V/sqrt(Hz).
    pub onoise: Vec<f64>,
    /// Total noise referred to the input source, V/sqrt(Hz) or A/sqrt(Hz).
    pub inoise: Vec<f64>,
    /// Every generator, elements in deck order then devices.
    pub contributions: Vec<Contribution>,
    /// Whether per-element columns are reported (`PTS_PER_SUMMARY` given).
    pub summary: bool,
}

impl NoiseResult {
    /// Integrated output noise over the sweep, RMS volts.
    pub fn onoise_total(&self) -> f64 {
        self.contributions
            .iter()
            .map(|c| c.onoise_total)
            .sum::<f64>()
            .sqrt()
    }

    /// Integrated input-referred noise over the sweep, RMS.
    pub fn inoise_total(&self) -> f64 {
        self.contributions
            .iter()
            .map(|c| c.inoise_total)
            .sum::<f64>()
            .sqrt()
    }

    /// Elements in first-appearance order with their generators.
    /// The separator is the element's vector-name separator.
    fn by_element(&self) -> Vec<(&str, char, Vec<&Contribution>)> {
        let mut out: Vec<(&str, char, Vec<&Contribution>)> = Vec::new();
        for c in &self.contributions {
            match out.iter_mut().find(|(e, _, _)| *e == c.element) {
                Some((_, _, v)) => v.push(c),
                None => out.push((&c.element, c.separator, vec![c])),
            }
        }
        out
    }

    /// Spectra as a table with scale `frequency`: `onoise_spectrum`,
    /// `inoise_spectrum` and, with a summary, `onoise_<elem>` and
    /// `onoise_<elem>_<source>` for every generator (all root densities).
    pub fn to_waveforms(&self) -> Waveforms {
        let mut names = vec!["onoise_spectrum".to_string(), "inoise_spectrum".to_string()];
        let mut data = vec![self.onoise.clone(), self.inoise.clone()];
        if self.summary {
            for (elem, sep, gens) in self.by_element() {
                names.push(format!("onoise{}{}", sep, elem));
                data.push(
                    (0..self.freq.len())
                        .map(|j| gens.iter().map(|g| g.density[j]).sum::<f64>().sqrt())
                        .collect(),
                );
                for g in gens {
                    names.push(format!("onoise{sep}{elem}{sep}{}", g.source));
                    data.push(g.density.iter().map(|d| d.sqrt()).collect());
                }
            }
        }
        Waveforms {
            scale: "frequency".to_string(),
            time: self.freq.clone(),
            names,
            data,
        }
    }

    /// Integrated noise as a one-row table without scale: `onoise_total`,
    /// `inoise_total` and, with a summary, `onoise_total_<elem>[_<source>]`
    /// and `inoise_total_<elem>[_<source>]` (RMS values).
    pub fn totals(&self) -> Waveforms {
        let mut names = vec!["onoise_total".to_string(), "inoise_total".to_string()];
        let mut data = vec![vec![self.onoise_total()], vec![self.inoise_total()]];
        if self.summary {
            for (dir, pick) in [
                (
                    "onoise",
                    (|c: &Contribution| c.onoise_total) as fn(&Contribution) -> f64,
                ),
                ("inoise", |c: &Contribution| c.inoise_total),
            ] {
                for (elem, sep, gens) in self.by_element() {
                    names.push(format!("{dir}_total{sep}{elem}"));
                    data.push(vec![gens.iter().map(|g| pick(g)).sum::<f64>().sqrt()]);
                    for g in gens {
                        names.push(format!("{dir}_total{sep}{elem}{sep}{}", g.source));
                        data.push(vec![pick(g).sqrt()]);
                    }
                }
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

/// A noise current generator between two circuit nodes.
struct Generator {
    element: String,
    source: String,
    a: NodeId,
    b: NodeId,
    white: f64,
    flicker: f64,
    ef: f64,
    separator: char,
}

/// Run the deck's `.noise` analysis.
pub fn noise(c: &Circuit) -> Result<NoiseResult, SimError> {
    // Sources with a DC value and a waveform use the DC value here.
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.noise.as_ref().ok_or(SimError::NoAnalysis)?;
    let (layout, op) = small_signal_op(c, ".noise")?;
    let out_pos = node(c, &spec.output)?;
    let out_neg = spec.reference.as_deref().map_or(Ok(0), |n| node(c, n))?;

    let separator = |elem: &str| {
        let dotted = c
            .devices
            .iter()
            .any(|d| d.name == elem && matches!(d.kind, DeviceKind::Bsim3(_)));
        if dotted {
            '.'
        } else {
            '_'
        }
    };
    let mut gens = Vec::new();
    for (idx, e) in c.elements.iter().enumerate() {
        if let ElementKind::Resistor { r } = e.kind {
            let kt4 = 4.0 * BOLTZ * c.element_temperature(idx);
            // A device's series resistor `dev#rs` is reported under the
            // device, as ngspice does. The resistors `u1#rlo1` of a `U` line
            // are elements of their own (as are its diodes, `u1#dlo1#rs`).
            let (element, source) = match e.name.rsplit_once('#') {
                Some((dev, src)) if !dev.starts_with('u') || dev.contains('#') => {
                    (dev.to_string(), src.to_string())
                }
                _ => (e.name.clone(), "thermal".to_string()),
            };
            // ngspice's VDMOS has no noise in RG, RB or RDS.
            if matches!(source.as_str(), "rg" | "rb" | "rds")
                && c.devices
                    .iter()
                    .any(|d| d.name == element && matches!(d.kind, DeviceKind::Vdmos(_)))
            {
                continue;
            }
            gens.push(Generator {
                separator: separator(&element),
                element,
                source,
                a: e.pos,
                b: e.neg,
                white: kt4 / r.abs(),
                flicker: 0.0,
                ef: 1.0,
            });
        }
    }
    for d in &c.devices {
        for s in d.noise(&terminal_voltages(d, &op)) {
            gens.push(Generator {
                element: d.name.clone(),
                source: s.name.to_string(),
                a: d.nodes[s.a],
                b: d.nodes[s.b],
                white: s.white,
                flicker: s.flicker,
                ef: s.ef,
                separator: separator(&d.name),
            });
        }
    }

    let freqs = spec.sweep.frequencies();
    let n = freqs.len();
    let mut contributions: Vec<Contribution> = gens
        .iter()
        .map(|g| Contribution {
            element: g.element.clone(),
            source: g.source.clone(),
            separator: g.separator,
            density: Vec::with_capacity(n),
            onoise_total: 0.0,
            inoise_total: 0.0,
        })
        .collect();
    let mut onoise = Vec::with_capacity(n);
    let mut inoise = Vec::with_capacity(n);
    let mut unit = vec![Complex::ZERO; layout.size];
    if let Some(r) = Layout::row(out_pos) {
        unit[r] += Complex::from(1.0);
    }
    if let Some(r) = Layout::row(out_neg) {
        unit[r] -= Complex::from(1.0);
    }

    for (j, &f) in freqs.iter().enumerate() {
        let (m, b) = layout.ac_system(c, &op, 2.0 * PI * f);
        let lu = Lu::factor(&m.transpose()).map_err(|e| SimError::SingularAc {
            unknown: layout.unknown_name(c, e.column),
            freq: f,
        })?;
        // Adjoint solution: z[k] is d v_out / d (rhs entry k).
        let z = lu.solve(&unit);
        let gain = z
            .iter()
            .zip(&b)
            .fold(Complex::ZERO, |acc, (&zk, &bk)| acc + zk * bk);
        let gain_sq_inv = 1.0 / (gain.re * gain.re + gain.im * gain.im).max(MIN_GAIN);
        let at = |node: NodeId| Layout::row(node).map_or(Complex::ZERO, |r| z[r]);

        let mut total = 0.0;
        for (g, contrib) in gens.iter().zip(&mut contributions) {
            let h = at(g.a) - at(g.b);
            let s = g.white
                + if g.flicker == 0.0 {
                    0.0
                } else {
                    g.flicker / f.powf(g.ef)
                };
            let dens = (h.re * h.re + h.im * h.im) * s;
            if j > 0 {
                let (f0, d0) = (freqs[j - 1], contrib.density[j - 1]);
                contrib.onoise_total += integrate(f0, f, d0, dens);
                // ngspice refers both end points with the current gain.
                contrib.inoise_total += integrate(f0, f, d0 * gain_sq_inv, dens * gain_sq_inv);
            }
            contrib.density.push(dens);
            total += dens;
        }
        onoise.push(total.sqrt());
        inoise.push((total * gain_sq_inv).sqrt());
    }

    Ok(NoiseResult {
        freq: freqs,
        onoise,
        inoise,
        contributions,
        summary: spec.points_per_summary.is_some(),
    })
}

/// Integral from `f0` to `f1` of a density that goes from `d0` to `d1`,
/// assuming a power law in between (ngspice's `Nintegrate`). Flat segments
/// use the end-point density times the width, as ngspice does.
fn integrate(f0: f64, f1: f64, d0: f64, d1: f64) -> f64 {
    let (ln_f0, ln_f1) = (f0.max(MIN_LOG).ln(), f1.max(MIN_LOG).ln());
    let (ln_d0, ln_d1) = (d0.max(MIN_LOG).ln(), d1.max(MIN_LOG).ln());
    let exponent = (ln_d1 - ln_d0) / (ln_f1 - ln_f0);
    if exponent.abs() < INT_FLAT {
        return d1 * (f1 - f0);
    }
    let limexp = |x: f64| {
        if x > 700.0 {
            700f64.exp() * (1.0 + x - 700.0)
        } else {
            x.exp()
        }
    };
    let a = limexp(ln_d1 - exponent * ln_f1);
    let e1 = exponent + 1.0;
    if e1.abs() < INT_FLAT {
        a * (ln_f1 - ln_f0)
    } else {
        a * (limexp(e1 * ln_f1) - limexp(e1 * ln_f0)) / e1
    }
}

#[cfg(test)]
mod tests {
    use super::integrate;

    #[test]
    fn power_law_integrals() {
        // Flat: width times density.
        assert!((integrate(10.0, 20.0, 3.0, 3.0) - 30.0).abs() < 1e-12);
        // 1/f: ln(f1/f0).
        let v = integrate(10.0, 1000.0, 1.0 / 10.0, 1.0 / 1000.0);
        assert!((v - 100f64.ln()).abs() < 1e-9);
        // 1/f^2 from 1 to 2: 1 - 1/2.
        let v = integrate(1.0, 2.0, 1.0, 0.25);
        assert!((v - 0.5).abs() < 1e-12);
    }
}
