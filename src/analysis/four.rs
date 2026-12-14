//! Fourier analysis of transient results (`.four FREQ OV1 [OV2 ...]`),
//! following ngspice's `fourier` command with its defaults: the last period
//! of the fundamental is resampled on a uniform grid of 200 points by linear
//! interpolation, and the DC term plus harmonics 1 to 9 are computed by a
//! direct discrete Fourier transform. Phases are in degrees relative to a
//! sine (a pure `SIN` source has phase 0), and the total harmonic distortion
//! is `100 * sqrt(sum(|H_k|^2, k = 2..9)) / |H_1|` percent.

use super::{SimError, Waveforms};
use crate::circuit::{FourSpec, OutputVar};
use std::f64::consts::PI;

/// Harmonics reported, counting DC (ngspice's `nfreqs`).
pub const HARMONICS: usize = 10;
/// Resampling points per period (ngspice's `fourgridsize`).
pub const GRID: usize = 200;

/// Fourier decomposition of one signal.
#[derive(Debug, Clone, PartialEq)]
pub struct FourierResult {
    /// Signal name, e.g. `v(out)`.
    pub signal: String,
    pub fundamental: f64,
    /// `freq[k] = k * fundamental`, with `freq[0] = 0` for the DC term.
    pub freq: Vec<f64>,
    /// Amplitude of each harmonic; `mag[0]` is the DC value.
    pub mag: Vec<f64>,
    /// Phase in degrees (0 for DC).
    pub phase: Vec<f64>,
    /// Magnitude relative to the fundamental.
    pub norm_mag: Vec<f64>,
    /// Phase relative to the fundamental, degrees.
    pub norm_phase: Vec<f64>,
    /// Total harmonic distortion, percent.
    pub thd: f64,
}

/// Fourier analysis of `values` sampled at increasing `time` over its last
/// period of `fundamental` Hz.
pub fn fourier_series(
    signal: &str,
    time: &[f64],
    values: &[f64],
    fundamental: f64,
) -> Result<FourierResult, SimError> {
    let period = 1.0 / fundamental;
    let (t0, t1) = match (time.first(), time.last()) {
        (Some(&a), Some(&b)) if time.len() >= 2 => (a, b),
        _ => {
            return Err(SimError::BadAnalysis(
                ".four needs at least two transient time points".to_string(),
            ))
        }
    };
    if t1 - t0 < period {
        return Err(SimError::BadAnalysis(format!(
            ".four {}: one period of {} Hz ({:e} s) is longer than the transient span ({:e} s)",
            signal,
            fundamental,
            period,
            t1 - t0
        )));
    }
    let start = t1 - period;
    let dt = period / GRID as f64;
    let mut sin_sum = [0.0; HARMONICS];
    let mut cos_sum = [0.0; HARMONICS];
    let mut k = 0;
    for i in 0..GRID {
        let t = start + i as f64 * dt;
        while k + 1 < time.len() - 1 && time[k + 1] < t {
            k += 1;
        }
        // Linear interpolation (extrapolation at the ends) between k, k+1.
        let (ta, tb) = (time[k], time[k + 1]);
        let y = if tb == ta {
            values[k + 1]
        } else {
            values[k] + (values[k + 1] - values[k]) * (t - ta) / (tb - ta)
        };
        for h in 0..HARMONICS {
            let arg = h as f64 * 2.0 * PI * i as f64 / GRID as f64;
            sin_sum[h] += y * arg.sin();
            cos_sum[h] += y * arg.cos();
        }
    }
    let n = GRID as f64;
    let mut r = FourierResult {
        signal: signal.to_string(),
        fundamental,
        freq: vec![0.0; HARMONICS],
        mag: vec![0.0; HARMONICS],
        phase: vec![0.0; HARMONICS],
        norm_mag: vec![0.0; HARMONICS],
        norm_phase: vec![0.0; HARMONICS],
        thd: 0.0,
    };
    r.mag[0] = cos_sum[0] / n;
    for h in 1..HARMONICS {
        let s = sin_sum[h] * 2.0 / n;
        let c = cos_sum[h] * 2.0 / n;
        r.freq[h] = h as f64 * fundamental;
        r.mag[h] = s.hypot(c);
        r.phase[h] = c.atan2(s).to_degrees();
    }
    for h in 1..HARMONICS {
        r.norm_mag[h] = r.mag[h] / r.mag[1];
        r.norm_phase[h] = r.phase[h] - r.phase[1];
    }
    r.thd = 100.0 * r.norm_mag[2..].iter().map(|m| m * m).sum::<f64>().sqrt();
    Ok(r)
}

/// Apply every `.four` line to a transient result.
pub fn fourier(tran: &Waveforms, specs: &[FourSpec]) -> Result<Vec<FourierResult>, SimError> {
    let mut out = Vec::new();
    for spec in specs {
        for var in &spec.outputs {
            let values = signal(tran, var)?;
            out.push(fourier_series(&var.name(), &tran.time, &values, spec.freq)?);
        }
    }
    Ok(out)
}

/// Values of an output variable in a transient result.
fn signal(tran: &Waveforms, var: &OutputVar) -> Result<Vec<f64>, SimError> {
    let get = |name: String| -> Result<Vec<f64>, SimError> {
        tran.signal(&name)
            .map(<[f64]>::to_vec)
            .ok_or_else(|| SimError::BadAnalysis(format!(".four: no transient signal {}", name)))
    };
    let node = |n: &str| -> Result<Vec<f64>, SimError> {
        if n == "0" {
            Ok(vec![0.0; tran.time.len()])
        } else {
            get(format!("v({})", n))
        }
    };
    match var {
        OutputVar::Voltage { pos, neg } => {
            let mut v = node(pos)?;
            if let Some(n) = neg {
                for (a, b) in v.iter_mut().zip(node(n)?) {
                    *a -= b;
                }
            }
            Ok(v)
        }
        OutputVar::Current { source } => get(format!("i({})", source)),
    }
}

/// Harmonic table with scale `harmonic` (0 = DC): for each signal
/// `freq(...)`, `mag(...)`, `phase(...)`, `norm_mag(...)` and
/// `norm_phase(...)`.
pub fn to_waveforms(results: &[FourierResult]) -> Waveforms {
    let mut names = Vec::new();
    let mut data = Vec::new();
    for r in results {
        for (tag, col) in [
            ("freq", &r.freq),
            ("mag", &r.mag),
            ("phase", &r.phase),
            ("norm_mag", &r.norm_mag),
            ("norm_phase", &r.norm_phase),
        ] {
            names.push(format!("{}({})", tag, r.signal));
            data.push(col.clone());
        }
    }
    Waveforms {
        scale: "harmonic".to_string(),
        time: (0..HARMONICS).map(|h| h as f64).collect(),
        names,
        data,
    }
}

/// THD of each signal (percent) as a one-row table: `thd(v(out))`, ...
pub fn thd_table(results: &[FourierResult]) -> Waveforms {
    Waveforms {
        scale: String::new(),
        time: vec![0.0],
        names: results
            .iter()
            .map(|r| format!("thd({})", r.signal))
            .collect(),
        data: results.iter().map(|r| vec![r.thd]).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_harmonics_and_thd() {
        // 0.5 + sin(wt) + 0.1 sin(3wt + 30 deg), sampled finely over 3 periods.
        let f = 1e3;
        let time: Vec<f64> = (0..=30_000).map(|i| i as f64 * 1e-7).collect();
        let w = 2.0 * PI * f;
        let v: Vec<f64> = time
            .iter()
            .map(|&t| 0.5 + (w * t).sin() + 0.1 * (3.0 * w * t + 30f64.to_radians()).sin())
            .collect();
        let r = fourier_series("v(x)", &time, &v, f).unwrap();
        assert!((r.mag[0] - 0.5).abs() < 1e-9);
        assert!((r.mag[1] - 1.0).abs() < 1e-6);
        assert!(r.phase[1].abs() < 1e-3);
        assert!((r.mag[3] - 0.1).abs() < 1e-6);
        assert!((r.phase[3] - 30.0).abs() < 1e-3);
        assert!(r.mag[2] < 1e-9);
        assert!((r.thd - 10.0).abs() < 1e-4);
        assert!((r.freq[3] - 3e3).abs() < 1e-9);
    }

    #[test]
    fn too_short_span_is_an_error() {
        let r = fourier_series("v(x)", &[0.0, 1e-4], &[0.0, 1.0], 1e3);
        assert!(matches!(r, Err(SimError::BadAnalysis(_))));
    }
}
