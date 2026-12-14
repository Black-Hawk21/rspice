//! Circuit analyses.

pub mod ac;
pub mod dc;
pub mod disto;
pub mod four;
pub mod ltra;
pub mod meas;
pub mod mna;
pub mod newton;
pub mod noise;
pub mod pz;
pub mod sens;
pub mod tf;
mod tline;
pub mod tran;

use crate::circuit::Circuit;
use crate::complex::Complex;
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub enum SimError {
    /// The deck has no analysis directive this simulator can run.
    NoAnalysis,
    /// The MNA matrix is singular, usually a loop of voltage sources and
    /// inductors or a cut-set of current sources.
    Singular { unknown: String, time: f64 },
    /// Singular MNA matrix in `.op` or at a `.dc` sweep point (`at` says
    /// which, e.g. `v1 = 2`).
    SingularDc { unknown: String, at: String },
    /// Singular small-signal matrix at frequency `freq` (Hz) in `.ac`.
    SingularAc { unknown: String, freq: f64 },
    /// A `.dc` sweep names an element that cannot be swept.
    BadSweep(String),
    /// Newton-Raphson did not converge for the nonlinear devices (`at` says
    /// where, e.g. `the operating point` or `t = 1e-6 s`).
    NoConvergence { at: String },
    /// A `.noise`, `.tf` or `.four` request that cannot be carried out.
    BadAnalysis(String),
    /// The transient step had to be cut below the minimum (1e-11 of TMAX)
    /// at time `time` to meet the truncation-error tolerance.
    TimestepTooSmall { time: f64, step: f64 },
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SimError::NoAnalysis => write!(
                f,
                "no supported analysis (.op, .dc, .ac, .tran, .noise, .tf, .sens, .pz, .disto) found in netlist"
            ),
            SimError::Singular { unknown, time } => write!(
                f,
                "singular matrix at t = {:e} s (check the circuit around {})",
                time, unknown
            ),
            SimError::SingularDc { unknown, at } => write!(
                f,
                "singular matrix in DC analysis at {} (check the circuit around {})",
                at, unknown
            ),
            SimError::SingularAc { unknown, freq } => write!(
                f,
                "singular matrix in AC analysis at f = {:e} Hz (check the circuit around {})",
                freq, unknown
            ),
            SimError::BadSweep(msg) | SimError::BadAnalysis(msg) => write!(f, "{}", msg),
            SimError::NoConvergence { at } => write!(
                f,
                "Newton-Raphson did not converge at {} (check device models and bias)",
                at
            ),
            SimError::TimestepTooSmall { time, step } => write!(
                f,
                "time step too small at t = {:e} s (needed {:e} s)",
                time, step
            ),
        }
    }
}

impl std::error::Error for SimError {}

/// Simulation output: one column per signal, sampled at the points in
/// `time`.
#[derive(Debug, Clone)]
pub struct Waveforms {
    /// Name of the independent variable: `time` for `.tran`, the swept
    /// source (e.g. `v1`) for `.dc`, empty for `.op`.
    pub scale: String,
    /// Values of the independent variable: time points for `.tran`, swept
    /// values for `.dc` (repeating for each outer value in a nested sweep),
    /// a single `0` for `.op`.
    pub time: Vec<f64>,
    /// Signal names, e.g. `v(out)` or `i(v1)`.
    pub names: Vec<String>,
    /// `data[k][j]` is signal `k` at `time[j]`.
    pub data: Vec<Vec<f64>>,
}

impl Waveforms {
    /// Signal by name (case-insensitive), e.g. `v(out)`.
    pub fn signal(&self, name: &str) -> Option<&[f64]> {
        let name = name.to_ascii_lowercase();
        self.names
            .iter()
            .position(|n| *n == name)
            .map(|k| self.data[k].as_slice())
    }

    /// Linearly interpolated value of `name` at time `t`. Needs `time` to be
    /// increasing, so it does not apply to downward or nested `.dc` sweeps.
    pub fn at(&self, name: &str, t: f64) -> Option<f64> {
        let s = self.signal(name)?;
        let k = self.time.partition_point(|&x| x < t);
        if k == 0 {
            return Some(s[0]);
        }
        if k >= self.time.len() {
            return Some(s[s.len() - 1]);
        }
        let (t0, t1) = (self.time[k - 1], self.time[k]);
        Some(s[k - 1] + (s[k] - s[k - 1]) * (t - t0) / (t1 - t0))
    }

    /// Write as CSV with a header row. The first column is the scale
    /// (time or swept value); `.op` results have no scale column.
    pub fn write_csv<W: std::io::Write>(&self, mut w: W) -> std::io::Result<()> {
        let has_scale = !self.scale.is_empty();
        let mut header: Vec<&str> = Vec::new();
        if has_scale {
            header.push(&self.scale);
        }
        header.extend(self.names.iter().map(String::as_str));
        writeln!(w, "{}", header.join(","))?;
        for (j, t) in self.time.iter().enumerate() {
            let mut row: Vec<String> = Vec::new();
            if has_scale {
                row.push(format!("{:.9e}", t));
            }
            row.extend(self.data.iter().map(|col| format!("{:.9e}", col[j])));
            writeln!(w, "{}", row.join(","))?;
        }
        Ok(())
    }
}

/// How complex `.ac` results are written as real columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AcFormat {
    /// `mag(v(out))` and `phase(v(out))`, the phase in degrees.
    #[default]
    MagPhase,
    /// `re(v(out))` and `im(v(out))`.
    ReIm,
}

/// `.ac` output: complex phasors of every signal at each frequency.
#[derive(Debug, Clone)]
pub struct AcResult {
    /// Analysis frequencies in Hz.
    pub freq: Vec<f64>,
    /// Signal names, e.g. `v(out)` or `i(v1)`.
    pub names: Vec<String>,
    /// `data[k][j]` is signal `k` at `freq[j]`.
    pub data: Vec<Vec<Complex>>,
}

impl AcResult {
    /// Signal by name (case-insensitive), e.g. `v(out)`.
    pub fn signal(&self, name: &str) -> Option<&[Complex]> {
        let name = name.to_ascii_lowercase();
        self.names
            .iter()
            .position(|n| *n == name)
            .map(|k| self.data[k].as_slice())
    }

    /// Real-valued table with scale `frequency` and two columns per signal,
    /// for CSV output and plotting.
    pub fn to_waveforms(&self, format: AcFormat) -> Waveforms {
        let mut names = Vec::new();
        let mut data = Vec::new();
        for (name, col) in self.names.iter().zip(&self.data) {
            let (a, b): (Vec<f64>, Vec<f64>) = match format {
                AcFormat::MagPhase => col.iter().map(|z| (z.abs(), z.arg_deg())).unzip(),
                AcFormat::ReIm => col.iter().map(|z| (z.re, z.im)).unzip(),
            };
            let (ta, tb) = match format {
                AcFormat::MagPhase => ("mag", "phase"),
                AcFormat::ReIm => ("re", "im"),
            };
            names.push(format!("{}({})", ta, name));
            names.push(format!("{}({})", tb, name));
            data.push(a);
            data.push(b);
        }
        Waveforms {
            scale: "frequency".to_string(),
            time: self.freq.clone(),
            names,
            data,
        }
    }
}

/// Kind of analysis a result came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisKind {
    Op,
    Dc,
    Ac,
    Tran,
    /// `.tf`: one row with the gain and input / output resistance.
    Tf,
    /// `.noise` spectra.
    Noise,
    /// `.noise` totals integrated over the sweep (one row).
    NoiseTotal,
    /// `.four` harmonic table.
    Four,
    /// `.four` total harmonic distortion (one row).
    FourThd,
    /// `.meas` results of `.tran`, `.dc` and `.ac` (one row each).
    MeasTran,
    MeasDc,
    MeasAc,
    /// `.sens` at DC (one row) and over frequency (complex, like `.ac`).
    Sens,
    SensAc,
    /// `.pz` poles and zeros (one row, real and imaginary parts).
    Pz,
    /// `.disto`: second and third harmonic (complex, like `.ac`), or the
    /// intermodulation products at f1 + f2, f1 - f2 and 2 f1 - f2.
    Disto2,
    Disto3,
    DistoSum,
    DistoDiff,
    Disto2F1MinusF2,
}

impl AnalysisKind {
    /// Short lowercase name: `op`, `dc`, `ac`, `tran`, `tf`, `noise`,
    /// `noise-total`, `four`, `four-thd`, `meas-tran`, `meas-dc`, `meas-ac`,
    /// `sens`, `sens-ac` or `pz`.
    pub fn name(self) -> &'static str {
        match self {
            AnalysisKind::Op => "op",
            AnalysisKind::Dc => "dc",
            AnalysisKind::Ac => "ac",
            AnalysisKind::Tran => "tran",
            AnalysisKind::Tf => "tf",
            AnalysisKind::Noise => "noise",
            AnalysisKind::NoiseTotal => "noise-total",
            AnalysisKind::Four => "four",
            AnalysisKind::FourThd => "four-thd",
            AnalysisKind::MeasTran => "meas-tran",
            AnalysisKind::MeasDc => "meas-dc",
            AnalysisKind::MeasAc => "meas-ac",
            AnalysisKind::Sens => "sens",
            AnalysisKind::SensAc => "sens-ac",
            AnalysisKind::Pz => "pz",
            AnalysisKind::Disto2 => "disto-2f1",
            AnalysisKind::Disto3 => "disto-3f1",
            AnalysisKind::DistoSum => "disto-f1+f2",
            AnalysisKind::DistoDiff => "disto-f1-f2",
            AnalysisKind::Disto2F1MinusF2 => "disto-2f1-f2",
        }
    }
}

/// Run the deck's main analysis: `.tran` if present, else `.dc`, else `.ac`
/// (as magnitude and phase), else `.noise` (spectra), else `.tf`, else
/// `.op`. Use [`run_all`] to get every requested analysis, or [`ac::ac`],
/// [`noise::noise`] and [`four::fourier`] for the structured results.
pub fn run(c: &Circuit) -> Result<Waveforms, SimError> {
    if c.tran.is_some() {
        tran::transient(c)
    } else if c.dc.is_some() {
        dc::dc_sweep(c)
    } else if c.ac.is_some() {
        Ok(ac::ac(c)?.to_waveforms(AcFormat::MagPhase))
    } else if c.noise.is_some() {
        Ok(noise::noise(c)?.to_waveforms())
    } else if c.tf.is_some() {
        tf::tf(c)
    } else if c.op {
        dc::op(c)
    } else {
        Err(SimError::NoAnalysis)
    }
}

/// Run every analysis requested in the deck, in the order `.op`, `.dc`,
/// `.tf`, `.ac`, `.noise` (spectra, then totals), `.tran`, `.four`
/// (harmonics, then THD), writing `.ac` results as magnitude and phase.
/// The `.meas` results of `.dc`, `.ac` and `.tran` follow each of them.
pub fn run_all(c: &Circuit) -> Result<Vec<(AnalysisKind, Waveforms)>, SimError> {
    run_all_with(c, AcFormat::MagPhase)
}

/// [`run_all`] with a choice of `.ac` output format.
pub fn run_all_with(
    c: &Circuit,
    ac_format: AcFormat,
) -> Result<Vec<(AnalysisKind, Waveforms)>, SimError> {
    run_all_meas(c, ac_format).map(|(out, _)| out)
}

/// [`run_all_with`], also returning every `.meas` result (with the reason
/// for each failure).
#[allow(clippy::type_complexity)]
pub fn run_all_meas(
    c: &Circuit,
    ac_format: AcFormat,
) -> Result<(Vec<(AnalysisKind, Waveforms)>, Vec<meas::MeasResult>), SimError> {
    use meas::{MeasAnalysis, MeasData};
    let mut out = Vec::new();
    let mut all_meas = Vec::new();
    let mut measure = |an: MeasAnalysis,
                       kind: AnalysisKind,
                       data: MeasData,
                       out: &mut Vec<(AnalysisKind, Waveforms)>| {
        if c.meas.iter().any(|m| m.analysis == an) {
            let r = meas::run(&c.meas, an, &data);
            out.push((kind, meas::to_waveforms(&r)));
            all_meas.extend(r);
        }
    };
    if c.op {
        out.push((AnalysisKind::Op, dc::op(c)?));
    }
    if c.dc.is_some() {
        let w = dc::dc_sweep(c)?;
        out.push((AnalysisKind::Dc, w.clone()));
        measure(
            MeasAnalysis::Dc,
            AnalysisKind::MeasDc,
            MeasData::Real(&w),
            &mut out,
        );
    }
    if c.tf.is_some() {
        out.push((AnalysisKind::Tf, tf::tf(c)?));
    }
    if c.pz.is_some() {
        out.push((AnalysisKind::Pz, pz::pz(c)?.to_waveforms()));
    }
    if let Some(s) = &c.sens {
        if s.ac.is_some() {
            out.push((
                AnalysisKind::SensAc,
                sens::sens_ac(c)?.to_waveforms(ac_format),
            ));
        } else {
            out.push((AnalysisKind::Sens, sens::sens_dc(c)?));
        }
    }
    if c.disto.is_some() {
        match disto::disto(c)? {
            disto::DistoResult::Harmonics { second, third } => {
                out.push((AnalysisKind::Disto2, second.to_waveforms(ac_format)));
                out.push((AnalysisKind::Disto3, third.to_waveforms(ac_format)));
            }
            disto::DistoResult::Intermod { sum, diff, third } => {
                out.push((AnalysisKind::DistoSum, sum.to_waveforms(ac_format)));
                out.push((AnalysisKind::DistoDiff, diff.to_waveforms(ac_format)));
                out.push((AnalysisKind::Disto2F1MinusF2, third.to_waveforms(ac_format)));
            }
        }
    }
    if c.ac.is_some() {
        let a = ac::ac(c)?;
        out.push((AnalysisKind::Ac, a.to_waveforms(ac_format)));
        measure(
            MeasAnalysis::Ac,
            AnalysisKind::MeasAc,
            MeasData::Ac(&a),
            &mut out,
        );
    }
    if c.noise.is_some() {
        let n = noise::noise(c)?;
        out.push((AnalysisKind::Noise, n.to_waveforms()));
        out.push((AnalysisKind::NoiseTotal, n.totals()));
    }
    if c.tran.is_some() {
        let w = tran::transient(c)?;
        let four = if c.four.is_empty() {
            None
        } else {
            Some(four::fourier(&w, &c.four)?)
        };
        out.push((AnalysisKind::Tran, w.clone()));
        if let Some(f) = four {
            out.push((AnalysisKind::Four, four::to_waveforms(&f)));
            out.push((AnalysisKind::FourThd, four::thd_table(&f)));
        }
        measure(
            MeasAnalysis::Tran,
            AnalysisKind::MeasTran,
            MeasData::Real(&w),
            &mut out,
        );
    }
    if out.is_empty() {
        return Err(SimError::NoAnalysis);
    }
    Ok((out, all_meas))
}
