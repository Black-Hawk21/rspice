//! Circuit analyses.

pub mod dc;
pub mod mna;
pub mod tran;

use crate::circuit::Circuit;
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
    /// A `.dc` sweep names an element that cannot be swept.
    BadSweep(String),
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SimError::NoAnalysis => write!(
                f,
                "no supported analysis (.op, .dc, .tran) found in netlist"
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
            SimError::BadSweep(msg) => write!(f, "{}", msg),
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

/// Kind of analysis a result came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisKind {
    Op,
    Dc,
    Tran,
}

impl AnalysisKind {
    /// Short lowercase name, `op`, `dc` or `tran`.
    pub fn name(self) -> &'static str {
        match self {
            AnalysisKind::Op => "op",
            AnalysisKind::Dc => "dc",
            AnalysisKind::Tran => "tran",
        }
    }
}

/// Run the deck's main analysis: `.tran` if present, else `.dc`, else `.op`.
/// Use [`run_all`] to get every requested analysis.
pub fn run(c: &Circuit) -> Result<Waveforms, SimError> {
    if c.tran.is_some() {
        tran::transient(c)
    } else if c.dc.is_some() {
        dc::dc_sweep(c)
    } else if c.op {
        dc::op(c)
    } else {
        Err(SimError::NoAnalysis)
    }
}

/// Run every analysis requested in the deck, in the order `.op`, `.dc`,
/// `.tran`.
pub fn run_all(c: &Circuit) -> Result<Vec<(AnalysisKind, Waveforms)>, SimError> {
    let mut out = Vec::new();
    if c.op {
        out.push((AnalysisKind::Op, dc::op(c)?));
    }
    if c.dc.is_some() {
        out.push((AnalysisKind::Dc, dc::dc_sweep(c)?));
    }
    if c.tran.is_some() {
        out.push((AnalysisKind::Tran, tran::transient(c)?));
    }
    if out.is_empty() {
        return Err(SimError::NoAnalysis);
    }
    Ok(out)
}
