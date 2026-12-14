use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::process::ExitCode;

const USAGE: &str =
    "usage: rspice <netlist> [-o output.csv] [--ac-format mag-phase|re-im] [--stats]

Runs the analyses in a SPICE netlist (.op, .dc, .ac, .tran, .noise, .tf,
.four, .meas) and writes the results as CSV (time, frequency or swept value, node
voltages v(...), branch currents i(...)) to stdout or a file. .ac results have
two columns per signal: mag(v(out)) and phase(v(out)) in degrees (the
default), or re(v(out)) and im(v(out)) with --ac-format re-im. .noise writes
spectra (noise) and integrated totals (noise-total), .four a harmonic table
(four) and the THD (four-thd), .meas one row of results per analysis
(meas-tran, meas-dc, meas-ac; NaN where a measurement failed). When the deck has more than one result table,
each gets its own file (output-op.csv, output-ac.csv, output-noise.csv,
output-noise-total.csv, ...) or, on stdout, its own block after a
'# <analysis>' line.
--stats reports the .tran time-step statistics (accepted steps, steps redone
for truncation error or Newton failure, highest integration order) on stderr.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut input = None;
    let mut output = None;
    let mut ac_format = rspice::analysis::AcFormat::MagPhase;
    let mut stats = false;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "-o" | "--output" => match it.next() {
                Some(p) => output = Some(p.clone()),
                None => return usage_error("-o needs a file name"),
            },
            "--ac-format" => match it.next().map(String::as_str) {
                Some("mag-phase") => ac_format = rspice::analysis::AcFormat::MagPhase,
                Some("re-im") => ac_format = rspice::analysis::AcFormat::ReIm,
                _ => return usage_error("--ac-format needs mag-phase or re-im"),
            },
            "--stats" => stats = true,
            "-h" | "--help" => {
                println!("{}", USAGE);
                return ExitCode::SUCCESS;
            }
            _ if input.is_none() => input = Some(a.clone()),
            _ => return usage_error(&format!("unexpected argument '{}'", a)),
        }
    }
    let Some(input) = input else {
        return usage_error("no netlist given");
    };

    let text = match std::fs::read_to_string(&input) {
        Ok(t) => t,
        Err(e) => return fail(&format!("cannot read {}: {}", input, e)),
    };
    let circuit = match rspice::netlist::parse_in(&text, std::path::Path::new(&input).parent()) {
        Ok(c) => c,
        Err(e) => return fail(&format!("{}:{}", input, e)),
    };
    for w in &circuit.warnings {
        eprintln!("warning: {}", w);
    }
    let results = match rspice::analysis::run_all_meas(&circuit, ac_format) {
        Ok((r, meas)) => {
            for m in meas.iter().filter_map(|m| m.error.as_ref()) {
                eprintln!("warning: {}", m);
            }
            r
        }
        Err(e) => return fail(&e.to_string()),
    };
    let multiple = results.len() > 1;
    if stats && circuit.tran.is_some() {
        if let Ok((_, s)) = rspice::analysis::tran::transient_with_stats(&circuit) {
            eprintln!(
                "tran: {} steps accepted, {} redone for truncation error, {} for Newton failure, highest order {}",
                s.accepted, s.rejected_lte, s.rejected_newton, s.max_order
            );
        }
    }

    let written = match &output {
        Some(path) => results.iter().try_for_each(|(kind, w)| {
            let path = if multiple {
                suffixed(path, kind.name())
            } else {
                path.clone()
            };
            let mut f = BufWriter::new(File::create(path)?);
            w.write_csv(&mut f)?;
            f.flush()
        }),
        None => {
            let mut out = BufWriter::new(io::stdout().lock());
            results
                .iter()
                .enumerate()
                .try_for_each(|(n, (kind, w))| {
                    if multiple {
                        if n > 0 {
                            writeln!(out)?;
                        }
                        writeln!(out, "# {}", kind.name())?;
                    }
                    w.write_csv(&mut out)
                })
                .and_then(|_| out.flush())
        }
    };
    match written {
        Ok(()) => ExitCode::SUCCESS,
        // Output piped into e.g. `head` that closed early.
        Err(e) if e.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(e) => fail(&format!("cannot write output: {}", e)),
    }
}

/// `out.csv` -> `out-dc.csv`; `out` -> `out-dc`.
fn suffixed(path: &str, tag: &str) -> String {
    let p = std::path::Path::new(path);
    let stem = p
        .file_stem()
        .map_or_else(String::new, |s| s.to_string_lossy().into_owned());
    let name = match p.extension() {
        Some(ext) => format!("{}-{}.{}", stem, tag, ext.to_string_lossy()),
        None => format!("{}-{}", stem, tag),
    };
    p.with_file_name(name).to_string_lossy().into_owned()
}

fn usage_error(msg: &str) -> ExitCode {
    eprintln!("error: {}\n\n{}", msg, USAGE);
    ExitCode::from(2)
}

fn fail(msg: &str) -> ExitCode {
    eprintln!("error: {}", msg);
    ExitCode::FAILURE
}
