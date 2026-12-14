//! `rspice-sch2cir`: convert a schematic (`.rsch`) to a SPICE netlist.

use std::process::ExitCode;

const USAGE: &str = "usage: rspice-sch2cir <schematic.rsch> [-o netlist.cir]

Converts a schematic saved by rspice-gui to a SPICE netlist (stdout by
default). Problems are printed to stderr; the exit status is 1 if any of
them is an error.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut input = None;
    let mut output = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "-o" | "--output" => match it.next() {
                Some(p) => output = Some(p.clone()),
                None => return usage("-o needs a file name"),
            },
            "-h" | "--help" => {
                println!("{}", USAGE);
                return ExitCode::SUCCESS;
            }
            _ if input.is_none() => input = Some(a.clone()),
            _ => return usage(&format!("unexpected argument '{}'", a)),
        }
    }
    let Some(input) = input else {
        return usage("no schematic given");
    };
    let text = match std::fs::read_to_string(&input) {
        Ok(t) => t,
        Err(e) => return fail(&format!("cannot read {}: {}", input, e)),
    };
    let sch = match rspice_schematic::Schematic::from_json(&text) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}: {}", input, e)),
    };
    let out = rspice_schematic::export(&sch);
    for d in &out.diagnostics {
        eprintln!("{}", d);
    }
    let Some(netlist) = out.netlist else {
        return ExitCode::FAILURE;
    };
    match output {
        Some(path) => {
            if let Err(e) = std::fs::write(&path, netlist) {
                return fail(&format!("cannot write {}: {}", path, e));
            }
        }
        None => print!("{}", netlist),
    }
    ExitCode::SUCCESS
}

fn usage(msg: &str) -> ExitCode {
    eprintln!("error: {}\n\n{}", msg, USAGE);
    ExitCode::from(2)
}

fn fail(msg: &str) -> ExitCode {
    eprintln!("error: {}", msg);
    ExitCode::FAILURE
}
