//! The schematic-to-netlist contract: whatever the editor draws must come out
//! as a netlist that the rspice parser reads back as exactly that circuit.

mod common;

use common::*;
use rspice::analysis::Waveforms;
use rspice::circuit::{Circuit, ElementKind, Waveform};
use rspice_schematic::{export, Device, Model, Pt, Schematic, Source};
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn netlist(s: &Schematic) -> String {
    let out = export(s);
    assert_eq!(
        out.errors().count(),
        0,
        "unexpected errors: {:#?}",
        out.diagnostics
    );
    out.netlist.expect("netlist")
}

fn parse(text: &str) -> Circuit {
    rspice::netlist::parse(text).unwrap_or_else(|e| panic!("{}\n---\n{}", e, text))
}

fn sim(text: &str) -> Waveforms {
    rspice::analysis::run(&parse(text)).expect("simulate")
}

/// Lines that carry circuit content: no title, comments or blank lines.
fn body(deck: &str) -> Vec<String> {
    deck.lines()
        .skip(1)
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('*'))
        .map(str::to_string)
        .collect()
}

#[test]
fn examples_reproduce_the_handwritten_decks() {
    for (name, sch) in examples() {
        let generated = netlist(&sch);
        let deck_path = root().join("../../examples").join(format!("{}.cir", name));
        let deck = std::fs::read_to_string(&deck_path).unwrap();

        // Same text, line for line.
        assert_eq!(body(&generated), body(&deck), "{}:\n{}", name, generated);
        assert_eq!(
            generated.lines().next(),
            deck.lines().next(),
            "{} title",
            name
        );

        // And the same simulation result.
        let (a, b) = (sim(&generated), sim(&deck));
        assert_eq!(a.time, b.time, "{}", name);
        for sig in &b.names {
            assert_eq!(a.signal(sig), b.signal(sig), "{}: {}", name, sig);
        }
    }
}

#[test]
fn example_files_are_up_to_date() {
    // RSPICE_BLESS=1 cargo test -p rspice-schematic rewrites them.
    let bless = std::env::var_os("RSPICE_BLESS").is_some();
    for (name, sch) in examples() {
        let path = root().join("examples").join(format!("{}.rsch", name));
        if bless {
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(&path, sch.to_json() + "\n").unwrap();
        }
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {} (run with RSPICE_BLESS=1)", path.display(), e));
        assert_eq!(
            Schematic::from_json(&text).unwrap(),
            sch,
            "{}",
            path.display()
        );
    }
}

#[test]
fn moving_or_rotating_the_sheet_keeps_the_netlist() {
    for (name, sch) in examples() {
        let reference = netlist(&sch);
        for rot in 0..4 {
            for offset in [Pt::new(0, 0), Pt::new(37, -11), Pt::new(-500, 1000)] {
                let mut t = sch.clone();
                t.transform(rot, offset);
                assert_eq!(netlist(&t), reference, "{} rot {} {:?}", name, rot, offset);
            }
        }
    }
}

/// A source driving a resistor to ground, parsed back by rspice.
fn parsed_source(src: Source) -> Waveform {
    let mut s = Schematic::default();
    s.add(Device::Vsource { source: src }, p(0, 0), 0);
    s.add(r("1k"), p(0, -4), 0); // stacked on V1: shares the pin at (0,-2)
    s.add(Device::Ground, p(0, 2), 0);
    s.wire(p(0, -6), p(4, -6));
    s.wire(p(4, -6), p(4, 2));
    s.wire(p(4, 2), p(0, 2));
    let c = parse(&netlist(&s));
    match &c.elements[0].kind {
        ElementKind::VoltageSource { wave, .. } => wave.clone(),
        k => panic!("{:?}", k),
    }
}

/// The simulator's reading of a number (`3n` is not exactly `3e-9`).
fn n(text: &str) -> f64 {
    rspice::units::parse_value(text).unwrap()
}

#[test]
fn every_source_type_round_trips() {
    let s = |v: &str| v.to_string();
    assert_eq!(parsed_source(Source::dc("-2.5")), Waveform::Dc(-2.5));
    assert_eq!(
        parsed_source(pulse(["0", "5", "1u", "2n", "3n", "", ""])),
        Waveform::Pulse {
            v1: 0.0,
            v2: 5.0,
            td: n("1u"),
            tr: Some(n("2n")),
            tf: Some(n("3n")),
            pw: None,
            per: None
        }
    );
    assert_eq!(
        parsed_source(Source::Sin {
            vo: s("1"),
            va: s("2"),
            freq: s("1k"),
            td: s("1m"),
            theta: s("10"),
            phase: s("90"),
        }),
        Waveform::Sin {
            vo: 1.0,
            va: 2.0,
            freq: Some(1e3),
            td: n("1m"),
            theta: 10.0,
            phase: 90.0
        }
    );
    assert_eq!(
        parsed_source(Source::Exp {
            v1: s("0"),
            v2: s("1"),
            td1: s(""),
            tau1: s(""),
            td2: s(""),
            tau2: s(""),
        }),
        Waveform::Exp {
            v1: 0.0,
            v2: 1.0,
            td1: 0.0,
            tau1: None,
            td2: None,
            tau2: None
        }
    );
    assert_eq!(
        parsed_source(Source::Pwl {
            points: vec![(s("0"), s("0")), (s("1m"), s("2")), (s("1m"), s("-1"))],
        }),
        Waveform::Pwl(vec![(0.0, 0.0), (n("1m"), 2.0), (n("1m"), -1.0)])
    );
    // Every default the editor offers is valid.
    for kw in ["DC", "PULSE", "SIN", "EXP", "PWL"] {
        parsed_source(Source::default_of(kw));
    }
}

#[test]
fn values_read_back_identically() {
    let values = [
        "1", "4.7k", "10u", "1meg", "1MEG", "2.5e-3", "100pF", "1kohm", "3ohms", "-1.5m", "1e3k",
        ".5", "2mil", "1f", "7g", "1t", "33n", "8p", "1e+2",
    ];
    for v in values {
        let mut s = Schematic::default();
        s.add(r(v), p(0, 0), 0);
        s.add(Device::Ground, p(0, 2), 0);
        s.label(p(0, -2), "a");
        let c = parse(&netlist(&s));
        let ours = rspice_schematic::value::parse_spice_number(v).unwrap();
        assert_eq!(rspice::units::parse_value(v), Some(ours), "{}", v);
        assert_eq!(
            c.elements[0].kind,
            ElementKind::Resistor { r: ours },
            "{}",
            v
        );
    }
}

#[test]
fn current_source_direction_follows_spice() {
    // Pin 1 on top: I1 drives current from the top net, through itself, into
    // the bottom net. With the top grounded, current is pushed into "out".
    let mut s = Schematic::default();
    s.tran.tstep = "1u".into();
    s.tran.tstop = "10m".into();
    s.add(
        Device::Isource {
            source: Source::dc("1m"),
        },
        p(0, 0),
        0,
    );
    s.add(r("1k"), p(4, 0), 0);
    s.add(Device::Ground, p(0, -2), 0);
    s.wire(p(0, -2), p(4, -2));
    s.wire(p(0, 2), p(4, 2));
    s.label(p(4, 2), "out");
    let text = netlist(&s);
    assert!(text.contains("I1 0 out DC 1m"), "{}", text);
    let w = sim(&text);
    assert!((w.at("v(out)", 5e-3).unwrap() - 1.0).abs() < 1e-9);
}

#[test]
fn labels_connect_separate_drawings() {
    // Source and load drawn apart, joined only by labels.
    let mut s = Schematic::default();
    s.add(
        Device::Vsource {
            source: Source::dc("10"),
        },
        p(0, 0),
        0,
    );
    s.add(Device::Ground, p(0, 2), 0);
    s.label(p(0, -2), "Supply");
    s.add(r("3k"), p(50, 0), 0);
    s.add(r("1k"), p(50, 4), 0);
    s.label(p(50, -2), "supply");
    s.label(p(50, 2), "out");
    s.label(p(50, 6), "GND");
    let text = netlist(&s);
    let w = sim(&text);
    assert!(
        (w.at("v(out)", 1e-3).unwrap() - 2.5).abs() < 1e-9,
        "{}",
        text
    );
}

/// Small deterministic PRNG so the randomized test is reproducible.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Random circuits drawn with random rotations, rails, T junctions, wire
/// crossings and labels. The parsed netlist must have exactly the intended
/// topology.
#[test]
fn random_circuits_keep_their_topology() {
    let mut rng = Lcg(0x5eed);
    for case in 0..300 {
        let num_nodes = 2 + rng.below(6) as usize; // including ground (node 0)
        let num_elems = 1 + rng.below(10) as usize;
        let mut s = Schematic::default();
        // Each intended node k has a rail above (y = -20 - 4k) and below
        // (y = 20 + 4k) the components, which stand in columns 10 apart.
        let right = 10 * num_elems as i32 + 10;
        let left = |k: usize| -10 - 2 * k as i32;
        let up = |k: usize| -20 - 4 * k as i32;
        let down = |k: usize| 20 + 4 * k as i32;
        for k in 0..num_nodes {
            s.wire(p(left(k), up(k)), p(right, up(k)));
            s.wire(p(left(k), down(k)), p(right, down(k)));
            match (k, rng.below(3)) {
                (0, 0) => {
                    s.add(Device::Ground, p(left(k), up(k)), 0);
                    s.add(Device::Ground, p(left(k), down(k)), 0);
                }
                (0, _) => {
                    s.add(Device::Ground, p(right, down(k)), 0);
                    s.label(p(right, up(k)), "gnd");
                }
                (_, 0) => {
                    // A wire on the far left joins the two rails; it crosses
                    // the other rails without connecting to them.
                    s.wire(p(left(k), up(k)), p(left(k), down(k)));
                }
                _ => {
                    let name = format!("node{}", k);
                    s.label(p(right - 3, up(k)), &name);
                    s.label(p(right, down(k)), &name.to_uppercase());
                }
            }
        }
        let mut expected = Vec::new();
        for e in 0..num_elems {
            let letter = ['r', 'c', 'l', 'v', 'i', 'd', 'q', 'p', 'n', 'm'][rng.below(10) as usize];
            let device = Device::default_for(letter).unwrap();
            let x = 10 * e as i32;
            let rot = rng.below(4) as u8;
            let idx = s.add(device, p(x, 0), rot);
            let pins = s.components[idx].pins();
            // A node per pin, at least two different ones; the first
            // element is grounded so the circuit always is.
            let nodes: Vec<usize> = loop {
                let mut n: Vec<usize> = (0..pins.len())
                    .map(|_| rng.below(num_nodes as u64) as usize)
                    .collect();
                if e == 0 {
                    n[0] = 0;
                }
                if n.iter().any(|&x| x != n[0]) {
                    break n;
                }
            };
            // Each pin is wired straight up to its node's upper rail, or
            // down to the lower rail if another pin of the part is above it
            // in the same column, so no wire runs through a pin.
            for (k, &pin) in pins.iter().enumerate() {
                let blocked_above = pins.iter().any(|q| q.x == pin.x && q.y < pin.y);
                let rail = if blocked_above {
                    down(nodes[k])
                } else {
                    up(nodes[k])
                };
                s.wire(pin, p(pin.x, rail));
            }
            expected.push((s.components[idx].name.to_ascii_lowercase(), nodes));
        }

        let text = netlist(&s);
        let c = parse(&text);
        let parsed: std::collections::HashMap<String, Vec<usize>> = c
            .elements
            .iter()
            .map(|e| (e.name.clone(), vec![e.pos, e.neg]))
            .chain(c.devices.iter().map(|d| {
                // A BJT also lists its base again and its substrate
                // (ground): compare the schematic pins only.
                let n = if d.name.starts_with('q') {
                    3
                } else {
                    d.nodes.len()
                };
                (d.name.clone(), d.nodes[..n].to_vec())
            }))
            .collect();
        assert_eq!(parsed.len(), num_elems, "case {}\n{}", case, text);
        // Intended node -> parsed node must be a consistent bijection.
        let mut map: Vec<Option<usize>> = vec![None; num_nodes];
        map[0] = Some(0);
        for (name, nodes) in &expected {
            let got = &parsed[name];
            assert_eq!(got.len(), nodes.len(), "case {} {}", case, name);
            for (&want, &got) in nodes.iter().zip(got) {
                match map[want] {
                    Some(m) => assert_eq!(m, got, "case {} {}\n{}", case, name, text),
                    None => {
                        assert!(
                            !map.contains(&Some(got)),
                            "case {} merged nets\n{}",
                            case,
                            text
                        );
                        map[want] = Some(got);
                    }
                }
            }
        }
        // Labelled nodes keep their (lowercased) label as the node name.
        for (k, m) in map.iter().enumerate() {
            if let Some(m) = m {
                let n = &c.node_names[*m];
                assert!(
                    k == 0 && n == "0"
                        || n == &format!("node{}", k)
                        || n.starts_with('n') && n[1..].parse::<u32>().is_ok(),
                    "case {} node {} named {}",
                    case,
                    k,
                    n
                );
            }
        }
    }
}

#[test]
fn bsim3_models_are_recognised_by_level() {
    assert!(Model::default_bsim3(false).is_bsim3());
    assert!(Model::default_bsim3(true).is_bsim3());
    assert!(!Model::default_mos(false).is_bsim3());
    let level8 = Model {
        name: "m".into(),
        params: vec![(" level ".into(), "8".into())],
    };
    assert!(level8.is_bsim3());
}

#[test]
fn transient_settings_reach_the_simulator() {
    use rspice::circuit::Method;
    use rspice_schematic::IntegrationMethod;
    // Defaults add nothing to the deck (the examples stay line for line).
    let s = rc_step();
    let text = netlist(&s);
    assert!(!text.contains(".options"), "{}", text);
    assert!(text.contains(".tran 10u 8m\n"), "{}", text);

    let mut s = rc_step();
    s.tran.tmax = "2m".into();
    s.tran.method = IntegrationMethod::Gear;
    s.tran.maxord = 4;
    s.tran.reltol = "1e-5".into();
    let text = netlist(&s);
    assert!(
        text.contains(".options method=gear maxord=4 reltol=1e-5\n.tran 10u 8m 0 2m\n"),
        "{}",
        text
    );
    let c = parse(&text);
    assert_eq!(c.method, Method::Gear);
    assert_eq!((c.options.maxord, c.options.reltol), (4, 1e-5));
    assert_eq!(c.tran.as_ref().unwrap().tmax, Some(2e-3));
    // The step really is limited by TMAX and the RC result stays exact.
    let w = sim(&text);
    assert!(w
        .time
        .windows(2)
        .all(|p| p[1] - p[0] <= 2e-3 * (1.0 + 1e-9)));
    let tau = 1e-3;
    let v = w.at("v(out)", 2.5e-3).unwrap();
    assert!((v - (1.0 - (-2e-3f64 / tau).exp())).abs() < 2e-3, "{v}");

    // Gear-2 is the default order and needs no maxord; trapezoidal ignores it.
    s.tran.maxord = 2;
    assert!(netlist(&s).contains(".options method=gear reltol=1e-5\n"));
    s.tran.method = IntegrationMethod::Trap;
    s.tran.maxord = 5;
    s.tran.reltol.clear();
    assert!(!netlist(&s).contains(".options"));

    // Files written before these settings existed still load.
    let old = r#"{"version":1,"title":"t","tran":{"tstep":"1u","tstop":"1m"}}"#;
    let s = Schematic::from_json(old).unwrap();
    assert_eq!(s.tran.method, IntegrationMethod::Trap);
    assert_eq!(s.tran.maxord, 2);
    assert!(s.tran.tmax.is_empty() && s.tran.reltol.is_empty());
    // And the new ones round-trip through JSON.
    let mut s = rc_step();
    s.tran.method = IntegrationMethod::Gear;
    s.tran.maxord = 6;
    s.tran.tmax = "1m".into();
    assert_eq!(Schematic::from_json(&s.to_json()).unwrap(), s);
}
