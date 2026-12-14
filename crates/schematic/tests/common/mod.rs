//! Schematics shared by the tests. Each one redraws a deck from the
//! simulator's `examples/` directory and is also saved as
//! `crates/schematic/examples/<name>.rsch` for the editor.

#![allow(dead_code)]

use rspice_schematic::{Device, Model, Pt, Schematic, Source};

pub fn p(x: i32, y: i32) -> Pt {
    Pt::new(x, y)
}

pub fn r(v: &str) -> Device {
    Device::Resistor { value: v.into() }
}

pub fn c(v: &str, ic: &str) -> Device {
    Device::Capacitor {
        value: v.into(),
        ic: ic.into(),
    }
}

pub fn l(v: &str, ic: &str) -> Device {
    Device::Inductor {
        value: v.into(),
        ic: ic.into(),
    }
}

pub fn pulse(args: [&str; 7]) -> Source {
    let [v1, v2, td, tr, tf, pw, per] = args.map(String::from);
    Source::Pulse {
        v1,
        v2,
        td,
        tr,
        tf,
        pw,
        per,
    }
}

/// `examples/rc_step.cir`
pub fn rc_step() -> Schematic {
    let mut s = Schematic {
        title: "RC low-pass, step response (tau = 1 ms)".into(),
        ..Default::default()
    };
    s.tran.tstep = "10u".into();
    s.tran.tstop = "8m".into();
    s.add(
        Device::Vsource {
            source: pulse(["0", "1", "0.5m", "1u", "1u", "4m", "10m"]),
        },
        p(0, 0),
        0,
    );
    s.add(r("1k"), p(6, -6), 3); // horizontal, pin 1 on the left
    s.add(c("1u", ""), p(12, 0), 0);
    s.add(Device::Ground, p(6, 2), 0); // on the bottom wire (a T junction)
    s.wire(p(0, -2), p(0, -6));
    s.wire(p(0, -6), p(4, -6));
    s.wire(p(8, -6), p(12, -6));
    s.wire(p(12, -6), p(12, -2));
    s.wire(p(0, 2), p(12, 2));
    s.label(p(0, -6), "in");
    s.label(p(12, -6), "out");
    s
}

/// `examples/rlc_series.cir`
pub fn rlc_series() -> Schematic {
    let mut s = Schematic {
        title: "Series RLC, underdamped ringing (f0 ~ 5.03 kHz, Q ~ 3.2)".into(),
        ..Default::default()
    };
    s.tran.tstep = "1u".into();
    s.tran.tstop = "2m".into();
    s.add(
        Device::Vsource {
            source: pulse(["0", "1", "0", "1u", "1u", "0.5m", "1m"]),
        },
        p(0, 0),
        0,
    );
    s.add(r("10"), p(6, -6), 3);
    s.add(l("1m", ""), p(14, -6), 3);
    s.add(c("1u", ""), p(20, 0), 0);
    s.add(Device::Ground, p(0, 2), 0); // directly on V1's pin
    s.wire(p(0, -2), p(0, -6));
    s.wire(p(0, -6), p(4, -6));
    s.wire(p(8, -6), p(12, -6));
    s.wire(p(16, -6), p(20, -6));
    s.wire(p(20, -6), p(20, -2));
    s.wire(p(0, 2), p(20, 2));
    s.label(p(0, -6), "in");
    s.label(p(10, -6), "a"); // middle of a wire
    s.label(p(20, -6), "b");
    s
}

/// `examples/isrc_rc.cir`
pub fn isrc_rc() -> Schematic {
    let mut s = Schematic {
        title: "Current source charging a parallel RC, with series caps (floating midpoint)".into(),
        ..Default::default()
    };
    s.tran.tstep = "1u".into();
    s.tran.tstop = "1m".into();
    // Upside down: pin 1 (where current enters) at the bottom, on ground.
    s.add(
        Device::Isource {
            source: pulse(["0", "1m", "0", "1u", "1u", "200u", "400u"]),
        },
        p(0, 0),
        2,
    );
    s.add(r("2k"), p(8, 0), 0);
    s.add(c("200n", ""), p(16, 0), 0);
    s.add(c("200n", ""), p(16, 6), 0);
    s.add(Device::Ground, p(0, 2), 0);
    s.wire(p(0, -2), p(16, -2)); // R1's top pin sits on this wire
    s.wire(p(16, 2), p(16, 4));
    s.wire(p(0, 2), p(8, 2));
    s.wire(p(8, 2), p(8, 8));
    s.wire(p(8, 8), p(16, 8));
    s.label(p(4, -2), "top");
    s.label(p(16, 3), "mid");
    s
}

/// `examples/lc_tank_uic.cir`
pub fn lc_tank_uic() -> Schematic {
    let mut s = Schematic {
        title: "LC tank released from a charged capacitor (UIC)".into(),
        ..Default::default()
    };
    s.tran.tstep = "1u".into();
    s.tran.tstop = "1m".into();
    s.tran.uic = true;
    s.add(c("1u", "1"), p(0, 0), 0);
    s.add(l("1m", ""), p(8, 0), 0);
    s.add(r("1meg"), p(16, 0), 0);
    s.add(Device::Ground, p(8, 2), 0);
    s.wire(p(0, -2), p(16, -2));
    s.wire(p(0, 2), p(16, 2));
    s.label(p(0, -2), "top");
    s
}

pub fn model(name: &str, params: &[(&str, &str)]) -> Model {
    Model {
        name: name.into(),
        params: params
            .iter()
            .map(|&(k, v)| (k.to_string(), v.to_string()))
            .collect(),
    }
}

/// Rename component `i`.
fn name(s: &mut Schematic, i: usize, n: &str) {
    s.components[i].name = n.into();
}

/// `examples/diode_rectifier.cir`
pub fn diode_rectifier() -> Schematic {
    let mut s = Schematic {
        title: "Half-wave rectifier with smoothing capacitor (junction and diffusion charge)"
            .into(),
        ..Default::default()
    };
    s.tran.tstep = "1u".into();
    s.tran.tstop = "3m".into();
    s.add(
        Device::Vsource {
            source: Source::Sin {
                vo: "0".into(),
                va: "5".into(),
                freq: "1k".into(),
                td: "".into(),
                theta: "".into(),
                phase: "".into(),
            },
        },
        p(0, 0),
        0,
    );
    s.add(
        Device::Diode {
            model: model(
                "dsig",
                &[
                    ("IS", "2.52n"),
                    ("N", "1.752"),
                    ("CJO", "4p"),
                    ("M", "0.4"),
                    ("TT", "20n"),
                ],
            ),
        },
        p(6, -6),
        3, // anode on the left
    );
    s.add(c("2u", ""), p(12, 0), 0);
    s.add(r("1k"), p(18, 0), 0);
    s.add(Device::Ground, p(6, 2), 0);
    s.wire(p(0, -2), p(0, -6));
    s.wire(p(0, -6), p(4, -6));
    s.wire(p(8, -6), p(18, -6));
    s.wire(p(12, -6), p(12, -2)); // T onto the top wire
    s.wire(p(18, -6), p(18, -2));
    s.wire(p(0, 2), p(18, 2));
    s.label(p(0, -6), "in");
    s.label(p(12, -6), "out");
    s
}

/// `examples/bjt_switch.cir`
pub fn bjt_switch() -> Schematic {
    let mut s = Schematic {
        title:
            "NPN switch driven through a base resistor, with junction capacitance and transit times"
                .into(),
        ..Default::default()
    };
    s.tran.tstep = "0.2n".into();
    s.tran.tstop = "2.5u".into();
    let vcc = s.add(
        Device::Vsource {
            source: Source::dc("5"),
        },
        p(0, 0),
        0,
    );
    name(&mut s, vcc, "VCC");
    s.add(
        Device::Vsource {
            source: pulse(["0", "5", "100n", "5n", "5n", "1u", "2u"]),
        },
        p(6, 4),
        0,
    );
    let rb = s.add(r("4.7k"), p(14, 0), 3);
    name(&mut s, rb, "RB");
    let rc = s.add(r("1k"), p(20, -6), 0);
    name(&mut s, rc, "RC");
    s.add(
        Device::Bjt {
            pnp: false,
            model: model(
                "qn",
                &[
                    ("IS", "1e-15"),
                    ("BF", "100"),
                    ("BR", "2"),
                    ("VAF", "80"),
                    ("CJE", "2p"),
                    ("CJC", "1.5p"),
                    ("TF", "0.3n"),
                    ("TR", "20n"),
                ],
            ),
        },
        p(20, 0),
        0,
    );
    s.add(Device::Ground, p(0, 2), 0);
    s.add(Device::Ground, p(6, 6), 0);
    s.add(Device::Ground, p(20, 2), 0); // on the emitter
    s.wire(p(6, 2), p(6, 0));
    s.wire(p(6, 0), p(12, 0));
    s.wire(p(16, 0), p(18, 0)); // RB to the base
    s.wire(p(20, -4), p(20, -2)); // RC to the collector
    s.wire(p(0, -2), p(0, -10));
    s.wire(p(0, -10), p(20, -10));
    s.wire(p(20, -10), p(20, -8));
    s.label(p(10, -10), "vcc");
    s.label(p(6, 0), "in");
    s.label(p(17, 0), "b");
    s.label(p(20, -3), "c");
    s
}

/// Settings of an inverter drawing: supply, input pulse, device sizes
/// (W, L), models, load and `.tran` settings.
struct Inverter<'a> {
    title: &'a str,
    vdd: &'a str,
    pulse: [&'a str; 7],
    pmos: (&'a str, &'a str, Model),
    nmos: (&'a str, &'a str, Model),
    load: &'a str,
    tran: (&'a str, &'a str),
}

fn inverter(inv: Inverter) -> Schematic {
    let mut s = Schematic {
        title: inv.title.into(),
        ..Default::default()
    };
    s.tran.tstep = inv.tran.0.into();
    s.tran.tstop = inv.tran.1.into();
    let vdd = s.add(
        Device::Vsource {
            source: Source::dc(inv.vdd),
        },
        p(0, 0),
        0,
    );
    name(&mut s, vdd, "VDD");
    let vin = s.add(
        Device::Vsource {
            source: pulse(inv.pulse),
        },
        p(6, 4),
        0,
    );
    name(&mut s, vin, "VIN");
    let (w, l, model) = inv.pmos;
    let pm = s.add(
        Device::Mosfet {
            pmos: true,
            w: w.into(),
            l: l.into(),
            model,
        },
        p(14, -4), // source on top
        0,
    );
    name(&mut s, pm, "MP");
    let (w, l, model) = inv.nmos;
    let nm = s.add(
        Device::Mosfet {
            pmos: false,
            w: w.into(),
            l: l.into(),
            model,
        },
        p(14, 2),
        0,
    );
    name(&mut s, nm, "MN");
    let cl = s.add(c(inv.load, ""), p(20, 1), 0);
    name(&mut s, cl, "CL");
    s.add(Device::Ground, p(0, 2), 0);
    s.add(Device::Ground, p(6, 6), 0);
    s.add(Device::Ground, p(14, 4), 0);
    s.add(Device::Ground, p(20, 3), 0);
    // Drains together, output to the load.
    s.wire(p(14, -2), p(14, 0));
    s.wire(p(14, -1), p(20, -1));
    // Gates together, driven by VIN.
    s.wire(p(12, -4), p(10, -4));
    s.wire(p(10, -4), p(10, 2));
    s.wire(p(10, 2), p(12, 2));
    s.wire(p(6, 2), p(6, -1));
    s.wire(p(6, -1), p(10, -1));
    // VDD rail to the PMOS source and bulk.
    s.wire(p(0, -2), p(0, -8));
    s.wire(p(0, -8), p(16, -8));
    s.wire(p(14, -6), p(14, -8));
    s.wire(p(15, -4), p(16, -4));
    s.wire(p(16, -4), p(16, -8));
    // NMOS bulk to its grounded source.
    s.wire(p(15, 2), p(16, 2));
    s.wire(p(16, 2), p(16, 4));
    s.wire(p(16, 4), p(14, 4));
    s.label(p(4, -8), "vdd");
    s.label(p(8, -1), "in");
    s.label(p(14, -1), "out");
    s
}

/// `examples/cmos_inverter_step.cir`
pub fn cmos_inverter() -> Schematic {
    let common = [
        ("PHI", "0.7"),
        ("TOX", "20n"),
        ("CGSO", "0.3n"),
        ("CGDO", "0.3n"),
    ];
    let pm = [
        ("VTO", "-0.8"),
        ("KP", "50u"),
        ("GAMMA", "0.5"),
        ("LAMBDA", "0.05"),
    ];
    let nm = [
        ("VTO", "0.7"),
        ("KP", "110u"),
        ("GAMMA", "0.4"),
        ("LAMBDA", "0.04"),
    ];
    inverter(Inverter {
        title: "CMOS inverter step response (drawn in the schematic editor)",
        vdd: "5",
        pulse: ["0", "5", "1n", "0.5n", "0.5n", "4n", "10n"],
        pmos: ("20u", "1u", model("pm1", &[&pm[..], &common].concat())),
        nmos: ("10u", "1u", model("nm1", &[&nm[..], &common].concat())),
        load: "50f",
        tran: ("5p", "12n"),
    })
}

/// `examples/bsim3_inverter_step.cir`: the same drawing with the editor's
/// BSIM3 (LEVEL=49) starting models.
pub fn bsim3_inverter() -> Schematic {
    inverter(Inverter {
        title: "BSIM3 CMOS inverter step response (drawn in the schematic editor)",
        vdd: "3.3",
        pulse: ["0", "3.3", "0.5n", "0.1n", "0.1n", "2n", "5n"],
        pmos: ("4u", "0.35u", Model::default_bsim3(true)),
        nmos: ("2u", "0.35u", Model::default_bsim3(false)),
        load: "20f",
        tran: ("2p", "6n"),
    })
}

/// (name, schematic) for every example.
pub fn examples() -> Vec<(&'static str, Schematic)> {
    vec![
        ("rc_step", rc_step()),
        ("rlc_series", rlc_series()),
        ("isrc_rc", isrc_rc()),
        ("lc_tank_uic", lc_tank_uic()),
        ("diode_rectifier", diode_rectifier()),
        ("bjt_switch", bjt_switch()),
        ("cmos_inverter_step", cmos_inverter()),
        ("bsim3_inverter_step", bsim3_inverter()),
    ]
}
