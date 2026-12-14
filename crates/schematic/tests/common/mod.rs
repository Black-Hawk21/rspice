//! Schematics shared by the tests. Each one redraws a deck from the
//! simulator's `examples/` directory and is also saved as
//! `crates/schematic/examples/<name>.rsch` for the editor.

#![allow(dead_code)]

use rspice_schematic::{Device, Pt, Schematic, Source};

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

/// (name, schematic) for every example.
pub fn examples() -> Vec<(&'static str, Schematic)> {
    vec![
        ("rc_step", rc_step()),
        ("rlc_series", rlc_series()),
        ("isrc_rc", isrc_rc()),
        ("lc_tank_uic", lc_tank_uic()),
    ]
}
