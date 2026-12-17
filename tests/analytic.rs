//! Transient results checked against closed-form solutions.

use rspice::analysis::{run, SimError, Waveforms};

fn sim(deck: &str) -> Waveforms {
    let c = rspice::netlist::parse(deck).expect("parse");
    run(&c).expect("simulate")
}

fn max_err(w: &Waveforms, sig: &str, exact: impl Fn(f64) -> f64) -> f64 {
    w.time
        .iter()
        .zip(w.signal(sig).unwrap())
        .map(|(&t, &v)| (v - exact(t)).abs())
        .fold(0.0, f64::max)
}

#[test]
fn resistive_divider() {
    let w = sim("divider\nV1 in 0 10\nR1 in out 3k\nR2 out 0 1k\n.tran 1u 10u\n");
    assert!(max_err(&w, "v(out)", |_| 2.5) < 1e-6);
    // SPICE sign convention: a source delivering power has negative current.
    assert!(max_err(&w, "i(v1)", |_| -10.0 / 4000.0) < 1e-9);
}

#[test]
fn rc_charging() {
    // Step at t = 0 (1 ns rise), tau = 1 ms.
    let w = sim("rc\nV1 in 0 PULSE(0 1 0 1n)\nR1 in out 1k\nC1 out 0 1u\n.tran 10u 5m\n");
    let tau = 1e-3;
    assert!(max_err(&w, "v(out)", |t| 1.0 - (-t / tau).exp()) < 2e-4);
}

#[test]
fn rc_discharge_uic() {
    let w = sim("rc\nR1 a 0 1k\nC1 a 0 1u IC=5\n.tran 10u 5m UIC\n");
    assert!(max_err(&w, "v(a)", |t| 5.0 * (-t / 1e-3).exp()) < 1e-3);
}

#[test]
fn rl_current_rise() {
    let w = sim("rl\nV1 in 0 PULSE(0 1 0 1n)\nR1 in a 10\nL1 a 0 1m\n.tran 1u 500u\n");
    let tau = 1e-4;
    assert!(max_err(&w, "i(l1)", |t| 0.1 * (1.0 - (-t / tau).exp())) < 2e-5);
}

#[test]
fn inductor_is_short_in_operating_point() {
    let w = sim("op\nV1 in 0 2\nR1 in a 4\nL1 a 0 1m\n.tran 1u 10u\n");
    assert!((w.signal("i(l1)").unwrap()[0] - 0.5).abs() < 1e-9);
    assert!(w.signal("v(a)").unwrap()[0].abs() < 1e-9);
}

#[test]
fn lc_oscillator_conserves_energy() {
    // f0 = 1 / (2 pi sqrt(LC)) ~ 5.03 kHz; run ~25 periods.
    let w = sim("lc\nC1 a 0 1u IC=1\nL1 a 0 1m\n.tran 0.5u 5m UIC\n");
    let w0 = 1.0 / (1e-3f64 * 1e-6).sqrt();
    // Trapezoidal integration is energy conserving; only the phase drifts.
    let peak = w
        .signal("v(a)")
        .unwrap()
        .iter()
        .skip(w.time.len() * 9 / 10)
        .fold(0.0f64, |m, v| m.max(v.abs()));
    assert!((peak - 1.0).abs() < 1e-3, "peak {}", peak);
    assert!(max_err(&w, "v(a)", |t| (w0 * t).cos()) < 0.02);
}

#[test]
fn rc_sine_steady_state_gain() {
    // fc = 1.59 kHz, drive at 1 kHz; check amplitude over the last period.
    let w = sim("rc\nV1 in 0 SIN(0 1 1k)\nR1 in out 1k\nC1 out 0 100n\n.tran 1u 10m\n");
    let wrc = 2.0 * std::f64::consts::PI * 1e3 * 1e3 * 100e-9;
    let expected = 1.0 / (1.0 + wrc * wrc).sqrt();
    let out = w.signal("v(out)").unwrap();
    let peak = w
        .time
        .iter()
        .zip(out)
        .filter(|(t, _)| **t >= 9e-3)
        .fold(0.0f64, |m, (_, v)| m.max(v.abs()));
    assert!((peak - expected).abs() < 1e-3, "{} vs {}", peak, expected);
}

#[test]
fn current_source_into_resistor() {
    // 1 mA flowing from node 0 through I1 into node a.
    let w = sim("i\nI1 0 a 1m\nR1 a 0 2k\n.tran 1u 10u\n");
    assert!(max_err(&w, "v(a)", |_| 2.0) < 1e-6);
}

#[test]
fn series_capacitors_floating_midpoint() {
    // The midpoint only touches capacitors; GMIN keeps the DC solve defined.
    let w =
        sim("caps\nV1 in 0 PULSE(0 2 0 1n)\nC1 in mid 1u\nC2 mid 0 1u\nR1 in 0 1k\n.tran 1u 50u\n");
    let mid = w.signal("v(mid)").unwrap();
    assert!((mid[mid.len() - 1] - 1.0).abs() < 1e-6);
}

#[test]
fn ic_directive_sets_operating_point() {
    // Without UIC, .ic pins v(a) during the operating point only.
    let w = sim("ic\nR1 a 0 1k\nC1 a 0 1u\n.ic v(a)=3\n.tran 10u 3m\n");
    assert!((w.signal("v(a)").unwrap()[0] - 3.0).abs() < 1e-6);
    assert!(max_err(&w, "v(a)", |t| 3.0 * (-t / 1e-3).exp()) < 1e-3);
}

#[test]
fn tstart_drops_early_points() {
    let w = sim("t\nV1 a 0 1\nR1 a 0 1\n.tran 1u 100u 50u\n");
    assert!(w.time[0] >= 50e-6 - 1e-12);
    assert!((w.time.last().unwrap() - 100e-6).abs() < 1e-15);
}

#[test]
fn time_points_hit_breakpoints() {
    let w = sim("bp\nV1 a 0 PULSE(0 1 33.3u 7u 7u 20u)\nR1 a 0 1\n.tran 10u 200u\n");
    for bp in [33.3e-6, 40.3e-6, 60.3e-6, 67.3e-6] {
        assert!(
            w.time.iter().any(|&t| (t - bp).abs() < 1e-15),
            "missing breakpoint {}",
            bp
        );
    }
}

#[test]
fn voltage_source_loop_is_singular() {
    let c = rspice::netlist::parse("loop\nV1 a 0 1\nV2 a 0 2\n.tran 1u 10u\n").unwrap();
    assert!(matches!(run(&c), Err(SimError::Singular { .. })));
}

#[test]
fn missing_analysis_is_an_error() {
    let c = rspice::netlist::parse("none\nR1 a 0 1\n").unwrap();
    assert_eq!(run(&c).unwrap_err(), SimError::NoAnalysis);
}

/// Uniform RC line `U`: total resistance and capacitance, the geometric
/// grading, the lump count from FMAX, and the distributed-line response.
#[test]
fn uniform_rc_line() {
    use rspice::circuit::ElementKind;
    let parse = |u: &str, model: &str| {
        rspice::netlist::parse(&format!(
            "u\nV1 in 0 DC 1 AC 1\n{u}\nRl out 0 1k\n.model um urc({model})\n.op\n.end\n"
        ))
    };
    let c = parse(
        "U1 in out 0 um L=20 N=4",
        "K=2 RPERL=50 CPERL=1p RSPERL=1 FMAX=1g",
    )
    .unwrap();
    let (mut r, mut cap) = (Vec::new(), Vec::new());
    for e in &c.elements {
        match e.kind {
            ElementKind::Resistor { r: v } if e.name.contains('#') => r.push((e.name.clone(), v)),
            ElementKind::Capacitor { c: v, .. } => cap.push((e.name.clone(), v)),
            _ => {}
        }
    }
    assert_eq!((r.len(), cap.len()), (8, 7));
    assert!((r.iter().map(|x| x.1).sum::<f64>() - 1000.0).abs() < 1e-9);
    assert!((cap.iter().map(|x| x.1).sum::<f64>() - 20e-12).abs() < 1e-24);
    let get = |n: &str| r.iter().chain(&cap).find(|x| x.0 == n).unwrap().1;
    assert!((get("u1#rlo3") / get("u1#rhi1") - 4.0).abs() < 1e-12);
    assert!((get("u1#clo4") / get("u1#chi1") - 8.0).abs() < 1e-12);

    // Lumps: 3 for a short line, log(...)/log(K) for a long one.
    let lumps = |u: &str, m: &str| {
        let c = parse(u, m).unwrap();
        let n = c.elements.iter();
        n.filter(|e| e.name.starts_with("u1#rlo")).count()
    };
    assert_eq!(lumps("U1 in out 0 um L=1", ""), 3);
    // 2 pi FMAX R C = 1.2566e5; ln(that / 9) / ln 1.5 = 23.5
    assert_eq!(
        lumps("U1 in out 0 um L=100", "FMAX=2g RPERL=1k CPERL=1p"),
        23
    );
    // With ISPERL the capacitors become junction diodes.
    let c = parse("U1 in out 0 um L=1 N=3", "ISPERL=1e-15 CPERL=1p RSPERL=5").unwrap();
    assert_eq!(c.devices.len(), 5);
    assert!(!c.elements.iter().any(|e| e.name.contains("#c")));
    assert!(c.element_index("u1#dlo1#rs").is_some());

    // Open-ended line: v(out)/v(in) = 1 / cosh(sqrt(j w R C)).
    let deck = "u\nV1 in 0 AC 1\nU1 in out 0 um L=100 N=60\nRl out 0 1t\n\
                .model um urc(K=1.05 RPERL=10 CPERL=10f)\n.ac dec 5 1meg 1g\n.end\n";
    let w = rspice::analysis::ac::ac(&rspice::netlist::parse(deck).unwrap()).unwrap();
    let k = w.names.iter().position(|n| n == "v(out)").unwrap();
    for (f, z) in w.freq.iter().zip(&w.data[k]) {
        // sqrt(j x) = a (1 + j); |cosh(a + j a)|^2 = sinh(a)^2 + cos(a)^2
        let a = (std::f64::consts::PI * f * 1e3 * 1e-12).sqrt();
        let exact = 1.0 / (a.sinh().powi(2) + a.cos().powi(2)).sqrt();
        assert!((z.abs() - exact).abs() < 2e-3, "{f:e}: {} {exact}", z.abs());
    }

    for (u, m, what) in [
        ("U1 in out 0 um N=3", "", "L="),
        ("U1 in out 0 um L=1 N=0", "", "N must be at least 1"),
        ("U1 in out 0 um L=1", "K=1", "K must be positive and not 1"),
        ("U1 in out 0 um L=-1", "", "positive resistance"),
        ("U1 in out 0 um L=1 M=2", "", "'m' is not supported"),
    ] {
        let e = parse(u, m).unwrap_err().to_string();
        assert!(e.contains(what), "{e}");
    }
}
