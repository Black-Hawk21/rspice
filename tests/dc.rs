//! `.op` and `.dc` results checked against hand-calculated solutions.

use rspice::analysis::{run, run_all, AnalysisKind, SimError, Waveforms};

fn sim(deck: &str) -> Waveforms {
    let c = rspice::netlist::parse(deck).expect("parse");
    run(&c).expect("simulate")
}

/// The DC solve puts GMIN (1e-12 S) from every node to ground, so results
/// differ from the ideal circuit by about a part in 1e9.
fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn operating_point_opens_capacitors_and_shorts_inductors() {
    let w = sim(
        "op\nV1 in 0 PULSE(2 5 1m)\nR1 in a 4\nL1 a b 1m\nR2 b 0 4\nC1 b c 1u\nR3 c 0 1k\n.op\n",
    );
    assert_eq!(w.scale, "");
    assert_eq!(w.time.len(), 1);
    // PULSE sources take their t = 0 value (V1) in DC.
    assert!(close(w.signal("v(in)").unwrap()[0], 2.0, 1e-12));
    assert!(close(w.signal("v(a)").unwrap()[0], 1.0, 1e-9));
    assert!(close(w.signal("v(b)").unwrap()[0], 1.0, 1e-9));
    assert!(close(w.signal("v(c)").unwrap()[0], 0.0, 1e-9));
    assert!(close(w.signal("i(l1)").unwrap()[0], 0.25, 1e-9));
    assert!(close(w.signal("i(v1)").unwrap()[0], -0.25, 1e-9));
}

#[test]
fn voltage_sweep_of_divider() {
    let w = sim("div\nV1 in 0 0\nR1 in out 3k\nR2 out 0 1k\n.dc V1 -2 2 0.1\n");
    assert_eq!(w.scale, "v1");
    assert_eq!(w.time.len(), 41);
    assert!(close(w.time[0], -2.0, 1e-15) && close(w.time[40], 2.0, 1e-12));
    for (vin, (out, i)) in w.time.iter().zip(
        w.signal("v(out)")
            .unwrap()
            .iter()
            .zip(w.signal("i(v1)").unwrap()),
    ) {
        assert!(close(*out, vin / 4.0, 1e-9));
        assert!(close(*i, -vin / 4000.0, 1e-11));
    }
}

#[test]
fn downward_sweep() {
    let w = sim("div\nV1 in 0 0\nR1 in 0 1k\n.dc V1 3 0 1\n");
    assert_eq!(w.time, vec![3.0, 2.0, 1.0, 0.0]);
    assert_eq!(w.signal("v(in)").unwrap(), &[3.0, 2.0, 1.0, 0.0]);
}

#[test]
fn current_source_sweep() {
    // I1 drives current from 0 into node a (SPICE: from pos through source to neg).
    let w = sim("isrc\nI1 0 a 0\nR1 a 0 2k\nC1 a 0 1u\n.dc I1 0 5m 1m\n");
    assert_eq!(w.scale, "i1");
    for (i, v) in w.time.iter().zip(w.signal("v(a)").unwrap()) {
        assert!(close(*v, 2000.0 * i, 1e-7));
    }
}

#[test]
fn resistor_sweep() {
    let w = sim("rl\nV1 s 0 10\nRs s out 100\nRL out 0 1k\n.dc RL 100 1k 100\n");
    assert_eq!(w.scale, "rl");
    assert_eq!(w.time.len(), 10);
    for (r, v) in w.time.iter().zip(w.signal("v(out)").unwrap()) {
        assert!(close(*v, 10.0 * r / (100.0 + r), 1e-9));
    }
}

#[test]
fn nested_sweep_uses_superposition() {
    // v(out) = (v1 + v2) / 2 with two equal resistors.
    let w = sim("sum\nV1 a 0 0\nV2 b 0 0\nR1 a out 1k\nR2 b out 1k\n.dc V1 0 3 1 V2 -1 1 1\n");
    assert_eq!(w.scale, "v1");
    assert_eq!(w.names[0], "v2");
    assert_eq!(w.time.len(), 12);
    // The inner sweep (V1) runs fastest.
    assert_eq!(&w.time[..4], &[0.0, 1.0, 2.0, 3.0]);
    assert_eq!(
        &w.signal("v2").unwrap()[..5],
        &[-1.0, -1.0, -1.0, -1.0, 0.0]
    );
    let v2 = w.signal("v2").unwrap();
    for (j, out) in w.signal("v(out)").unwrap().iter().enumerate() {
        assert!(close(*out, (w.time[j] + v2[j]) / 2.0, 1e-8));
    }
}

#[test]
fn sweep_replaces_swept_value_and_keeps_other_sources() {
    let w = sim("t\nV1 a 0 7\nV2 b 0 1\nR1 a out 1k\nR2 b out 1k\n.dc V1 0 2 1\n");
    let out = w.signal("v(out)").unwrap();
    for (o, e) in out.iter().zip([0.5, 1.0, 1.5]) {
        assert!(close(*o, e, 1e-9));
    }
}

#[test]
fn run_all_returns_every_analysis_in_order() {
    let c = rspice::netlist::parse("all\n.tran 1u 10u\n.dc V1 0 1 0.5\nV1 a 0 1\nR1 a 0 1k\n.op\n")
        .unwrap();
    let kinds: Vec<AnalysisKind> = run_all(&c).unwrap().into_iter().map(|r| r.0).collect();
    assert_eq!(
        kinds,
        vec![AnalysisKind::Op, AnalysisKind::Dc, AnalysisKind::Tran]
    );
    // `run` keeps returning the transient result when there is one.
    assert_eq!(run(&c).unwrap().scale, "time");
}

#[test]
fn no_analysis() {
    let c = rspice::netlist::parse("t\nV1 a 0 1\nR1 a 0 1\n").unwrap();
    assert_eq!(run_all(&c).unwrap_err(), SimError::NoAnalysis);
}

#[test]
fn singular_sweep_reports_where() {
    let c = rspice::netlist::parse("t\nV1 a 0 1\nV2 a 0 2\nR1 a 0 1\n.dc V1 0 1 1\n").unwrap();
    match run(&c).unwrap_err() {
        SimError::SingularDc { at, .. } => assert!(at.starts_with("v1 = "), "{}", at),
        e => panic!("unexpected {:?}", e),
    }
}

#[test]
fn csv_layout() {
    let mut buf = Vec::new();
    sim("t\nV1 a 0 1\nR1 a 0 1\n.dc V1 0 1 1\n")
        .write_csv(&mut buf)
        .unwrap();
    let text = String::from_utf8(buf).unwrap();
    assert!(text.starts_with("v1,v(a),i(v1)\n"), "{}", text);
    assert_eq!(text.lines().count(), 3);

    let mut buf = Vec::new();
    sim("t\nV1 a 0 1\nR1 a 0 1\n.op\n")
        .write_csv(&mut buf)
        .unwrap();
    let text = String::from_utf8(buf).unwrap();
    assert!(text.starts_with("v(a),i(v1)\n"), "{}", text);
}
