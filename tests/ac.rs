//! `.ac` small-signal analysis against closed-form transfer functions.

use rspice::analysis::{ac::ac, run_all_with, AcFormat, AnalysisKind, SimError};
use rspice::complex::Complex;
use rspice::netlist::parse;
use std::f64::consts::PI;

fn jw(f: f64) -> Complex {
    Complex::new(0.0, 2.0 * PI * f)
}

fn close(a: Complex, b: Complex, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1e-30)
}

#[test]
fn rc_lowpass_matches_transfer_function() {
    let (r, c) = (1e3, 159.155e-9);
    let deck = "rc\nV1 in 0 DC 3 AC 1\nR1 in out 1k\nC1 out 0 159.155n\n.ac dec 20 1 1meg\n";
    let res = ac(&parse(deck).unwrap()).unwrap();
    assert_eq!(res.freq.len(), 121);
    let out = res.signal("v(out)").unwrap();
    let iv = res.signal("i(v1)").unwrap();
    for (j, &f) in res.freq.iter().enumerate() {
        let h = Complex::ONE / (Complex::ONE + jw(f) * (r * c));
        assert!(close(out[j], h, 1e-9), "f = {f}: {} vs {}", out[j], h);
        // Current into the source's + terminal: minus the load current.
        let i = -(Complex::ONE / (Complex::from(r) + Complex::ONE / (jw(f) * c)));
        assert!(close(iv[j], i, 1e-9));
    }
    // Corner frequency 1/(2 pi R C) = 1 kHz is on the grid: -3 dB, -45 deg.
    let k = res
        .freq
        .iter()
        .position(|&f| (f - 1e3).abs() < 1e-6)
        .unwrap();
    assert!((out[k].abs() - 0.5f64.sqrt()).abs() < 1e-5);
    assert!((out[k].arg_deg() + 45.0).abs() < 1e-3);
}

#[test]
fn series_rlc_resonance_and_source_phase() {
    // Output across R2; total R = 60, L = 10m, C = 100n, f0 = 5.033 kHz.
    let deck = "rlc\nV1 in 0 AC 2 30\nR1 in a 10\nL1 a b 10m\nC1 b out 100n\nR2 out 0 50\n\
                .ac lin 101 1k 11k\n";
    let res = ac(&parse(deck).unwrap()).unwrap();
    let src = Complex::from_polar_deg(2.0, 30.0);
    let (l, c) = (10e-3, 100e-9);
    for (j, &f) in res.freq.iter().enumerate() {
        let z = Complex::from(60.0) + jw(f) * l + Complex::ONE / (jw(f) * c);
        let i = src / z;
        assert!(close(res.signal("v(out)").unwrap()[j], i * 50.0, 1e-9));
        assert!(close(res.signal("i(l1)").unwrap()[j], i, 1e-9));
        assert!(close(res.signal("v(in)").unwrap()[j], src, 1e-12));
    }
    // At resonance the reactances cancel: gain 50/60, source phase.
    let f0 = 1.0 / (2.0 * PI * (l * c).sqrt());
    let one = parse(&format!(
        "rlc\nV1 in 0 AC 2 30\nR1 in a 10\nL1 a b 10m\nC1 b out 100n\nR2 out 0 50\n.ac lin 1 {f0} {f0}\n"
    ))
    .unwrap();
    let v = ac(&one).unwrap().signal("v(out)").unwrap()[0];
    assert!((v.abs() - 2.0 * 50.0 / 60.0).abs() < 1e-9);
    assert!((v.arg_deg() - 30.0).abs() < 1e-6);
}

#[test]
fn current_source_into_parallel_rlc() {
    // I1 drives 1 mA at -90 deg into the tank (current enters `tank`).
    let deck = "tank\nI1 0 tank AC 1m -90\nR1 tank 0 10k\nL1 tank 0 1m\nC1 tank 0 10n\n\
                .ac oct 10 1k 1meg\n";
    let res = ac(&parse(deck).unwrap()).unwrap();
    let i = Complex::from_polar_deg(1e-3, -90.0);
    for (j, &f) in res.freq.iter().enumerate() {
        let y = Complex::from(1e-4) + Complex::ONE / (jw(f) * 1e-3) + jw(f) * 10e-9;
        let v = i / y;
        assert!(close(res.signal("v(tank)").unwrap()[j], v, 1e-9));
        let il = v / (jw(f) * 1e-3);
        assert!(close(res.signal("i(l1)").unwrap()[j], il, 1e-9));
    }
}

#[test]
fn sources_without_ac_are_zero() {
    // V2 has no AC part, so it is a short in .ac: a divider from V1 to
    // ground through R1 and R2, whatever V2's DC value. I1 (no AC) is open.
    let deck = "zero\nV1 in 0 DC 5 AC 1\nR1 in mid 1k\nR2 mid x 3k\nV2 x 0 DC 7\nI1 0 mid 1m\n\
                .ac lin 3 1 3\n";
    let res = ac(&parse(deck).unwrap()).unwrap();
    for v in res.signal("v(mid)").unwrap() {
        assert!(close(*v, Complex::from(0.75), 1e-12));
    }
    for v in res.signal("v(x)").unwrap() {
        assert!(v.abs() < 1e-15);
    }
}

#[test]
fn inductor_is_a_short_at_dc_frequency() {
    // LIN sweeps may start at 0 Hz: L is a short there, no singularity.
    let deck = "rl\nV1 in 0 AC 1\nR1 in a 1k\nL1 a 0 1m\n.ac lin 2 0 1meg\n";
    let res = ac(&parse(deck).unwrap()).unwrap();
    assert_eq!(res.freq, [0.0, 1e6]);
    let v = res.signal("v(a)").unwrap();
    assert!(v[0].abs() < 1e-15);
    let h = jw(1e6) * 1e-3 / (Complex::from(1e3) + jw(1e6) * 1e-3);
    assert!(close(v[1], h, 1e-9));
}

#[test]
fn floating_capacitor_node_at_zero_hz_is_singular() {
    let deck = "cap\nI1 0 a AC 1\nC1 a 0 1n\n.ac lin 2 0 1k\n";
    match ac(&parse(deck).unwrap()) {
        Err(SimError::SingularAc { unknown, freq }) => {
            assert_eq!(unknown, "v(a)");
            assert_eq!(freq, 0.0);
        }
        other => panic!("{:?}", other),
    }
}

#[test]
fn csv_formats() {
    let deck = "fmt\nV1 in 0 AC 1 90\nR1 in out 1k\nR2 out 0 1k\n.op\n.ac dec 1 1 10\n";
    let c = parse(deck).unwrap();
    let all = run_all_with(&c, AcFormat::ReIm).unwrap();
    let kinds: Vec<AnalysisKind> = all.iter().map(|r| r.0).collect();
    assert_eq!(kinds, [AnalysisKind::Op, AnalysisKind::Ac]);
    let w = &all[1].1;
    assert_eq!(w.scale, "frequency");
    assert_eq!(w.time.len(), 2);
    assert!((w.time[1] - 10.0).abs() < 1e-12);
    assert_eq!(&w.names[2..4], ["re(v(out))", "im(v(out))"]);
    assert!(w.signal("re(v(out))").unwrap()[0].abs() < 1e-12);
    assert!((w.signal("im(v(out))").unwrap()[0] - 0.5).abs() < 1e-12);

    let w = ac(&c).unwrap().to_waveforms(AcFormat::MagPhase);
    assert!((w.signal("mag(v(out))").unwrap()[1] - 0.5).abs() < 1e-12);
    assert!((w.signal("phase(v(out))").unwrap()[1] - 90.0).abs() < 1e-9);
    let mut csv = Vec::new();
    w.write_csv(&mut csv).unwrap();
    let csv = String::from_utf8(csv).unwrap();
    assert!(csv.starts_with("frequency,mag(v(in)),phase(v(in)),mag(v(out)),phase(v(out))"));
    assert_eq!(csv.lines().count(), 3);
}
