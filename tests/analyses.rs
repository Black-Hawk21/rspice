//! `.noise`, `.tf` and `.four` against closed-form results.

use rspice::analysis::dc::op;
use rspice::analysis::four::fourier;
use rspice::analysis::noise::noise;
use rspice::analysis::tf::tf;
use rspice::analysis::tran::transient;
use rspice::analysis::{run_all, AnalysisKind};
use rspice::devices::{BOLTZ, CHARGE, TNOM, VT};
use rspice::netlist::parse;
use std::f64::consts::PI;

const KT: f64 = BOLTZ * TNOM;

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

fn tf_values(deck: &str) -> (f64, f64, f64) {
    let w = tf(&parse(deck).unwrap()).unwrap();
    (w.data[0][0], w.data[1][0], w.data[2][0])
}

#[test]
fn rc_lowpass_integrates_to_kt_over_c() {
    let deck = "kT/C\nV1 in 0 AC 1\nR1 in out 1k\nC1 out 0 1n\n\
                .noise v(out) v1 dec 20 1m 1t\n.end\n";
    let n = noise(&parse(deck).unwrap()).unwrap();
    let expected = (KT / 1e-9).sqrt();
    assert!(
        close(n.onoise_total(), expected, 1e-3),
        "{} vs {}",
        n.onoise_total(),
        expected
    );
    // Flat band: the resistor's full 4kTR at the output, and the same
    // referred to the input (unit gain).
    let flat = (4.0 * KT * 1e3).sqrt();
    assert!(close(n.onoise[0], flat, 1e-9));
    assert!(close(n.inoise[0], flat, 1e-9));
    // Without a summary only the two spectra are reported.
    assert_eq!(
        n.to_waveforms().names,
        ["onoise_spectrum", "inoise_spectrum"]
    );
    assert_eq!(n.totals().names, ["onoise_total", "inoise_total"]);
}

#[test]
fn divider_noise_and_summary_columns() {
    let deck = "divider\nV1 in 0 AC 1\nR1 in out 1k\nR2 out 0 3k\n\
                .noise v(out) v1 lin 3 1k 3k 1\n.end\n";
    let n = noise(&parse(deck).unwrap()).unwrap();
    // Each resistor's current noise sees the parallel 750 ohm.
    let r1 = (4.0 * KT / 1e3).sqrt() * 750.0;
    let r2 = (4.0 * KT / 3e3).sqrt() * 750.0;
    let w = n.to_waveforms();
    assert_eq!(
        w.names,
        [
            "onoise_spectrum",
            "inoise_spectrum",
            "onoise_r1",
            "onoise_r1_thermal",
            "onoise_r2",
            "onoise_r2_thermal"
        ]
    );
    assert!(close(w.signal("onoise_r1").unwrap()[1], r1, 1e-9));
    assert!(close(w.signal("onoise_r2_thermal").unwrap()[2], r2, 1e-9));
    let total = (r1 * r1 + r2 * r2).sqrt();
    assert!(close(n.onoise[0], total, 1e-9));
    assert!(close(n.inoise[0], total / 0.75, 1e-9));
    // White noise over 2 kHz of bandwidth.
    assert!(close(n.onoise_total(), total * 2000f64.sqrt(), 1e-9));
    let t = n.totals();
    assert!(close(
        t.signal("onoise_total_r1").unwrap()[0],
        r1 * 2000f64.sqrt(),
        1e-9
    ));
}

#[test]
fn input_noise_uses_the_ac_value_of_the_input_source() {
    let deck = |ac: f64| {
        format!(
            "ac scale\nV1 in 0 AC {}\nR1 in out 1k\nR2 out 0 1k\n.noise v(out) v1 dec 1 1k 10k\n.end\n",
            ac
        )
    };
    let a = noise(&parse(&deck(1.0)).unwrap()).unwrap();
    let b = noise(&parse(&deck(2.0)).unwrap()).unwrap();
    assert!(close(a.onoise[0], b.onoise[0], 1e-12));
    assert!(close(a.inoise[0], 2.0 * b.inoise[0], 1e-12));
}

#[test]
fn diode_shot_and_flicker_noise() {
    // A 1 mA current source into a diode: the shot noise 2qI flows through
    // the diode's own small-signal resistance n VT / I.
    let deck = "diode noise\nI1 0 a DC 1m AC 1\nD1 a 0 dm\n\
                .model dm D(IS=1e-14 N=1.5 KF=1e-13 AF=1.5)\n\
                .noise v(a) i1 lin 2 100 200 1\n.end\n";
    let n = noise(&parse(deck).unwrap()).unwrap();
    // The operating point is only solved to Newton tolerance, hence 1e-4.
    let id = 1e-3;
    let rd = 1.5 * VT / id;
    for (j, f) in [100.0, 200.0].into_iter().enumerate() {
        let s = 2.0 * CHARGE * id + 1e-13 * id.powf(1.5) / f;
        assert!(close(n.onoise[j], s.sqrt() * rd, 1e-4), "{}", n.onoise[j]);
        // Referred to the current source: A/sqrt(Hz), the gain being rd.
        assert!(close(n.inoise[j], s.sqrt(), 1e-4));
    }
    let w = n.to_waveforms();
    assert!(close(
        w.signal("onoise_d1_id").unwrap()[0],
        (2.0 * CHARGE * id).sqrt() * rd,
        1e-4
    ));
}

#[test]
fn mosfet_channel_noise_is_two_thirds_gm() {
    // Saturated NMOS (LAMBDA = 0, so an ideal current source) into a 10k
    // load: the drain noise current 4kT (2/3) gm all flows in the load.
    let deck = "mos noise\nVDD vdd 0 10\nVG g 0 DC 1.5 AC 1\nRD vdd d 10k\n\
                M1 d g 0 0 nm L=2u W=20u\n.model nm NMOS(VTO=0.7 KP=100u)\n\
                .noise v(d) vg dec 1 1k 10k\n.end\n";
    let n = noise(&parse(deck).unwrap()).unwrap();
    let gm = 100e-6 * 10.0 * 0.8;
    let id_noise = 4.0 * KT * 2.0 / 3.0 * gm;
    let rd = 4.0 * KT / 10e3;
    let expected = ((id_noise + rd) * 1e8).sqrt();
    assert!(
        close(n.onoise[0], expected, 1e-6),
        "{} vs {}",
        n.onoise[0],
        expected
    );
    // Gain is -gm RD.
    assert!(close(n.inoise[0], expected / (gm * 1e4), 1e-6));
}

#[test]
fn tf_of_resistive_networks() {
    let (gain, zin, zout) = tf_values(
        "tf\nV1 in 0 DC 1\nR1 in out 1k\nR2 out 0 3k\nR3 out x 500\nVx x 0 0\n.tf v(out) v1\n.end\n",
    );
    assert!(close(gain, 0.3, 1e-12));
    assert!(close(zin, 1000.0 + 3000.0 * 500.0 / 3500.0, 1e-12));
    assert!(close(zout, 300.0, 1e-12));

    // Current in, current out: current divider, and the ammeter sees R3 in
    // series with R2 (the current source is open).
    let (gain, zin, zout) = tf_values(
        "tf\nI1 0 in DC 1m\nR1 in out 1k\nR2 out 0 3k\nR3 out x 500\nVx x 0 0\n.tf i(vx) i1\n.end\n",
    );
    assert!(close(gain, 3000.0 / 3500.0, 1e-12));
    assert!(close(zin, 1000.0 + 3000.0 * 500.0 / 3500.0, 1e-12));
    assert!(close(zout, 3500.0, 1e-12));

    // Output current through the input source itself.
    let (gain, zin, zout) = tf_values("tf\nV1 in 0 DC 1\nR1 in 0 2k\n.tf i(v1) v1\n.end\n");
    assert!(close(gain, -1.0 / 2000.0, 1e-12));
    assert!(close(zin, 2000.0, 1e-12));
    assert_eq!(zin, zout);

    // An open input reports 1e20, as ngspice.
    let (_, zin, _) =
        tf_values("tf\nV1 in 0 DC 1\nC1 in out 1u\nR1 out 0 1k\n.tf v(out) v1\n.end\n");
    assert_eq!(zin, 1e20);
}

/// `.tf` of a nonlinear stage agrees with finite differences of `.op`.
#[test]
fn tf_matches_finite_differences_of_the_operating_point() {
    let stage = |vin: f64, iout: f64| {
        format!(
            "ce\nVCC vcc 0 12\nVIN in 0 DC {vin}\nRS in b 1k\nRC vcc c 4.7k\nRE e 0 1k\n\
             IOUT 0 c DC {iout}\nQ1 c b e qn\n.model qn NPN(IS=1e-15 BF=150 VAF=80)\n\
             .tf v(c) vin\n.op\n.end\n"
        )
    };
    let solve = |vin: f64, iout: f64| {
        let w = op(&parse(&stage(vin, iout)).unwrap()).unwrap();
        (w.signal("v(c)").unwrap()[0], w.signal("i(vin)").unwrap()[0])
    };
    let (gain, zin, zout) = tf_values(&stage(1.6, 0.0));
    let (dv, di) = (1e-4, 1e-7);
    let (vp, ip) = solve(1.6 + dv, 0.0);
    let (vm, im) = solve(1.6 - dv, 0.0);
    assert!(close(gain, (vp - vm) / (2.0 * dv), 1e-5), "gain {gain}");
    assert!(close(zin, -2.0 * dv / (ip - im), 1e-5), "zin {zin}");
    let (vp, _) = solve(1.6, di);
    let (vm, _) = solve(1.6, -di);
    assert!(close(zout, (vp - vm) / (2.0 * di), 1e-5), "zout {zout}");
}

#[test]
fn fourier_of_a_filtered_sine() {
    // 1 kHz sine through an RC low-pass with its corner at 1 kHz: the
    // steady state is |H| = 1/sqrt(2) at -45 degrees, with no harmonics.
    let deck = "four rc\nV1 in 0 SIN(0.5 1 1k)\nR1 in out 1k\nC1 out 0 159.1549431n\n\
                .tran 0.5u 10m\n.four 1k v(out) v(in) v(in,out)\n.end\n";
    let c = parse(deck).unwrap();
    let r = fourier(&transient(&c).unwrap(), &c.four).unwrap();
    assert_eq!(r.len(), 3);
    let out = &r[0];
    assert_eq!(out.signal, "v(out)");
    assert!((out.mag[0] - 0.5).abs() < 1e-3, "dc {}", out.mag[0]);
    assert!(close(out.mag[1], 0.5f64.sqrt(), 1e-3), "mag {}", out.mag[1]);
    assert!((out.phase[1] + 45.0).abs() < 0.1, "phase {}", out.phase[1]);
    assert!(out.thd < 0.1, "thd {}", out.thd);
    // The source itself: exact amplitude and zero phase.
    assert!(close(r[1].mag[1], 1.0, 1e-5));
    assert!(r[1].phase[1].abs() < 1e-3);
    // Across the resistor: +45 degrees.
    assert!((r[2].phase[1] - 45.0).abs() < 0.1);
}

#[test]
fn fourier_of_a_square_wave() {
    // Odd harmonics 4/(pi k) of a +-1 square wave (fast edges).
    let deck = "square\nV1 a 0 PULSE(-1 1 0 1n 1n 0.5m 1m)\nR1 a 0 1k\n\
                .tran 1u 2m\n.four 1k v(a)\n.end\n";
    let c = parse(deck).unwrap();
    let r = &fourier(&transient(&c).unwrap(), &c.four).unwrap()[0];
    for k in [1usize, 3, 5] {
        assert!(
            close(r.mag[k], 4.0 / (PI * k as f64), 2e-2),
            "harmonic {k}: {}",
            r.mag[k]
        );
    }
    assert!(r.mag[2] < 1e-2 && r.mag[4] < 1e-2);
}

#[test]
fn run_all_reports_new_analyses_in_order() {
    let deck = "all\nV1 in 0 SIN(0 1 1k) AC 1\nR1 in out 1k\nC1 out 0 100n\n\
                .tf v(out) v1\n.noise v(out) v1 dec 5 10 100k\n.tran 10u 2m\n.four 1k v(out)\n.end\n";
    let kinds: Vec<AnalysisKind> = run_all(&parse(deck).unwrap())
        .unwrap()
        .into_iter()
        .map(|r| r.0)
        .collect();
    assert_eq!(
        kinds,
        [
            AnalysisKind::Tf,
            AnalysisKind::Noise,
            AnalysisKind::NoiseTotal,
            AnalysisKind::Tran,
            AnalysisKind::Four,
            AnalysisKind::FourThd
        ]
    );
    let names: Vec<&str> = kinds.iter().map(|k| k.name()).collect();
    assert_eq!(
        names,
        ["tf", "noise", "noise-total", "tran", "four", "four-thd"]
    );
}

#[test]
fn parser_checks_new_directives() {
    let base = "t\nV1 in 0 DC 1\nI1 0 in DC 1m\nR1 in out 1k\nR2 out 0 1k\n";
    let err = |d: &str| parse(&format!("{base}{d}\n.end\n")).unwrap_err().message;
    assert!(err(".noise v(out) v1 dec 10 1 1k").contains("no AC value"));
    assert!(err(".noise v(nowhere) v1 dec 10 1 1k").contains("not found"));
    assert!(err(".noise v(out) r1 dec 10 1 1k").contains("V or I source"));
    assert!(err(".noise v(out) v1 dec 10 0 1k").contains("positive start frequency"));
    assert!(err(".noise out v1 dec 10 1 1k").contains(".noise expects"));
    assert!(err(".tf v(out) vmissing").contains("not found"));
    assert!(err(".tf i(r1) v1").contains("voltage source"));
    assert!(err(".tf v(out)").contains(".tf expects"));
    assert!(err(".four 0 v(out)").contains("positive"));
    assert!(err(".four 1k").contains(".four expects"));

    let c = parse(&format!("{base}.four 1k v(out)\n.op\n.end\n")).unwrap();
    assert!(c.four.is_empty());
    assert!(c.warnings.iter().any(|w| w.contains(".four needs a .tran")));

    let c = parse(&format!(
        "{base}.tran 1u 1m\n.four 1k v(out) v(in,out) i(v1) v(out)\n.end\n"
    ))
    .unwrap();
    let names: Vec<String> = c.four[0].outputs.iter().map(|o| o.name()).collect();
    assert_eq!(names, ["v(out)", "v(in,out)", "i(v1)", "v(out)"]);

    let c = parse(
        &format!("{base}.noise v(out,in) i1 oct 3 1 1k 4\n.end\n")
            .replace("I1 0 in DC 1m", "I1 0 in DC 1m AC 1"),
    )
    .unwrap();
    let n = c.noise.unwrap();
    assert_eq!(
        (n.output.as_str(), n.reference.as_deref()),
        ("out", Some("in"))
    );
    assert_eq!(n.points_per_summary, Some(4));
}

/// `.sens ... ac`: each sensitivity equals the change of the `.ac`
/// solution when that element is perturbed (central differences).
#[test]
fn ac_sensitivity_matches_finite_differences() {
    use rspice::circuit::ElementKind;
    let deck = "t\nV1 in 0 DC 0 AC 1\nR1 in a 50\nL1 a out 10u\nC1 out 0 1n\nR2 out 0 1k\n\
                .sens v(out) ac dec 3 100k 10meg\n.ac dec 3 100k 10meg\n.end\n";
    let c = rspice::netlist::parse(deck).unwrap();
    let s = rspice::analysis::sens::sens_ac(&c).unwrap();
    for name in ["r1", "r2", "c1", "l1", "v1_acmag"] {
        let col = s.signal(name).unwrap();
        let k = c.element_index(name.trim_end_matches("_acmag")).unwrap();
        let shifted = |f: f64| {
            let mut c2 = c.clone();
            let v = match &mut c2.elements[k].kind {
                ElementKind::Resistor { r } => r,
                ElementKind::Capacitor { c, .. } => c,
                ElementKind::Inductor { l, .. } => l,
                ElementKind::VoltageSource { ac, .. } => &mut ac.as_mut().unwrap().mag,
                _ => unreachable!(),
            };
            let h = *v * 1e-4;
            *v += f * h;
            (rspice::analysis::ac::ac(&c2).unwrap(), h)
        };
        let ((up, h), (down, _)) = (shifted(1.0), shifted(-1.0));
        let (up, down) = (up.signal("v(out)").unwrap(), down.signal("v(out)").unwrap());
        for j in 0..col.len() {
            let fd = (up[j] - down[j]) * rspice::complex::Complex::from(0.5 / h);
            let err = (col[j] - fd).abs() / fd.abs().max(1e-30);
            assert!(
                err < 1e-4,
                "{} at point {}: {:?} vs {:?}",
                name,
                j,
                col[j],
                fd
            );
        }
    }
}
