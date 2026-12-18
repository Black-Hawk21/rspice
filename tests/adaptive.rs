//! Adaptive time-step control: accuracy against closed-form results with
//! coarse step limits, step-size behaviour, and `.options`.

use rspice::analysis::tran::{transient_with_stats, TranStats};
use rspice::analysis::Waveforms;

fn sim(deck: &str) -> (Waveforms, TranStats) {
    let c = rspice::netlist::parse(deck).expect("parse");
    transient_with_stats(&c).expect("simulate")
}

fn max_err(w: &Waveforms, sig: &str, exact: impl Fn(f64) -> f64) -> f64 {
    w.time
        .iter()
        .zip(w.signal(sig).unwrap())
        .map(|(&t, &v)| (v - exact(t)).abs())
        .fold(0.0, f64::max)
}

/// RC step response, tau = 1 ms; the pulse falls at 5 ms (1 ns edges).
const RC: &str = "rc\nV1 in 0 PULSE(0 1 0 1n 1n 5m 1)\nR1 in out 1k\nC1 out 0 1u\n";

fn rc_exact(t: f64) -> f64 {
    let tau = 1e-3;
    let fall = 5e-3 + 1e-9;
    if t <= fall {
        1.0 - (-t / tau).exp()
    } else {
        (1.0 - (-fall / tau).exp()) * (-(t - fall) / tau).exp()
    }
}

#[test]
fn rc_with_unlimited_step_is_accurate() {
    // TMAX = TSTOP: only the truncation error limits the step.
    let (w, s) = sim(&format!("{RC}.tran 1m 20m 0 20m\n"));
    let err = max_err(&w, "v(out)", rc_exact);
    println!("{s:?} error {err:e}");
    // ngspice 42 takes the same 85 steps and has the same 1.379e-2 error
    // (TRTOL = 7 trades accuracy for speed); the default TMAX of 0.4 ms
    // gives 2e-4.
    assert!(err < 2e-2, "error {err}");
    assert!(s.accepted < 100, "{s:?}");
}

#[test]
fn tighter_reltol_is_more_accurate() {
    let (w1, s1) = sim(&format!("{RC}.tran 1m 20m 0 20m\n"));
    let (w2, s2) = sim(&format!("{RC}.options reltol=1e-5\n.tran 1m 20m 0 20m\n"));
    let (e1, e2) = (
        max_err(&w1, "v(out)", rc_exact),
        max_err(&w2, "v(out)", rc_exact),
    );
    println!("{s1:?} {e1:e}\n{s2:?} {e2:e}");
    assert!(s2.accepted > s1.accepted * 3 / 2);
    assert!(e2 < e1 / 10.0, "{e1} {e2}");
}

#[test]
fn step_grows_to_tmax_once_settled() {
    let (w, _) = sim(&format!("{RC}.tran 1u 20m 0 0.5m\n"));
    // Long after the falling edge at 5 ms the output has settled and the
    // steps reach TMAX.
    let steps: Vec<f64> = w
        .time
        .windows(2)
        .filter(|p| p[0] > 12e-3 && p[1] < 19e-3)
        .map(|p| p[1] - p[0])
        .collect();
    assert!(!steps.is_empty());
    assert!(
        steps.iter().all(|&h| (h - 0.5e-3).abs() < 1e-12),
        "{steps:?}"
    );
}

#[test]
fn every_breakpoint_is_a_time_point() {
    let (w, _) = sim("pwl\nV1 a 0 PWL(0 0 1.234m 1 2.5m 1 2.5007m -1 7m 0)\nR1 a b 1k\nC1 b 0 1u\n.tran 1m 10m 0 10m\n");
    for bp in [1.234e-3, 2.5e-3, 2.5007e-3, 7e-3, 10e-3] {
        assert!(
            w.time.iter().any(|&t| (t - bp).abs() < 1e-15),
            "no point at {bp}"
        );
    }
    // The source corners are hit exactly, so v(a) at the corners is exact.
    assert!((w.at("v(a)", 2.5007e-3).unwrap() + 1.0).abs() < 1e-9);
}

#[test]
fn order_drops_after_breakpoints_without_ringing() {
    // Trapezoidal integration rings on a step into a capacitor through a
    // tiny resistance unless the first step after the edge is backward Euler.
    let (w, _) =
        sim("ring\nV1 a 0 PULSE(0 1 1m 1n 1n 1 2)\nR1 a b 1\nC1 b 0 1u\n.tran 10u 3m 0 1m\n");
    let i = w.signal("i(v1)").unwrap();
    let low = i.iter().cloned().fold(f64::MAX, f64::min);
    let high = i.iter().cloned().fold(f64::MIN, f64::max);
    // The source current peaks near -1 A and barely overshoots past zero
    // (ngspice 42 gives the same -0.99950 / +1.3e-4).
    assert!(low < -0.99, "{low}");
    assert!(high < 2e-4 * low.abs(), "{high}");
}

#[test]
fn lc_tank_frequency_with_default_tmax() {
    // f0 = 5.033 kHz, ~10 periods. With the default TMAX (TSTEP) the phase
    // stays accurate; the amplitude is conserved by trapezoidal integration.
    let (w, s) = sim("lc\nC1 a 0 1u IC=1\nL1 a 0 1m\n.tran 1u 2m UIC\n");
    let w0 = 1.0 / (1e-3f64 * 1e-6).sqrt();
    let err = max_err(&w, "v(a)", |t| (w0 * t).cos());
    println!("{s:?} error {err:e}");
    assert!(err < 0.02, "{err}");
}

#[test]
fn lc_tank_keeps_amplitude_with_unlimited_step() {
    // With TMAX = TSTOP the truncation error estimate allows ~9 points per
    // period: the phase drifts (as in ngspice), but the amplitude must not
    // decay or grow.
    let (w, _) = sim("lc\nC1 a 0 1u IC=1\nL1 a 0 1m\n.tran 1u 2m 0 2m UIC\n");
    let v = w.signal("v(a)").unwrap();
    let late = &v[v.len() / 2..];
    let peak = late.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    assert!(peak > 0.9 && peak <= 1.0 + 1e-6, "{peak}");
}

#[test]
fn newton_failures_cut_the_step_and_recover() {
    // A MOSFET switch whose drain node only has its own Meyer gate-drain
    // capacitance: at the input edge Newton does not converge in a step of
    // TMAX even with ngspice's 100 iterations, so the step is cut by 8 and
    // the run carries on (ngspice cuts the same step).
    let deck = "sw\n.model n1 nmos(level=1 vto=0.7 kp=50u gamma=0.5 nsub=2e16 tox=20n ld=0.1u)\n\
                VDD vdd 0 3.3\nVIN in 0 PULSE(0 3.3 1n 0.5n 0.5n 5n 12n)\n\
                RD vdd out 20k\nM1 out in 0 0 n1 W=5u L=1u\n";
    let (w_ref, _) = sim(&format!("{deck}.tran 0.02n 12n 0 0.0005n\n"));
    let (w, s) = sim(&format!("{deck}.tran 0.02n 12n 0 0.02n\n"));
    println!("{s:?}");
    assert!(s.rejected_newton > 0, "{s:?}");
    // ITL4 below 100 does not stop Newton earlier, as in ngspice 42.
    let (_, s3) = sim(&format!("{deck}.options itl4=3\n.tran 0.02n 12n 0 0.02n\n"));
    assert_eq!(s3.accepted, s.accepted);
    // Away from the edges (where a step of TMAX cannot follow the output).
    let worst = w
        .time
        .iter()
        .zip(w.signal("v(out)").unwrap())
        .filter(|(&t, _)| !(0.9e-9..2.2e-9).contains(&t) && !(6.4e-9..7.8e-9).contains(&t))
        .map(|(&t, &v)| (v - w_ref.at("v(out)", t).unwrap()).abs())
        .fold(0.0, f64::max);
    assert!(worst < 0.033, "{worst}");
}

#[test]
fn truncation_error_rejects_steps() {
    // A fast RLC ring with TMAX far above its period.
    let (_, s) = sim("rlc\nV1 in 0 PULSE(0 1 1u 10n 10n 1 2)\nR1 in a 10\nL1 a b 1m\nC1 b 0 1u\n.tran 10u 2m 0 1m\n");
    assert!(s.rejected_lte > 0, "{s:?}");
}

#[test]
fn interp_option_reports_the_tstep_grid() {
    let (w, _) = sim(&format!("{RC}.options interp\n.tran 0.5m 8m 1m 20m\n"));
    assert_eq!(w.time.len(), 15);
    for (k, &t) in w.time.iter().enumerate() {
        assert!((t - (1e-3 + 0.5e-3 * k as f64)).abs() < 1e-15, "{t}");
    }
    assert!(max_err(&w, "v(out)", rc_exact) < 2e-2);
}

#[test]
fn tstart_drops_earlier_points() {
    let (w, _) = sim(&format!("{RC}.tran 10u 8m 2m\n"));
    assert!(w.time[0] >= 2e-3 * (1.0 - 1e-12));
    assert!(max_err(&w, "v(out)", rc_exact) < 1e-3);
}

/// RC step response with Gear up to `maxord` and TMAX = TSTOP.
fn gear_rc(maxord: usize, reltol: &str) -> (f64, TranStats) {
    let (w, s) = sim(&format!(
        "{RC}.options method=gear maxord={maxord} reltol={reltol}\n.tran 1m 20m 0 20m\n"
    ));
    (max_err(&w, "v(out)", rc_exact), s)
}

#[test]
fn gear_high_orders_take_fewer_steps_on_smooth_decay() {
    // Gear-2 is what ngspice runs for method=gear; orders 3 to 6 reach the
    // same accuracy in far fewer steps when the waveform is smooth.
    let (e2, s2) = gear_rc(2, "1e-6");
    assert_eq!(s2.max_order, 2);
    for maxord in 3..=6 {
        let (e, s) = gear_rc(maxord, "1e-6");
        println!(
            "maxord {maxord}: {s:?} error {e:e} (gear-2: {} steps, {e2:e})",
            s2.accepted
        );
        assert!(s.max_order > 2, "{s:?}");
        assert!(s.accepted * 2 < s2.accepted, "{s:?}");
        assert!(e < 4.0 * e2, "{e} vs {e2}");
    }
    // At default tolerances too.
    let (e2, s2) = gear_rc(2, "1e-3");
    let (e4, s4) = gear_rc(4, "1e-3");
    assert!(
        s4.accepted < s2.accepted && e4 < e2,
        "{s2:?} {e2} / {s4:?} {e4}"
    );
}

#[test]
fn gear_and_backward_euler_orders() {
    let (_, s1) = gear_rc(1, "1e-3");
    assert_eq!(s1.max_order, 1);
    let c = rspice::netlist::parse(&format!(
        "{RC}.options method=euler maxord=6\n.tran 1m 20m 0 20m\n"
    ))
    .unwrap();
    let (_, s) = transient_with_stats(&c).unwrap();
    assert_eq!(s, s1);
}

#[test]
fn gear_holds_order_two_on_oscillators() {
    // Gear of order 3 and up is not A-stable: on a lossless LC tank with
    // only ~10 points per period it would grow the oscillation without
    // bound. The order control must keep it at 2 there (where Gear damps,
    // as in ngspice), and the result must equal plain Gear-2.
    let deck = |m: usize, tmax: &str| {
        format!(
            "lc\nC1 a 0 1u IC=1\nL1 a 0 1m\nR1 a 0 1meg\n\
             .options method=gear maxord={m}\n.tran 1u 5m 0 {tmax} UIC\n"
        )
    };
    for tmax in ["20u", "5m"] {
        let (w2, s2) = sim(&deck(2, tmax));
        let (w6, s6) = sim(&deck(6, tmax));
        assert_eq!(s6.max_order, 2, "{s6:?}");
        assert_eq!(s2, s6);
        assert_eq!(w2.signal("v(a)"), w6.signal("v(a)"));
        let peak = w6
            .signal("v(a)")
            .unwrap()
            .iter()
            .fold(0.0, |m: f64, x| m.max(x.abs()));
        assert!(peak <= 1.0 + 1e-9, "{peak}");
    }
    // Resolved finely (TMAX = 1/200 period), Gear-2 keeps the amplitude.
    let (w, _) = sim(&deck(6, "1u"));
    let v = w.signal("v(a)").unwrap();
    let late = &v[v.len() * 9 / 10..];
    let peak = late.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    assert!(peak > 0.99, "{peak}");
}

#[test]
fn gear_high_order_on_damped_rlc() {
    // Overdamped series RLC (roots at -1e4 and -1e5 per second): real
    // modes, so high orders are allowed; compare with the closed form.
    // v(c) = 1 - (a2 e^(-a1 t) - a1 e^(-a2 t)) / (a2 - a1).
    let deck = |m: usize| {
        format!(
            "rlc\nV1 in 0 PULSE(0 1 0 1n 1n 1 2)\nR1 in a 110\nL1 a c 1m\nC1 c 0 1u\n\
             .options method=gear maxord={m} reltol=1e-5\n.tran 1u 2m 0 2m\n"
        )
    };
    let exact = |t: f64| {
        let (a1, a2) = (1e4, 1e5);
        1.0 - (a2 * (-a1 * t).exp() - a1 * (-a2 * t).exp()) / (a2 - a1)
    };
    let (w2, s2) = sim(&deck(2));
    let (w5, s5) = sim(&deck(5));
    let (e2, e5) = (max_err(&w2, "v(c)", exact), max_err(&w5, "v(c)", exact));
    println!("{s2:?} {e2:e}\n{s5:?} {e5:e}");
    assert!(s5.max_order > 2, "{s5:?}");
    assert!(s5.accepted < s2.accepted);
    assert!(e5 < 5e-3 && e2 < 5e-3, "{e2} {e5}");
}

#[test]
fn gear_stays_at_second_order_with_devices() {
    // In circuits with devices MAXORD above 2 changes nothing, as in ngspice:
    // diode rectifier, CMOS inverter and BSIM3 inverter with a loose TMAX.
    let rect = "rect\nV1 in 0 SIN(0 5 1k)\nD1 in out dmod\nR1 out 0 1k\nC1 out 0 10u\n\
                .model dmod D(IS=1e-14 CJO=2p TT=5n)\n";
    let inv = "inv\nVDD vdd 0 5\nVIN in 0 PULSE(0 5 1n 0.5n 0.5n 4n 10n)\n\
               MP out in vdd vdd pm L=1u W=20u\nMN out in 0 0 nm L=1u W=10u\nCL out 0 50f\n\
               .model nm NMOS(VTO=0.7 KP=110u LAMBDA=0.04 TOX=20n CGSO=0.3n CGDO=0.3n CJ=0.2m)\n\
               .model pm PMOS(VTO=-0.8 KP=50u LAMBDA=0.05 TOX=20n CGSO=0.3n CGDO=0.3n CJ=0.3m)\n";
    // BSIM3 (charge-based capacitance model) inverter.
    let bsim = "bsim\nVDD vdd 0 DC 3.3\nVIN in 0 PULSE(0 3.3 0.5n 0.1n 0.1n 2n 5n)\n\
                MP out in vdd vdd pbsim3 L=0.35u W=4u\nMN out in 0 0 nbsim3 L=0.35u W=2u\n\
                CL out 0 20f\n\
                .model pbsim3 PMOS(LEVEL=49 VERSION=3.3 TOX=7.6n VTH0=-0.62 U0=130 CGSO=0.28n CGDO=0.28n CJ=1.1m)\n\
                .model nbsim3 NMOS(LEVEL=49 VERSION=3.3 TOX=7.6n VTH0=0.52 U0=420 CGSO=0.25n CGDO=0.25n CJ=0.9m)\n";
    for (deck, tran) in [
        (rect, ".tran 10u 3m 0 0.5m"),
        (inv, ".tran 10p 30n 0 1n"),
        (bsim, ".tran 2p 12n 0 0.5n"),
    ] {
        let gear = |m: usize| sim(&format!("{deck}.options method=gear maxord={m}\n{tran}\n"));
        let ((w2, _), (w6, s6)) = (gear(2), gear(6));
        assert_eq!(s6.max_order, 2, "{s6:?}");
        assert_eq!(w2.time, w6.time);
        assert_eq!(w2.signal("v(out)"), w6.signal("v(out)"));
    }
}

/// `.options trytocompact` drops points from the lossy lines' history where
/// the waveforms are straight, and must not disturb the result by more than
/// its tolerance suggests. (ngspice's test lets slow bends through: there
/// the first deck is off by a third and the second by more than its swing.)
#[test]
fn ltra_compaction_keeps_the_waveform() {
    let mismatched = |opt: &str| {
        format!(
            "ltra\nVin in 0 PULSE(0 1 0.2n 0.5n 0.5n 6n 16n)\nRs in a 25\nO1 a 0 b 0 ll\nRl b 0 200\n\
             .model ll ltra r=12 l=250n c=100p len=0.5 compactrel=2e-3 compactabs=1e-9\n\
             {opt}\n.tran 0.05n 32n\n.end\n"
        )
    };
    let deck = |opt: &str| {
        format!(
            "ltra\nVin in 0 PULSE(0 1 1n 1n 1n 40n 200n)\nRs in a 50\nO1 a 0 b 0 ll\nRl b 0 50\n\
             .model ll ltra r=40 l=250n c=100p len=0.5\n{opt}\n.tran 0.1n 400n\n.end\n"
        )
    };
    let plain = sim(&deck("")).0;
    for (plain, compact, tol) in [
        (
            sim(&mismatched("")).0,
            mismatched(".options trytocompact"),
            1e-3,
        ),
        (plain.clone(), deck(".options trytocompact"), 5e-3),
    ] {
        let (w, s) = sim(&compact);
        let err = max_err(&w, "v(b)", |t| plain.at("v(b)", t).unwrap());
        println!("{err:e} {s:?}");
        assert!(err < tol, "{err}");
    }
    // Off again with `=0`: exactly the plain run.
    let off = sim(&deck(".options trytocompact=0")).0;
    assert_eq!(off.signal("v(b)"), plain.signal("v(b)"));

    // Linear interpolation is used with it, as ngspice warns, unless the
    // model names another one.
    let warned = |d: &str| {
        let c = rspice::netlist::parse(d).unwrap();
        c.warnings
            .iter()
            .any(|w| w.contains("linear interpolation"))
    };
    assert!(warned(&deck(".options trytocompact")));
    assert!(!warned(
        &deck(".options trytocompact").replace("len=0.5", "len=0.5 quadinterp")
    ));
}

/// The LTRA flags FULLCONTROL, HALFCONTROL and TRUNCNR. ngspice 42 has the
/// code but does not register the first two, so the step counts here come
/// from an ngspice 42 built with them added to its parameter table (and
/// with the errors in its RLC convolution fixed, see
/// `ltra_rlc_matches_exact_ac`).
#[test]
fn ltra_error_control_matches_ngspice_code() {
    let steps = |flags: &str, line: &str| {
        let (_, s) = sim(&format!(
            "ltra\n.options reltol=1e-5\nVin in 0 PULSE(0 1 0.1n 1n 1n 5n 20n)\nRs in a 25\n\
             O1 a 0 b 0 ll\nRl b 0 100\n.model ll ltra {flags} {line}\n\
             .tran 0.02n 30n 0 30n\n.end\n"
        ));
        s.accepted + 1
    };
    let rlc = "r=400 l=250n c=100p len=0.5";
    // By itself the control only halves limits that are far from binding.
    assert_eq!(steps("", rlc), 1419);
    assert_eq!(steps("fullcontrol", rlc), 1419);
    assert_eq!(steps("nosteplimit truncdontcut", rlc), 93);
    assert_eq!(steps("nosteplimit truncdontcut fullcontrol", rlc), 93);
    for control in ["fullcontrol", "halfcontrol"] {
        let flags = format!("nosteplimit truncdontcut {control} truncnr");
        assert_eq!(steps(&flags, rlc), 132, "{control}");
    }
    // TRUNCNR needs the control, the last control flag counts, and RC lines
    // are not controlled (ngspice's estimate is always zero for them).
    assert_eq!(steps("nosteplimit truncdontcut truncnr", rlc), 93);
    assert_eq!(
        steps(
            "nosteplimit truncdontcut truncnr fullcontrol nocontrol",
            rlc
        ),
        93
    );
    let rc = "r=400 c=100p len=0.5";
    assert_eq!(steps("fullcontrol truncnr", rc), steps("", rc));
}

/// A settled sine through a lossy line must have the gain and phase of
/// `.ac`, which is exact. ngspice 42 is off by 8e-3 at r=400 here: it
/// integrates h2 over part of the line's delay, and rspice did too.
#[test]
fn ltra_rlc_matches_exact_ac() {
    let f = 300e6;
    for (r, tol) in [(5.0, 4e-4), (100.0, 4e-4), (400.0, 4e-4)] {
        let deck = |src: &str, an: &str| {
            format!(
                "ltra\n.options reltol=1e-4\nVin in 0 {src}\nRs in a 25\nO1 a 0 b 0 ll\nRl b 0 100\n\
                 .model ll ltra r={r} l=250n c=100p len=0.5\n{an}\n.end\n"
            )
        };
        let c = rspice::netlist::parse(&deck("AC 1", ".ac lin 1 300meg 300meg")).unwrap();
        let w = rspice::analysis::ac::ac(&c).unwrap();
        let exact = w.data[w.names.iter().position(|n| n == "v(b)").unwrap()][0];
        // Steps of TD / 25, so points land exactly on others TD later.
        let w = sim(&deck("SIN(0 1 300meg)", ".tran 0.1n 60n 0 0.1n")).0;
        // Fit a sin + b cos over the last 6 periods (least squares).
        let (mut ss, mut sc, mut cc, mut ys, mut yc) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (&t, &v) in w.time.iter().zip(w.signal("v(b)").unwrap()) {
            if t > 40e-9 {
                let (s, c) = (2.0 * std::f64::consts::PI * f * t).sin_cos();
                ss += s * s;
                sc += s * c;
                cc += c * c;
                ys += v * s;
                yc += v * c;
            }
        }
        let det = ss * cc - sc * sc;
        let (a, b) = ((ys * cc - yc * sc) / det, (yc * ss - ys * sc) / det);
        let err = (a - exact.re).hypot(b - exact.im) / exact.abs();
        println!("r={r}: {err:e}");
        assert!(err < tol, "r={r}: {err:e}");
    }
}

/// Coarse steps on a very lossy line stay close to fine ones. They were off
/// by 0.75% with ngspice's two errors: the wrong limit of the h2 integral,
/// and the history cut off at any coefficient that rounds to exactly zero.
#[test]
fn ltra_pulse_converges_with_the_step() {
    let deck = |tran: &str| {
        format!(
            "ltra\nVin in 0 PULSE(0 1 0.1n 1n 1n 5n 20n)\nRs in a 25\nO1 a 0 b 0 ll\nRl b 0 100\n\
             .model ll ltra r=400 l=250n c=100p len=0.5\n{tran}\n.end\n"
        )
    };
    let fine = sim(&deck(".options reltol=1e-5\n.tran 0.02n 30n 0 0.01n")).0;
    let coarse = sim(&deck(".tran 0.02n 30n 0 30n")).0;
    let err = max_err(&coarse, "v(b)", |t| fine.at("v(b)", t).unwrap());
    println!("{err:e}");
    assert!(err < 1e-3, "{err}");
}

/// Lines into nonlinear loads with TMAX beyond the delay, where ngspice 42
/// sets breakpoints on round-off until it stops with "Timestep too small"
/// (clamp) or never ends (two lines). rspice must finish, in a reasonable
/// number of steps, near the waveform at fine steps.
#[test]
fn line_breakpoints_do_not_breed() {
    let head = "lines\n.model d d(is=1e-13 rs=5 cjo=2p tt=2n)\nVDD vdd 0 5\n";
    let clamp = "VIN in 0 PULSE(0 5 50n 20n 20n 200n 500n)\nRS in a 25\n\
                 T1 a 0 b 0 Z0=50 TD=3n\nD1 b vdd d\nD2 0 b d\nCB b 0 3p\n\
                 RO b out 10\nCO out 0 1p\n";
    let mos = "VIN in 0 PULSE(0 5 50n 5n 5n 200n 500n)\nRS in a 25\n\
               .model m nmos(level=1 vto=1 kp=5m tox=20n cgso=3e-10 cgdo=3e-10 cbd=1p cbs=1p)\n\
               T1 a 0 b 0 Z0=50 TD=3n\nM1 out b 0 0 m W=50u L=2u\nRL vdd out 200\n\
               CL out 0 2p\nCB b 0 1p\n";
    for circuit in [clamp, mos] {
        let (fine, _) = sim(&format!("{head}{circuit}.tran 2n 1u 0 0.5n\n"));
        let (w, stats) = sim(&format!("{head}{circuit}.tran 2n 1u 0 20n\n"));
        println!("{stats:?}");
        assert!(stats.accepted < 100_000, "{stats:?}");
        let n = 2000;
        let square = |k: usize| {
            let t = 1e-6 * k as f64 / n as f64;
            (w.at("v(out)", t).unwrap() - fine.at("v(out)", t).unwrap()).powi(2)
        };
        let rms = ((0..=n).map(square).sum::<f64>() / n as f64).sqrt();
        assert!(rms < 0.1, "{rms} V");
    }
}
