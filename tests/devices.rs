//! Nonlinear devices: closed-form checks, convergence aids and the
//! small-signal linearisation used by AC analysis.

use rspice::analysis::{run, Waveforms};
use rspice::devices::{small_signal, VT};

fn sim(deck: &str) -> Waveforms {
    let c = rspice::netlist::parse(deck).unwrap_or_else(|e| panic!("{}", e));
    run(&c).unwrap_or_else(|e| panic!("{}", e))
}

fn op(deck: &str, sig: &str) -> f64 {
    sim(deck).signal(sig).unwrap()[0]
}

#[test]
fn diode_with_resistor_satisfies_kcl() {
    let w = sim("d\nV1 a 0 5\nR1 a k 1k\nD1 k 0 dm\n.model dm D(IS=1e-14 N=1.5)\n.op\n");
    let vd = w.signal("v(k)").unwrap()[0];
    let i_r = (5.0 - vd) / 1e3;
    let i_d = 1e-14 * ((vd / (1.5 * VT)).exp() - 1.0);
    assert!((i_r - i_d).abs() < 1e-4 * i_r, "{} {}", i_r, i_d);
    assert!((-w.signal("i(v1)").unwrap()[0] - i_r).abs() < 1e-9);
}

#[test]
fn bjt_forward_active_gain() {
    // Base driven by a current source: Ic = BF * Ib with no Early effect.
    let deck = "q\nVCC c 0 5\nIB 0 b 10u\nQ1 c b 0 qn\n.model qn NPN(IS=1e-15 BF=80)\n.op\n";
    let ic = -op(deck, "i(vcc)");
    assert!((ic - 80.0 * 10e-6).abs() < 1e-6 * ic, "{}", ic);
    // And a PNP mirror image.
    let deck = "q\nVEE c 0 -5\nIB b 0 10u\nQ1 c b 0 qp\n.model qp PNP(IS=1e-15 BF=80)\n.op\n";
    let ic = op(deck, "i(vee)");
    assert!((ic - 80.0 * 10e-6).abs() < 1e-6 * ic, "{}", ic);
}

#[test]
fn mosfet_square_law_with_resistor_load() {
    // Saturated NMOS: Id = KP/2 W/L (Vgs - Vt)^2 = 50u/2 * 10 * 1 = 250 uA.
    let deck = "m\nVDD vdd 0 5\nVG g 0 2\nRD vdd d 4k\nM1 d g 0 0 nm W=10u L=1u\n\
                .model nm NMOS(VTO=1 KP=50u)\n.op\n";
    let vd = op(deck, "v(d)");
    assert!((vd - (5.0 - 4e3 * 250e-6)).abs() < 1e-6, "{}", vd);
    // PMOS version with source at the top.
    let deck = "m\nVDD vdd 0 5\nVG g 0 3\nRD d 0 4k\nM1 d g vdd vdd pm W=10u L=1u\n\
                .model pm PMOS(VTO=-1 KP=50u)\n.op\n";
    assert!((op(deck, "v(d)") - 1.0).abs() < 1e-6);
}

#[test]
fn hard_operating_points_converge() {
    // Diode straight across a stiff 100 V source through 1 ohm: plain
    // Newton struggles, the limiting and stepping fallbacks get there.
    let deck = "d\nV1 a 0 100\nR1 a k 1\nD1 k 0 dm\n.model dm D(IS=1e-16)\n.op\n";
    let vd = op(deck, "v(k)");
    let i = 1e-16 * ((vd / VT).exp() - 1.0);
    assert!(((100.0 - vd) - i).abs() < 1e-3 * i);
    // A latch (two cross-coupled inverters) has a solution too.
    let deck = "latch\nVDD vdd 0 5\n\
        MP1 a b vdd vdd pm L=1u W=20u\nMN1 a b 0 0 nm L=1u W=10u\n\
        MP2 b a vdd vdd pm L=1u W=20u\nMN2 b a 0 0 nm L=1u W=10u\n\
        .model nm NMOS(VTO=0.7 KP=110u)\n.model pm PMOS(VTO=-0.8 KP=50u)\n.op\n";
    let w = sim(deck);
    let (a, b) = (w.signal("v(a)").unwrap()[0], w.signal("v(b)").unwrap()[0]);
    assert!((0.0..=5.0).contains(&a) && (0.0..=5.0).contains(&b));
}

#[test]
fn small_signal_matches_finite_differences() {
    // gm of a BJT at its operating point, against two nearby DC solutions.
    let deck = |vb: f64| {
        format!(
            "q\nVCC c 0 5\nVB b 0 {}\nQ1 c b 0 qn\n.model qn NPN(IS=1e-15 BF=100 VAF=50 CJE=1p CJC=0.5p TF=1n)\n.op\n",
            vb
        )
    };
    let ic = |vb: f64| -op(&deck(vb), "i(vcc)");
    let dv = 1e-6;
    let gm_fd = (ic(0.7 + dv) - ic(0.7 - dv)) / (2.0 * dv);

    let c = rspice::netlist::parse(&deck(0.7)).unwrap();
    let (_, x) = rspice::analysis::tran::operating_point(
        &c,
        0.0,
        rspice::circuit::TimeScale {
            tstep: 1.0,
            tstop: 1.0,
        },
        &[],
    )
    .unwrap();
    let ss = small_signal(&c, &x);
    // Terminals c b e: gm is d Ic / d Vb.
    let gm = ss[0].g[0][1];
    assert!((gm - gm_fd).abs() < 1e-4 * gm, "{} {}", gm, gm_fd);
    assert!((gm - ic(0.7) / VT).abs() < 0.02 * gm);
    // Base-emitter capacitance includes the diffusion part TF * gm.
    let cbe = ss[0].c[1][1] - ss[0].c[1][0].abs();
    assert!(cbe > 1e-9 * gm, "{}", cbe);
}

#[test]
fn model_cards_and_instances() {
    // Model defined after use, substrate node, area factor, SPICE2 aliases.
    let c = rspice::netlist::parse(
        "t\nQ1 c b e sub qn 2\nD1 a 0 dm\nM1 d g s b nm L=2u W=4u AD=1p\n\
         .model qn NPN(BF=50 VA=30 XTI=3)\n.model dm D IS=1e-15 RS=10\n\
         .model nm NMOS(LEVEL=1 VTO=0.5)\n",
    )
    .unwrap();
    assert_eq!(c.devices.len(), 3);
    // c b e, the base again (no RB) and the substrate node.
    assert_eq!(c.devices[0].nodes.len(), 5);
    assert_eq!(c.node_names[c.devices[0].nodes[4]], "sub");
    assert!(!c.warnings.iter().any(|w| w.contains("substrate")));
    assert!(!c.warnings.iter().any(|w| w.contains("xti")));
    // RS = 10 / area puts the diode behind an internal node and resistor.
    assert_eq!(c.node_names[c.devices[1].nodes[0]], "d1#internal");
    assert!(
        c.elements
            .iter()
            .any(|e| e.name == "d1#rs"
                && e.kind == rspice::circuit::ElementKind::Resistor { r: 10.0 })
    );

    let bad = [
        ("t\nD1 a 0 nope\n", "not defined"),
        ("t\nD1 a 0 q\n.model q NPN\n", "cannot use model"),
        ("t\nM1 d g s b m\n.model m NMOS(LEVEL=7)\n", "level 7"),
        ("t\nT1 a 0 b 0 TD=1n\n", "z0 must be given"),
        ("t\nT1 a 0 b 0 Z0=50 TD=0\n", "must be positive"),
        ("t\nT1 a 0 b 0 Z0=50 LEN=1\n", "parameter 'len'"),
        (
            "t\nM1 d g s b m DELVTO=1\n.model m NMOS\n",
            "parameter 'delvto'",
        ),
        (
            "t\nM1 d g s b m\n.model m NMOS(LEVEL=8 NQSMOD=1)\n",
            "NQSMOD",
        ),
        (
            "t\nM1 d g s b m L=0.1u\n.model m NMOS(LEVEL=49 LINT=0.1u)\n",
            "effective",
        ),
        (
            "t\nM1 d g s b m M=0\n.model m NMOS(LEVEL=49)\n",
            "M must be positive",
        ),
        ("t\n.model m JFET\n", "not supported"),
        ("t\nM1 d g s b m X=1\n.model m NMOS\n", "parameter 'x'"),
        ("t\nD1 a 0 m\nD1 b 0 m\n.model m D\n", "duplicate"),
    ];
    for (deck, msg) in bad {
        let e = rspice::netlist::parse(deck).unwrap_err();
        assert!(e.message.contains(msg), "{}: {}", deck, e);
    }
}

#[test]
fn transient_uses_device_charge() {
    // A reverse-biased diode as a varactor: with a step on top of a bias,
    // the RC time constant follows the junction capacitance CJO/sqrt(1+V/VJ).
    let deck = "var\nV1 a 0 PULSE(4 5 10n 1p 1p 1 2)\nR1 a k 1k\nD1 0 k dv\n\
                .model dv D(IS=1e-16 CJO=10p VJ=1 M=0.5)\n.tran 0.1n 200n\n";
    let w = sim(deck);
    let v = w.at("v(k)", 200e-9).unwrap();
    assert!((v - 5.0).abs() < 1e-3, "{}", v);
    // Charge conservation: it took the charge difference of the depletion
    // capacitance, about 4.4 pF * 1 V, so after one nominal RC it is well
    // short of the final value.
    let mid = w.at("v(k)", 10e-9 + 4.5e-9).unwrap();
    assert!(mid > 4.4 && mid < 4.8, "{}", mid);
}

#[test]
fn ac_gain_of_common_source_stage() {
    // Small-signal gain -gm * (RD || ro) of a saturated NMOS.
    let deck = "cs\nVDD vdd 0 5\nVG g 0 DC 2 AC 1\nRD vdd d 4k\nM1 d g 0 0 nm W=10u L=1u\n\
                .model nm NMOS(VTO=1 KP=50u LAMBDA=0.01)\n.ac dec 1 1k 1k\n.end\n";
    let c = rspice::netlist::parse(deck).unwrap();
    let r = rspice::analysis::ac::ac(&c).unwrap();
    let k = r.names.iter().position(|n| n == "v(d)").unwrap();
    let gain = r.data[k][0];
    // gm and gds from the simulated operating point.
    let vds = sim(&deck.replace(".ac dec 1 1k 1k", ".op"))
        .signal("v(d)")
        .unwrap()[0];
    let beta = 50e-6 * 10.0;
    let gm = beta * 1.0 * (1.0 + 0.01 * vds);
    let gds = 0.5 * beta * 0.01;
    let expect = -gm / (1.0 / 4e3 + gds);
    assert!(
        (gain.re - expect).abs() < 1e-5 * expect.abs(),
        "{:?} {}",
        gain,
        expect
    );
    assert!(gain.im.abs() < 1e-12);
}

#[test]
fn series_resistances_and_bsim3_instances() {
    // BJT with RB (fourth terminal), RC and RE; BSIM3 with a version string,
    // instance parameters and sheet resistance on drain and source.
    let deck = "t\nVC c 0 5\nVB b 0 0.8\nQ1 c b 0 qn\n\
         .model qn NPN(BF=100 RB=100 RBM=10 RC=2 RE=0.5 XCJC=0.5 CJC=1p)\n\
         VD d 0 1\nVG g 0 1.2\nM1 d g 0 0 nb L=0.5u W=2u NRD=2 NRS=3 M=2 DELVTO=0.1\n\
         .model nb NMOS(LEVEL=49 VERSION=3.3.0 RSH=10 TOX=7n VTH0=0.5)\n.op\n";
    let c = rspice::netlist::parse(deck).unwrap();
    assert!(c.warnings.is_empty(), "{:?}", c.warnings);
    let q = &c.devices[0];
    let names: Vec<&str> = q.nodes.iter().map(|&n| c.node_names[n].as_str()).collect();
    assert_eq!(names, ["q1#collcx", "q1#base", "q1#emitter", "b", "0"]);
    let m = &c.devices[1];
    let names: Vec<&str> = m.nodes.iter().map(|&n| c.node_names[n].as_str()).collect();
    assert_eq!(names, ["m1#drain", "g", "m1#source", "0"]);
    // RSH x NRD shared by the M = 2 parallel devices.
    let r = |name: &str| {
        c.elements
            .iter()
            .find(|e| e.name == name)
            .map(|e| e.kind.clone())
            .unwrap()
    };
    use rspice::circuit::ElementKind::Resistor;
    assert_eq!(r("m1#rd"), Resistor { r: 10.0 });
    assert_eq!(r("m1#rs"), Resistor { r: 15.0 });
    assert_eq!(r("q1#rc"), Resistor { r: 2.0 });

    // Internal nodes are not part of the output, as in ngspice.
    let w = run(&c).unwrap();
    assert!(w.names.iter().all(|n| !n.contains('#')), "{:?}", w.names);
    // The BJT is in forward active and the MOSFET conducts.
    assert!(w.signal("i(vc)").unwrap()[0] < -1e-4);
    assert!(w.signal("i(vd)").unwrap()[0] < -1e-5);
    // A larger DELVTO raises the threshold and lowers the current.
    let id = |delvto: f64| {
        let d = deck.replace("DELVTO=0.1", &format!("DELVTO={}", delvto));
        op(&d, "i(vd)")
    };
    assert!(id(0.2).abs() < id(0.1).abs());
}

/// `M=3` on a BJT is three identical devices in parallel: same operating
/// point, transient, and small-signal and noise behaviour (series
/// resistances, area factors and the substrate junction included).
#[test]
fn bjt_multiplier_is_parallel_devices() {
    let deck = |q: &str, analysis: &str| {
        format!(
            "bjt m\nVCC vcc 0 5\nVSUB s 0 -1\nVIN in 0 DC 1 AC 1 PULSE(0 1.3 1n 1n 1n 10n 30n)\n\
             RB in b 3k\nRC vcc c 500\n{q}\n\
             .model qn NPN(IS=1e-16 BF=90 BR=2 VAF=40 IKF=4m TF=0.2n TR=2n CJE=0.5p CJC=0.3p \
             XCJC=0.5 CJS=0.6p RB=80 RBM=20 RC=10 RE=2 KF=1e-15 ISS=1e-17)\n{analysis}\n.end\n"
        )
    };
    let one = "Q1 c b 0 s qn 1.5 AREAB=2 M=3";
    let three = "Q1 c b 0 s qn 1.5 AREAB=2\nQ2 c b 0 s qn 1.5 AREAB=2\nQ3 c b 0 s qn 1.5 AREAB=2";

    // Newton tolerances tight enough to compare the two closely.
    let opts = ".options reltol=1e-7 abstol=1e-15 vntol=1e-10 trtol=1e4";
    let (a, b) = (
        sim(&deck(one, &format!("{opts}\n.tran 0.1n 30n"))),
        sim(&deck(three, &format!("{opts}\n.tran 0.1n 30n"))),
    );
    for sig in ["v(c)", "v(b)", "i(vcc)", "i(vsub)"] {
        let peak = b
            .signal(sig)
            .unwrap()
            .iter()
            .fold(0.0, |m: f64, v| m.max(v.abs()));
        for (&t, va) in a.time.iter().zip(a.signal(sig).unwrap()) {
            let vb = b.at(sig, t).unwrap();
            assert!((va - vb).abs() < 1e-5 * peak, "{sig} at {t:e}: {va} {vb}");
        }
    }

    let noise = |q: &str| {
        let c = rspice::netlist::parse(&deck(q, &format!("{opts}\n.noise v(c) vin dec 5 10 10g")))
            .unwrap();
        rspice::analysis::noise::noise(&c).unwrap()
    };
    let (a, b) = (noise(one), noise(three));
    for (va, vb) in a
        .onoise
        .iter()
        .zip(&b.onoise)
        .chain(a.inoise.iter().zip(&b.inoise))
    {
        assert!((va - vb).abs() < 1e-5 * vb, "noise: {va} {vb}");
    }

    let bad = rspice::netlist::parse(&deck("Q1 c b 0 qn M=0", ".op"));
    assert!(bad.unwrap_err().to_string().contains("M must be positive"));
}

/// `M=3` on a diode is three diodes in parallel (series resistance,
/// breakdown, transit time and flicker noise included), and `.sens` by its
/// area agrees with re-solving.
#[test]
fn diode_multiplier_is_parallel_devices() {
    let deck = |d: &str, an: &str| {
        format!(
            "d m\nV1 in 0 DC 3 AC 1 PULSE(-9 4 1n 1n 1n 10n 30n)\nR1 in a 300\n{d}\n\
             .model dm D(IS=1e-14 RS=8 CJO=2p TT=1n BV=6 IBV=1m KF=1e-15 AF=1.3)\n\
             .options reltol=1e-7 abstol=1e-15 vntol=1e-10 trtol=1e4\n{an}\n.end\n"
        )
    };
    let one = "D1 a 0 dm 2 M=3";
    let three = "D1 a 0 dm 2\nD2 a 0 dm 2\nD3 a 0 dm 2";
    let (a, b) = (
        sim(&deck(one, ".tran 0.1n 30n")),
        sim(&deck(three, ".tran 0.1n 30n")),
    );
    for (&t, va) in a.time.iter().zip(a.signal("v(a)").unwrap()) {
        let vb = b.at("v(a)", t).unwrap();
        assert!((va - vb).abs() < 1e-4, "{t:e}: {va} {vb}");
    }
    let noise = |d: &str| {
        let c = rspice::netlist::parse(&deck(d, ".noise v(a) v1 dec 5 1 1g")).unwrap();
        rspice::analysis::noise::noise(&c).unwrap().onoise
    };
    for (va, vb) in noise(one).iter().zip(noise(three)) {
        assert!((va - vb).abs() < 1e-6 * vb, "{va} {vb}");
    }
    let c = rspice::netlist::parse(&deck(one, ".sens v(a)")).unwrap();
    let s = rspice::analysis::sens::sens_dc(&c).unwrap();
    let area = |x: f64| op(&deck(&format!("D1 a 0 dm AREA={x} M=3"), ".op"), "v(a)");
    let fd = (area(2.001) - area(1.999)) / 0.002;
    let got = s.signal("d1_area").unwrap()[0];
    assert!((got - fd).abs() < 1e-3 * fd.abs(), "{got} {fd}");
    assert!(rspice::netlist::parse(&deck("D1 a 0 dm M=-1", ".op")).is_err());
}

/// Collector current (through `vc`) of a BJT driven by `vb`, with `ptf`.
fn ptf_deck(ptf: f64, vb: &str, analysis: &str) -> rspice::circuit::Circuit {
    let deck = format!(
        "ptf\nvc c 0 3\nvb b 0 {vb}\nq1 c b 0 qn\n\
         .model qn npn(is=1e-16 bf=100 tf=0.1n ptf={ptf})\n{analysis}\n.end\n"
    );
    let c = rspice::netlist::parse(&deck).unwrap();
    assert!(c.warnings.is_empty(), "{:?}", c.warnings);
    c
}

/// Excess phase turns the transconductance by PTF degrees at
/// `f = 1 / (2 pi TF)`, and leaves its magnitude.
#[test]
fn excess_phase_rotates_gm() {
    let f = 1.0 / (2.0 * std::f64::consts::PI * 0.1e-9);
    let ic = |ptf| {
        let c = ptf_deck(ptf, "0.7 ac 1", &format!(".ac lin 1 {f:e} {f:e}"));
        rspice::analysis::ac::ac(&c)
            .unwrap()
            .signal("i(vc)")
            .unwrap()[0]
    };
    let (plain, late) = (ic(0.0), ic(30.0));
    let phase = |z: rspice::complex::Complex| z.im.atan2(z.re).to_degrees();
    assert!((late.abs() / plain.abs() - 1.0).abs() < 1e-9);
    assert!((phase(plain) - phase(late) - 30.0).abs() < 1e-6);
}

/// In a transient the collector current follows a slow ramp of the base
/// drive late by PTF times TF (the filter's group delay), and settles to
/// the undelayed value.
#[test]
fn excess_phase_delays_the_transient() {
    let run = |ptf| {
        let vb = "pulse(0.70 0.71 1n 10n 1n 100n)";
        let mut c = ptf_deck(ptf, vb, ".tran 5p 20n 0 5p");
        c.options.reltol = 1e-8;
        rspice::analysis::tran::transient(&c).unwrap()
    };
    let (plain, late) = (run(0.0), run(90.0));
    let delay = 90f64.to_radians() * 0.1e-9;
    let at = |w: &rspice::analysis::Waveforms, t: f64| w.at("i(vc)", t).unwrap();
    let swing = at(&plain, 11e-9) - at(&plain, 0.5e-9);
    for t in [4e-9, 6e-9, 9e-9] {
        let err = at(&late, t) - at(&plain, t - delay);
        assert!((err / swing).abs() < 1e-3, "{t:e}: {}", err / swing);
        assert!(((at(&late, t) - at(&plain, t)) / swing).abs() > 5e-3);
    }
    // 9 ns into the flat top.
    let settled = at(&late, 20e-9) / at(&plain, 20e-9);
    assert!((settled - 1.0).abs() < 1e-6, "{settled}");
}

/// `.pz` leaves the delay out, as ngspice does.
#[test]
fn excess_phase_does_not_change_poles() {
    let pz = |ptf: &str| {
        let deck = format!(
            "pz\nvcc vcc 0 5\nvb in 0 0.7 ac 1\nrb in b 1k\nrc vcc c 1k\nq1 c b 0 qn\n\
             .model qn npn(is=1e-16 cje=1p cjc=1p tf=0.1n {ptf})\n\
             .pz in 0 c 0 vol pz\n.end\n"
        );
        rspice::analysis::pz::pz(&rspice::netlist::parse(&deck).unwrap()).unwrap()
    };
    let plain = pz("");
    assert!(!plain.poles.is_empty());
    assert_eq!(plain, pz("ptf=60"));
}
