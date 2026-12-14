//! Mistakes in a drawing are reported, never silently turned into a wrong netlist.

mod common;

use common::*;
use rspice_schematic::{export, Device, Schematic, Severity, Source, Subject};

fn messages(s: &Schematic, sev: Severity) -> Vec<String> {
    export(s)
        .diagnostics
        .into_iter()
        .filter(|d| d.severity == sev)
        .map(|d| d.message)
        .collect()
}

fn has(list: &[String], needle: &str) -> bool {
    list.iter().any(|m| m.contains(needle))
}

/// R1 and R2 in parallel from "a" to ground, valid on its own.
fn base() -> Schematic {
    let mut s = Schematic::default();
    s.add(r("1k"), p(0, 0), 0);
    s.add(r("1k"), p(4, 0), 0);
    s.add(Device::Ground, p(0, 2), 0);
    s.wire(p(0, -2), p(4, -2));
    s.wire(p(0, 2), p(4, 2));
    s.label(p(0, -2), "a");
    s
}

#[test]
fn base_is_clean() {
    let out = export(&base());
    assert!(out.diagnostics.is_empty(), "{:?}", out.diagnostics);
    assert!(out.netlist.is_some());
}

#[test]
fn empty_and_ungrounded() {
    let e = messages(&Schematic::default(), Severity::Error);
    assert!(has(&e, "no components"), "{:?}", e);

    let mut s = base();
    s.components.remove(2);
    let out = export(&s);
    assert!(out.netlist.is_none());
    assert!(has(&messages(&s, Severity::Error), "ground"));
}

#[test]
fn crossing_wires_do_not_connect() {
    let mut s = base();
    // R3 from "b" (left end of a horizontal wire) to ground. The horizontal
    // wire crosses a vertical wire from "a" without a junction.
    s.add(r("1k"), p(10, 0), 0);
    s.add(Device::Ground, p(10, 2), 0);
    s.wire(p(0, -2), p(0, -10));
    s.wire(p(10, -2), p(10, -6));
    s.wire(p(10, -6), p(-4, -6)); // crosses x = 0 at (0, -6)
    let out = export(&s);
    let text = out.netlist.unwrap();
    assert!(text.contains("R1 a 0"), "{}", text);
    assert!(text.contains("R3 n1 0"), "{}", text);
    assert!(!out.connectivity.junctions.contains(&p(0, -6)));

    // Ending a wire on the crossing point makes a T: now they connect.
    s.wire(p(0, -6), p(-4, -6));
    let out = export(&s);
    assert!(out.netlist.unwrap().contains("R3 a 0"));
    assert!(out.connectivity.junctions.contains(&p(0, -6)));
}

#[test]
fn names_are_checked() {
    let mut s = base();
    s.add(r("1k"), p(0, -4), 0);
    s.components[3].name = "r1".into();
    assert!(has(&messages(&s, Severity::Error), "already used"));
    s.components[3].name = "C2".into();
    assert!(has(&messages(&s, Severity::Error), "starting with 'R'"));
    s.components[3].name = "R 2".into();
    assert!(has(&messages(&s, Severity::Error), "only contain"));
    s.components[3].name = "Rload".into();
    assert!(messages(&s, Severity::Error).is_empty());
}

#[test]
fn values_are_checked() {
    let mut s = base();
    s.components[0].device = r("");
    assert!(has(&messages(&s, Severity::Error), "resistance is empty"));
    s.components[0].device = r("1 k");
    assert!(has(&messages(&s, Severity::Error), "not a number"));
    s.components[0].device = r("0");
    assert!(has(&messages(&s, Severity::Error), "must not be zero"));
    s.components[0].name = "C1".into();
    s.components[0].device = c("1u", "x");
    assert!(has(&messages(&s, Severity::Error), "initial condition"));
    s.tran.tstop = "-1".into();
    s.components[0].name = "R1".into();
    s.components[0].device = r("1");
    assert!(has(&messages(&s, Severity::Error), "positive"));
}

#[test]
fn source_parameter_gaps_are_errors() {
    let mut s = base();
    s.components[0].name = "V1".into();
    s.components[0].device = Device::Vsource {
        source: pulse(["0", "1", "", "1n", "", "", ""]),
    };
    let e = messages(&s, Severity::Error);
    assert!(has(&e, "PULSE TD is empty"), "{:?}", e);
    s.components[0].device = Device::Vsource {
        source: Source::Pwl {
            points: vec![("1m".into(), "0".into()), ("0".into(), "1".into())],
        },
    };
    assert!(has(&messages(&s, Severity::Error), "must not decrease"));
}

#[test]
fn floating_and_shorted_parts_warn() {
    let mut s = base();
    s.add(c("1u", ""), p(10, 0), 0);
    s.wire(p(0, -2), p(10, -2));
    let w = messages(&s, Severity::Warning);
    assert!(has(&w, "pin 2 of C1 is not connected"), "{:?}", w);

    s.wire(p(10, -2), p(10, 2));
    let w = messages(&s, Severity::Warning);
    assert!(has(&w, "C1 is shorted"), "{:?}", w);
    // Warnings still produce a netlist.
    assert!(export(&s).netlist.is_some());
}

#[test]
fn label_problems() {
    let mut s = base();
    s.label(p(30, 30), "lonely");
    assert!(has(&messages(&s, Severity::Warning), "not attached"));

    let mut s = base();
    s.label(p(0, -2), "b");
    let out = export(&s);
    assert!(has(
        &messages(&s, Severity::Warning),
        "connected to each other"
    ));
    assert!(out.netlist.unwrap().contains("R1 a 0"));

    let mut s = base();
    s.label(p(0, 2), "out");
    assert!(has(&messages(&s, Severity::Warning), "ground net"));

    let mut s = base();
    s.labels[0].name = "a b".into();
    assert!(has(&messages(&s, Severity::Error), "may only contain"));
}

#[test]
fn auto_names_avoid_labels() {
    let mut s = base();
    s.labels[0].name = "n1".into();
    s.add(r("1k"), p(0, -4), 0); // R3 from a new net down to n1
    let text = export(&s).netlist.unwrap();
    assert!(text.contains("R3 n2 n1"), "{}", text);
}

#[test]
fn diagnostics_point_at_the_culprit() {
    let mut s = base();
    s.add(r("bad"), p(10, 0), 0);
    let out = export(&s);
    assert!(out
        .diagnostics
        .iter()
        .any(|d| d.subject == Subject::Component(3) && d.severity == Severity::Error));
}

#[test]
fn transistor_models_and_pins() {
    let mut s = base();
    let q = s.add(Device::default_for('q').unwrap(), p(20, 0), 0);
    let w = messages(&s, Severity::Warning);
    assert!(has(&w, "pin base of Q1 is not connected"), "{:?}", w);

    // Two parts naming one model must agree on it.
    let q2 = s.add(Device::default_for('q').unwrap(), p(30, 0), 0);
    assert!(
        export(&s)
            .netlist
            .unwrap()
            .matches(".model qnpn NPN")
            .count()
            == 1
    );
    if let Some(m) = s.components[q2].device.model_mut() {
        m.params[1].1 = "50".into();
    }
    assert!(has(
        &messages(&s, Severity::Error),
        "different type or parameters"
    ));
    s.components[q2].device.model_mut().unwrap().name = "qslow".into();
    assert!(messages(&s, Severity::Error).is_empty());

    // Bad model names, parameter names and values, MOSFET geometry.
    s.components[q].device.model_mut().unwrap().name = "q npn".into();
    assert!(has(&messages(&s, Severity::Error), "model name"));
    s.components[q].device.model_mut().unwrap().name = "qnpn".into();
    s.components[q]
        .device
        .model_mut()
        .unwrap()
        .params
        .push(("B F".into(), "1".into()));
    assert!(has(&messages(&s, Severity::Error), "parameter name"));
    s.components[q].device.model_mut().unwrap().params.pop();
    s.components[q]
        .device
        .model_mut()
        .unwrap()
        .params
        .push(("bf".into(), "2".into()));
    assert!(has(&messages(&s, Severity::Error), "given twice"));
    s.components[q].device.model_mut().unwrap().params.pop();

    let m = s.add(Device::default_for('n').unwrap(), p(40, 0), 0);
    if let Device::Mosfet { l, .. } = &mut s.components[m].device {
        *l = "0".into();
    }
    assert!(has(&messages(&s, Severity::Error), "L must be positive"));
}

#[test]
fn transient_settings_are_checked() {
    use rspice_schematic::IntegrationMethod;
    let mut s = base();
    s.tran.tmax = "fast".into();
    assert!(has(
        &messages(&s, Severity::Error),
        "max step 'fast' is not a number"
    ));
    s.tran.tmax = "-1u".into();
    assert!(has(
        &messages(&s, Severity::Error),
        "max step must be positive"
    ));
    s.tran.tmax = "1u".into();
    s.tran.reltol = "0".into();
    assert!(has(
        &messages(&s, Severity::Error),
        "relative tolerance must be positive"
    ));
    s.tran.reltol = "1e-4".into();
    s.tran.method = IntegrationMethod::Gear;
    s.tran.maxord = 7;
    assert!(has(
        &messages(&s, Severity::Error),
        "Gear order 7 must be 1 to 6"
    ));
    s.tran.maxord = 3;
    assert!(messages(&s, Severity::Error).is_empty());
}
