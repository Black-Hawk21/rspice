//! Temperature dependence shared by the semiconductor models, ported from
//! ngspice's `diotemp.c`, `bjttemp.c` and `mos1temp.c` (Berkeley SPICE3 /
//! ngspice, BSD licence; Thomas L. Quarles and others).
//!
//! Every device is built from its model card at the nominal temperature and
//! re-derived for the simulation temperature (`.temp`, `.options temp`,
//! instance `TEMP`/`DTEMP`) by [`super::DeviceKind::at_temp`].

use super::{BOLTZ, CHARGE};

/// ngspice's reference temperature for the band-gap formulas, 27 C.
pub const REFTEMP: f64 = 300.15;
/// k/q.
pub const KOVERQ: f64 = BOLTZ / CHARGE;
/// 0 C in kelvin.
pub const CELSIUS0: f64 = 273.15;

/// Thermal voltage kT/q at `t` (K).
pub fn vt(t: f64) -> f64 {
    KOVERQ * t
}

/// Silicon band gap (eV) at `t`.
pub fn egfet(t: f64) -> f64 {
    1.16 - 7.02e-4 * t * t / (t + 1108.0)
}

/// ngspice's `pbfact`: the temperature shift of a junction potential.
fn pbfact(t: f64) -> f64 {
    let arg = -egfet(t) / (2.0 * BOLTZ * t) + 1.1150877 / (BOLTZ * (REFTEMP + REFTEMP));
    -2.0 * vt(t) * (1.5 * (t / REFTEMP).ln() + CHARGE * arg)
}

/// Junction built-in potential `pot` and zero-bias capacitance `cap` (with
/// grading coefficient `m`), given at `tnom`, moved to `temp` (ngspice's
/// default `TLEVC=0` equations). Returns `(pot, cap)` at `temp`.
pub fn junction(pot: f64, cap: f64, m: f64, temp: f64, tnom: f64) -> (f64, f64) {
    let fact1 = tnom / REFTEMP;
    let fact2 = temp / REFTEMP;
    let pbo = (pot - pbfact(tnom)) / fact1;
    let gmaold = (pot - pbo) / pbo;
    let cap0 = cap / (1.0 + m * (4e-4 * (tnom - REFTEMP) - gmaold));
    let pot_t = pbfact(temp) + fact2 * pbo;
    let gmanew = (pot_t - pbo) / pbo;
    (pot_t, cap0 * (1.0 + m * (4e-4 * (temp - REFTEMP) - gmanew)))
}

/// Junction potential only (as [`junction`]).
pub fn potential(pot: f64, temp: f64, tnom: f64) -> f64 {
    junction(pot, 0.0, 0.0, temp, tnom).0
}

/// Capacitance scale factor of [`junction`] for a grading coefficient `m`
/// and a junction potential `pot` given at `tnom`.
pub fn cap_factor(pot: f64, m: f64, temp: f64, tnom: f64) -> f64 {
    junction(pot, 1.0, m, temp, tnom).1
}

/// Instance temperature in kelvin: `TEMP=` (Celsius) if given, else the
/// circuit temperature plus `DTEMP=`.
pub fn instance_temp(circuit: f64, temp: Option<f64>, dtemp: f64) -> f64 {
    temp.map_or(circuit + dtemp, |t| t + CELSIUS0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn junction_is_identity_at_tnom() {
        let (p, c) = junction(0.75, 2e-12, 0.4, 310.0, 310.0);
        assert!((p - 0.75).abs() < 1e-12);
        assert!((c - 2e-12).abs() < 1e-24);
    }

    #[test]
    fn junction_potential_falls_with_temperature() {
        let (p, c) = junction(0.8, 1e-12, 0.5, 400.0, REFTEMP);
        assert!(p < 0.8 && c > 1e-12);
    }
}
