//! Generated test circuits of any size, for solver tests and benchmarks.
//!
//! Each function returns the element lines of a deck (title first, no
//! analysis and no `.end`), so callers append the analyses they want.

use std::fmt::Write;

/// `n`-stage RC ladder driven by a pulse with an AC magnitude of 1: nodes
/// `n0` (the source) to `n{n}` (the far end), 1 kOhm and 1 nF per stage.
pub fn rc_ladder(n: usize) -> String {
    let mut d = format!("RC ladder, {n} stages\nV1 n0 0 PULSE(0 1 0 1n 1n 1u 2u) AC 1\n");
    for k in 1..=n {
        writeln!(d, "R{k} n{} n{k} 1k", k - 1).unwrap();
        writeln!(d, "C{k} n{k} 0 1n").unwrap();
    }
    d
}

/// `rows` by `cols` resistive mesh (a power grid or substrate model) with a
/// capacitor from every node to ground, driven at one corner by a pulse
/// source through 10 Ohm and loaded to ground at the opposite corner.
/// Nodes are `g{r}_{c}`.
pub fn rc_grid(rows: usize, cols: usize) -> String {
    let mut d = format!("RC grid, {rows} x {cols}\nV1 src 0 PULSE(0 1 0 1n 1n 1u 2u) AC 1\n");
    d.push_str("RS src g0_0 10\n");
    let mut k = 0;
    for r in 0..rows {
        for c in 0..cols {
            if c + 1 < cols {
                k += 1;
                writeln!(d, "R{k} g{r}_{c} g{r}_{} 1", c + 1).unwrap();
            }
            if r + 1 < rows {
                k += 1;
                writeln!(d, "R{k} g{r}_{c} g{}_{c} 1", r + 1).unwrap();
            }
            writeln!(d, "C{r}_{c} g{r}_{c} 0 1p").unwrap();
        }
    }
    writeln!(d, "RL g{}_{} 0 100", rows - 1, cols - 1).unwrap();
    d
}

/// Chain of `n` CMOS inverters with wire capacitance, driven by a pulse:
/// a nonlinear circuit whose transient analysis needs several Newton
/// iterations per time step.
pub fn inverter_chain(n: usize) -> String {
    let mut d = format!("CMOS inverter chain, {n} stages\nVDD vdd 0 5\n");
    d.push_str("VIN s0 0 PULSE(0 5 1n 0.5n 0.5n 4n 10n) AC 1\n");
    for k in 1..=n {
        let (i, o) = (k - 1, k);
        writeln!(d, "MP{k} s{o} s{i} vdd vdd pm L=1u W=20u").unwrap();
        writeln!(d, "MN{k} s{o} s{i} 0 0 nm L=1u W=10u").unwrap();
        writeln!(d, "C{k} s{o} 0 20f").unwrap();
    }
    d.push_str(
        ".model nm NMOS(VTO=0.7 KP=110u LAMBDA=0.04 CGSO=0.3n CGDO=0.3n)\n\
         .model pm PMOS(VTO=-0.8 KP=50u LAMBDA=0.05 CGSO=0.3n CGDO=0.3n)\n",
    );
    d
}
