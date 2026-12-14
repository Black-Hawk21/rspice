# rspice

A SPICE-style circuit simulator written in Rust. It reads a subset of the
SPICE3 / ngspice netlist format, so the same deck can be run through ngspice to
check results.

## Status

| Feature | State |
| --- | --- |
| Transient analysis (`.tran`) | done: fixed step, trapezoidal with backward-Euler restarts at source breakpoints |
| Operating point (`.op`) | done |
| DC sweep (`.dc`) | done: sweeps V, I or R, optionally nested over a second one |
| Elements | `R`, `C`, `L`, independent `V` and `I` |
| Sources | `DC`, `PULSE`, `SIN`, `EXP`, `PWL` (`AC` spec accepted, ignored) |
| Initial conditions | DC operating point by default; `UIC`, device `IC=`, `.ic V(node)=...` |
| AC / nonlinear devices / `TEMP` sweeps | not yet |

## Usage

```sh
cargo run --release -- examples/rlc_series.cir -o rlc.csv
```

The output is CSV: the scale column, then `v(<node>)` for every node and
`i(<name>)` for every voltage source and inductor. The scale is `time` for
`.tran` and the swept element's name (e.g. `v1`) for `.dc`; `.op` has no scale
column and a single row. A nested `.dc` sweep adds the outer element's value as
the second column, with the inner sweep running fastest as in ngspice. When a
deck has several analyses, `-o out.csv` writes `out-op.csv`, `out-dc.csv` and
`out-tran.csv` (stdout gets one block per analysis after a `# op` style line). Currents follow the SPICE sign convention
(positive into the element's first node), the same as ngspice's `i(v1)`.

## Netlist subset

```
Title line (always the first line)
* comment
V1 in 0 PULSE(0 1 0 1n 1n 5u 10u)   ; inline comment
+ ...                                continuation line
R1 in out 1k
C1 out 0 10n IC=0
L1 out 0 1m IC=0
I1 0 out SIN(0 1m 1k)
.ic v(out)=0
.options method=trap                 (or gear, which is backward Euler here)
.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]
.op
.dc V1 0 5 0.1 [I1 0 1m 0.5m]          (source or resistor, nested optional)
.end
```

Values accept the SPICE suffixes `f p n u m k meg g t mil`, and trailing units
are ignored (`10uF`, `1kohm`). `.control` blocks and `.print`, `.plot`,
`.save`, `.probe` are skipped so ngspice decks run unchanged; other
unsupported directives produce a warning, unsupported elements an error.

## Schematic editor

```sh
cargo run --release -p rspice-gui                     # empty sheet
cargo run --release -p rspice-gui -- crates/schematic/examples/rc_step.rsch
```

Draw with R, C, L, V, I and ground (G), wires (W) and net labels (N); Space
rotates, Del deletes, Ctrl+Z undoes, F5 simulates and plots the result. The
right-hand panel shows the problems found in the drawing and the exact netlist
that is simulated. File > Export netlist writes it as a `.cir` deck, and
`rspice-sch2cir file.rsch` does the same from the command line.

The editor and the simulator are independent: the GUI only edits a schematic
(`crates/schematic`, saved as `.rsch` JSON), and the only thing passed to the
simulator is the netlist text that crate generates. Connection rules: wire
ends and pins at the same grid point connect, a wire end or pin landing on a
wire makes a junction (dot), wires that merely cross do not connect, and labels
with the same name are the same net (`0`/`gnd` is ground).

## Testing

```sh
cargo test --workspace
```

- `tests/analytic.rs` and `tests/dc.rs` check results against closed-form
  solutions.
- `tests/ngspice.rs` runs every deck in `examples/` through rspice and
  `ngspice -b` and requires every signal to agree within 0.5% of its range
  (currently all are within 0.05%; the `.dc`/`.op` decks within 1e-8 V). It is skipped if ngspice is not installed,
  unless `RSPICE_REQUIRE_NGSPICE=1` is set, as CI does.
- `crates/schematic/tests/roundtrip.rs` is the GUI-to-simulator contract: the
  example schematics must produce the decks in `examples/` line for line and
  simulate identically, every source type and value must read back exactly,
  moving or rotating a sheet must not change its netlist, and 300 random
  circuits drawn with random rotations, junctions, crossings and labels must
  keep their topology. `tests/diagnostics.rs` checks that drawing mistakes are
  reported instead of producing a wrong netlist.

## Layout

- `src/netlist.rs` netlist parser, `src/units.rs` number parsing
- `src/circuit.rs` circuit model and source waveforms
- `src/analysis/mna.rs` MNA stamps and companion models
- `src/analysis/tran.rs` transient loop and DC operating point
- `src/analysis/dc.rs` `.op` and `.dc` sweeps (one LU factorisation per sweep
  unless a resistor is swept)
- `src/linalg.rs` dense LU (to be replaced by a sparse solver)
- `crates/schematic` schematic model, `.rsch` format, netlist export,
  `rspice-sch2cir`; no dependency on the simulator
- `crates/gui` the egui schematic editor (`rspice-gui`)

## Workflow

- `main` only ever holds code that builds and passes `cargo fmt --all --check`,
  `cargo clippy --workspace --all-targets -- -D warnings` and
  `cargo test --workspace` (see `.github/workflows/ci.yml`).
- New ideas and experiments live on branches (`feature/...`, `exp/...`) and are
  merged to `main` once they pass.

## Next steps

- Adaptive time step from local truncation error (ngspice-style)
- Sparse LU (the matrix structure is fixed, so symbolic factorisation can be reused)
- Newton-Raphson for nonlinear devices (diode, MOSFET)
- Subcircuits and `.param`
