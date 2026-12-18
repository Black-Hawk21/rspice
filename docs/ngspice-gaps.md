# rspice vs ngspice 42: status and what is missing

## Fixes still to do (as of 19 Dec 2026)

Collected from every round below; the history after this list is kept as
written. Ordered roughly from least to most work.

**Missing features**
1. MESFET `Z` (Statz) and the other row-20 devices: HFET, HiSIM, BSIM-SOI,
   HICUM.
2. Self-heating: VDMOS (`RTHJC`, `RTHCA`, `CTHJ`, thermal nodes `tj`, `tc`,
   `THERMAL` flag) and VBIC (`RTH`, `CTH`, `vbic_4T_et_cf_fj`); both now run
   isothermally with a warning.
3. BSIM3 `NQSMOD=1` and `ACM>0`.
4. BSIM4 (row 16, ~23000 lines in ngspice).
5. `.step`-like parameter sweeps (row 26), `.sp` and `.pss` (row 27);
   `.control` scripting, XSPICE, CIDER (row 28, out of scope for now).

**Known differences from ngspice still open** (details under "Known model
gaps" at the end)
- Coarse steps after a whole pulse: where the last corner of a pulse comes
  out one unit in the last place early or late, ngspice takes a different
  step from there, and so may rspice (about 4% of random decks; not fixable,
  see the next section).
- `T` lines where a wave settles: ngspice sets breakpoints on round-off, and
  its time points then depend on the last digit (not fixable, see the next
  section).
- LTRA `trytocompact`: rspice's own test for droppable points (ngspice's
  lets errors grow without limit); error on lossy RLC lines still grows
  slowly with run length (1% of the swing after 1.5 us at default
  COMPACTREL). COMPACTABS is in V and A, not ngspice's V*s.

**Intentional differences** (rspice is right where ngspice 42 has a bug, or
does more): `.sens` of diode RS, MOSFET IS, levels 2/3/6/9, BSIM3 and VBIC; AC `.sens`;
VBIC Qbcx stamp (QCO with GAMM); `.disto` 2f1-f2 of MOS levels 1-3; `.disto`
includes devices ngspice treats as linear (BSIM3, VBIC, MOS6); LTRA RLC
convolution (two errors fixed); diode RS noise (ngspice scales by AREA
twice); `.sens` with `U` lines.

## Transmission lines into nonlinear loads (19 Dec 2026)

This was worse than the <0.5% listed: on random decks with diode, MOSFET and
BJT loads the time points mostly differed from ngspice's, and some decks never
finished. Now switching edges into such loads (clamp diodes, MOSFET, BJT; TMAX
up to 2 ns, both methods) take ngspice 42's time points exactly and agree
within 1 mV, also through lossless `O` lines. (Lossy ones still differ by the
convolution errors of ngspice that rspice does not have.) Causes:

- `T` and `O` lines take their waves, in the delay table as well as in the
  tests for bends (`tratrunc.c`, `traacct.c`, and the same in `ltra`), from
  the last evaluated iterate (`CKTrhsOld`), not from the solution.
- ngspice creates the port currents of lines as voltages (`CKTmkVolt` in
  `trasetup.c`, `ltraset.c`), so Newton tests them against VNTOL instead of
  ABSTOL.

**Breakpoints that breed.** A line sets a breakpoint wherever the slope of a
wave changes sign by more than 1 V/s. On a settled line that is every other
point, on round-off alone; each breakpoint brings a dozen short steps, which do
the same one delay later. With TMAX beyond the delay this can grow without
limit. ngspice 42 then takes up to 750000 points, never ends, or stops with
"Timestep too small" (about a quarter of the random decks at TMAX = 20 ns).
rspice keeps ngspice's rule while fewer than 1000 breakpoints per line are
pending (runs that ngspice finishes normally stay under 100) and after that
keeps them at least TD/50, or TSTOP/20000, apart. Also, at steps of 1e-17 s a
supply current cannot settle to ABSTOL, as the capacitor currents it balances
cancel to fewer digits; after 20 iterations rspice accepts it once it moves no
more than that round-off. All 510 random decks tried finish, within a second.

What cannot be matched: where those breakpoints are set on round-off, the
last digit decides, as it does when a diode sits at 0 V until the first wave
arrives (the sign of 1e-39 V then steers `DEVpnjlim`). Over 1 us at TMAX =
2 ns, 21 of 40 random decks take ngspice's time points throughout. ngspice
compared with itself, with one resistor changed by 2e-14 of its value, does so
in 23 of 40. The linear `tran_tline_short` example (0.07%) is such a case.

## All other devices at coarse steps (18 Dec 2026, third round)

What the two rounds below did for MOSFET levels 1, 2, 3, 6 and 9 now holds
for diodes, BJTs, VBIC, JFETs, VDMOS, BSIM3, behavioural sources and
switches. On 1302 random runs with one switching edge (all these devices,
trapezoidal and Gear, three values of TMAX up to TSTOP) rspice takes ngspice
42's time points every time and stays within 0.22% of the swing. Before,
diode and BJT circuits were typically 1-5% off, and up to half the swing.

- Every device keeps its voltages and charges from its last evaluation, and
  starts a step by extrapolating its own last two voltages. The voltages
  ngspice does not extrapolate are left alone: of a BJT the base before RB
  and the substrate, of a VDMOS the external drain and source. Switches and
  behavioural sources start from the last iterate (`CKTrhsOld`).
- A step that does not converge evaluates the circuit once more before it is
  given up, and the next attempt starts from there.
- BJT: the substrate charge is checked for truncation error too.
- Diode: `DEVpnjlim` also works on the breakdown branch (BV).
- JFET: its own convergence test on the drain and gate currents
  (`jfetload.c`) does count, unlike those of the other devices.
- VDMOS in reverse mode: ngspice's hand-written derivatives.
- VBIC: RCI, RBI and RBP stay at their unlimited voltages while the
  junctions are limited, and the transient matrix leaves out how Qbe and Qbep
  depend on Vbci, as in ngspice. **Bug fixed on the way:** with `RCI=0` or
  `RBI=0` on the card the transistor never conducted; like ngspice, rspice
  now raises resistances given on a VBIC card to at least 0.01 ohm.
- Current-controlled switches inside the hysteresis band return to the state
  of the last accepted point (`cswload.c`), not of the last iteration.
- `method=gear` with `maxord` above 2 stays at order 2 in every circuit with
  devices, as ngspice does in all circuits. Higher orders took fewer steps
  but were less accurate (rectifier: 0.0024 V against 0.0014 V at
  RELTOL=1e-5). Linear circuits still use them.

What cannot be matched: the time of a pulse corner that is reached after
many free steps depends on the last bit of their sum. ngspice compares such
times almost exactly, so one unit in the last place decides whether it sets
the next breakpoint. With whole pulses and TMAX far above the edges 47 of
1302 random runs part ways there; the difference is a few percent, more in
circuits that ring. With TMAX near the edge time it has no effect.

## MOSFET circuits under Gear and at coarse steps (18 Dec 2026, second round)

The difference was larger than the 1% listed before: on random switching
circuits with MOSFET levels 1, 2, 3, 6 and 9 and TMAX far above the edges, up
to 23% of the swing in places, with the trapezoidal rule as well as with Gear,
because small offsets moved the time points. Now rspice takes ngspice 42's
time points exactly on all 120 circuits tried, at three values of TMAX up to
TSTOP and with both methods, and the waveforms agree within 0.1%. Causes:

- In circuits with devices, the charge of every capacitor and the flux of
  every inductor is taken from the last iterate that was evaluated
  (`CKTrhsOld` in `capload.c`, `indload.c`), not from the solution, and the
  same at the operating point. (rspice did this for the MOSFETs only.) This
  holds for every nonlinear circuit.
- Pulse voltage sources ask for their next breakpoint when a point is
  accepted (`vsrcacct.c`), instead of all being known from the start. Where
  round-off puts a period's start just before the period, ngspice learns of
  the end of the edge one point late and takes a larger first step. This also
  gives the `rc_step` example ngspice's 822 points (829 before).
- After a rejected step the gate voltage limiting (`DEVfetlim`) uses the
  turn-on voltage of the rejected evaluation; for a reversed level 1 device it
  is taken at the bulk-drain voltage.
- `method=gear` with `maxord` above 2: ngspice 42 never goes above order 2
  (`dctran.c`). rspice stays at 2 in circuits with Meyer capacitances, where
  the higher orders brought no gain (rms error 0.72% of the swing at
  `maxord=4`, 0.73% at 2, against a fine-step reference, with as many time
  points). Other circuits still use orders up to `maxord`.

## MOSFETs sharing a drain without other capacitance (18 Dec 2026)

Meyer capacitances jump at the edges of the operating regions. Where they are
a node's only capacitance, a time point can have several solutions, and the
one Newton finds depends on every detail of the iteration. For MOSFET levels
1, 2, 3, 6 and 9 rspice now takes ngspice 42's path, checked iteration by
iteration against an ngspice built with a trace in `niiter.c` (parallel
drains, stacked, source-coupled, diode- and source-follower-loaded):

- The state carried to the next time point (voltages, capacitances, charges)
  is that of the device's last evaluation, not that of the solution of the
  last linear system; the same at the end of the operating point. The first
  iteration extrapolates these voltages and charges, overlap part included,
  and the very first step starts without gate capacitances (`INITTRAN`).
- An operating point always ends with a free iteration (`INITFLOAT`) after
  `INITFIX` has converged, not only with `.nodeset` or `OFF`.
- `DEVpnjlim` and `DEVfetlim` are those of ngspice 42 (rspice had older
  forms); in reverse mode the bulk-drain voltage is the one before
  `DEVlimvds`; level 1 has ngspice's hand-written body transconductance for
  forward bulk bias.
- A two-cycle of the iteration is cut short at its midpoint only when it is
  round-off in a branch current. Otherwise the step fails and is shortened,
  as in ngspice, and so it is when the matrix becomes singular at a stray
  iterate.
- ngspice's device convergence tests (`mos1conv.c` etc.) have no effect:
  `NIiter` overwrites `CKTnoncon` with the return value of `NIconvTest`.
- Complementary pairs with no load capacitance at all (inverter, NAND) stop
  with "Timestep too small" in ngspice 42 on many decks; rspice stops at the
  same time points.

On 291 random two- and three-transistor decks (all levels, trapezoidal, Gear
and XMU) that both finish, the largest difference went from 71% of the swing
to 0.13%. What is left is mostly that ngspice prints its second-to-last
iterate.

## PTF and the remaining `.sens` parameters (17 Dec 2026, second round)

- BJT excess phase `PTF`: the delay is PTF (in radians) times TF. In
  transients the forward transport current goes through Weil's second-order
  filter as in `bjtload.c` (backward Euler whatever the integration method,
  from the last two accepted points; no truncation-error check). In `.ac`,
  `.noise` and AC `.sens` the transport transconductance is multiplied by
  `exp(-jw delay)`, and `.disto` delays the voltage that drives the forward
  current. `.pz` leaves the delay out, as ngspice does. (At default
  tolerances very fast BJT edges differed by about 1%, with and without PTF,
  until the third round of 18 Dec.)
- `.sens` lists the parameters of BSIM3, VBIC and VDMOS. Values are those
  the model uses, defaults included. Left out, unlike in ngspice: model
  selectors, SOA limits, binning ranges, self-heating parameters, and the
  defaults of VTH0 and NCH where BSIM3 derives them from other parameters.
  ngspice 42 aborts on `.sens` with a VDMOS ("munmap_chunk(): invalid
  pointer").
- `.sens` errors fixed on the way: a parameter given by its SPICE2 name
  (`VA`, `IK`, ...) had sensitivity 0, and a breakdown voltage's was off
  when the diode conducts in breakdown (the check against round-off used
  too large a step).
- ngspice 42 bug found on the way: `.disto` of a BJT with AREA other than 1
  scales CJE by AREA twice (`bjtdset.c`).
- Open: `.noise` with an FSTOP that is not on the frequency grid runs to
  FSTOP in rspice, ngspice stops at the last grid point before it.

## Small gaps closed (17 Dec 2026)

- Two errors in the lossy line's RLC convolution, inherited from ngspice's
  `LTRArlcCoeffsSetup`, are fixed in rspice: h2 was integrated over the whole
  interval containing TD instead of from TD on (the right limit is commented
  out in ngspice), and the history was cut off at the first coefficient that
  rounds to exactly 0, which can happen at any step. Low-loss lines barely
  change (the example decks still match ngspice). Against the exact `.ac`
  response, a settled sine through a 200 ohm, 50 ohm-impedance line is off by
  0.8% in ngspice 42 and 0.02% in rspice; a fine-step pulse run of a 6 ohm
  line where the cut-off strikes is off by 12% in ngspice. With these two
  places corrected, ngspice takes rspice's time points.
- BJT `M=`: scales currents, charges, conductances, noise and RC/RE, and as
  in ngspice not the charges checked for truncation error. Diode `M=`:
  multiplies the area, with IBV and flicker noise per diode, as ngspice.
- `.options trytocompact` for lossy lines, with linear interpolation by
  default as in ngspice, but not ngspice's test for droppable points
  (`LTRAstraightLineCheck` in `ltraacct.c`): that compares each new point
  only with the last two, so slow bends add up without limit (on a long run
  of an R LEN = 20 ohm line it is off by more than the signal's swing).
  rspice keeps every dropped point within COMPACTREL (default RELTOL) of the
  line that replaces it. COMPACTABS is in volts and amperes, where ngspice
  compares it with an area in volt-seconds. A 15000-step run takes 0.08 s instead of 5 s. The
  error on lossy RLC lines grows slowly with the length of the run (1% of
  the swing there after 1.5 us, 0.2% with COMPACTREL=1e-4).
- LTRA `NOSTEPLIMIT` still limits the step to TD while a wave bends.
- LTRA `FULLCONTROL`, `HALFCONTROL` and `TRUNCNR` (`ltratrun.c`,
  `LTRAlteCalculate`). ngspice 42 does not register the first two ("unrecognized
  parameter - ignored"), so its code for all three never runs; rspice's port
  was compared with an ngspice 42 that has them added to `LTRAmPTable`. They
  are of little use: `FULLCONTROL` alone halves limits that are far from
  binding, the estimate is identically zero for RC lines (ngspice subtracts
  two equal expressions), and with `NOSTEPLIMIT TRUNCDONTCUT FULLCONTROL
  TRUNCNR` the extra steps did not make the test lines more accurate. For
  accuracy keep the default limits and tighten RELTOL.
- Uniform RC line `U` (`urcsetup.c`), expanded by the netlist parser.
- ngspice 42 bugs found on the way: the thermal noise of a diode's RS is
  scaled by AREA twice (`dionoise.c`), and `.sens` lists wrong values next to
  the names in a circuit with a `U` line. `.sens` in rspice leaves out the
  elements a `U` line is made of.

## Handoff (15 Dec 2026, third round)

**Done in this round** (on top of the second round below; every commit
passes the full suite, clippy and fmt):
- Transient Newton as ngspice 42: at least 100 iterations per time point
  (`NIiter`), Meyer charges predicted on the first iteration (`INITPRED`),
  only `pnjlim` counts as non-convergence, ngspice 42's `DEVqmeyer`,
  truncation error on each device's own charges (`*trunc.c`). The
  Meyer-only drain node now matches ngspice (was 0.32 V off).
- BJT substrate node (4th node), substrate junction with GMIN, ISS/NS/
  CJS/VJS/MJS, vertical/lateral (SUBS), instance AREAB/AREAC (and ngspice
  42's quirk of scaling the B-C saturation current by them).
- `.sens` lists and perturbs semiconductor model and instance parameters
  (D, Q, J, MOSFET levels 1, 2, 3, 6, 9) as `cktsens.c` does.
- MOSFET levels 6 and 9; VDMOS; VBIC (BJT level 4/9); lossy line `O`
  (LTRA: RLC, RC, LC, RG); `.disto` (harmonics and intermodulation).
- Found and documented ngspice 42 bugs (rspice gives the correct values,
  tests compare elsewhere): `.sens` of diode RS (ngspice: 0), MOSFET IS,
  and levels 2/3/6/9 parameters (off against re-solved operating points);
  VBIC Qbcx charge current stamped without its `-gbcx*Vbcx` term (time-step
  dependent transients with QCO and GAMM); `.disto` 2f1-f2 of MOS levels
  1-3 takes the first-order kernel instead of the 2f1 one.

**Still to do** (as of 15 Dec; the current list is at the top).
1. BSIM4 (row 16): ~23000 lines in ngspice; a port is its own project.
2. BJT excess phase PTF (warning only; ngspice filters the transport
   current through a second-order Bessel network in transients and shifts
   its phase in AC).
3. Self-heating of VDMOS and VBIC (RTHJC/RTH): run isothermally with a
   warning.
4. `.disto` for devices ngspice has no distortion code for (BSIM3, VBIC,
   MOS6, VDMOS in ngspice 42 has it): rspice includes them; ngspice leaves
   them linear.

## Handoff (14 Dec 2026, second round)

**Build and check.** Needs Rust stable and `ngspice` 42 on PATH for the
comparison tests.

```
cargo build --release
RSPICE_REQUIRE_NGSPICE=1 cargo test --release --workspace   # full check vs ngspice
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all --check
```

Every `examples/*.cir` is compared with `ngspice -b` by `tests/ngspice.rs`
(also with `method=gear`, `xmu=0.3` and Gear up to order 6) and
`tests/ngspice_analyses.rs` (noise, tf, four, meas, sens, pz).

**Done in this round** (branch `ngspice-gaps`; its last commit passes the
full suite, clippy and fmt):
- The repository did not build as pushed: a stale `src/linalg.rs` clashed
  with `src/linalg/mod.rs`; removed.
- Row 8: `.nodeset`, device `OFF` (ngspice's `INITJCT`/`INITFIX` phases and
  `ipass`), `.options gmin itl1 itl2 defl defw defad defas`, output-only
  options accepted silently. GMIN now sits where ngspice 42 puts it (BJT:
  on the non-ideal base currents, not in the transport current).
- Row 13: `temper` in `B` sources and in `R`/`C`/`L` value expressions.
- Row 15: MOSFET level 2 (`mos2load.c`, `mos2temp.c`), DC/AC/noise/
  transient. Note ngspice derives CJ from NSUB but then uses no bottom
  junction capacitance unless CJ is given; rspice does the same.
- Row 21: `.meas` re-ported from `com_measure2.c` / `measure.c` (the
  `feature/meas` branch was never pushed, so it was redone): every
  function ngspice 42 supports, `par('expr')`, `PARAM=` expressions.
  `.dc` sweep values now accumulate as `dctrcurv.c` does.
- Row 22: `.sens` (DC and AC) for element values. Row 23: `.pz`.
- Numbers are parsed as ngspice's `INPevaluate` does (`1.2` = `12 * 0.1`):
  with accumulated sweep values this keeps exact-threshold cases (a switch
  at `VT + VH`) identical to ngspice.

**Checked and left as they are** (ngspice 42 does not do them either, so
matching ngspice means not doing them): several values on one `.temp`
line (ngspice warns and simulates at 27 C; rspice simulates the first),
`.dc` over a `.param` (ngspice: "not in the circuit"), `.step` (no such
directive in ngspice).

**Next, in order** (as planned then; all but BSIM4 done in the third
round above).
1. Lossy line `O` (LTRA, `ngspice/src/spicelib/devices/ltra`, ~3000 lines):
   needs a global time-point list and per-line convolution history in
   `src/analysis/tran.rs`; reuse the breakpoint plumbing added for `T`
   (`src/analysis/tline.rs`). *Done 15 Dec.*
2. Semiconductor parameters in `.sens` (`q1:bf`, `d1:is`, ...): keep each
   device's `ModelCard` and instance values so a perturbed copy can be
   rebuilt and loaded at the operating point. *Done 15 Dec (not BSIM3,
   VBIC, VDMOS).*
3. BSIM4, VDMOS, VBIC; MOSFET levels 6 and 9 (rows 15-18). *Done 15 Dec
   except BSIM4.*
4. BJT substrate node and the substrate junction's GMIN (collector to
   ground in ngspice; negligible at the default GMIN). *Done 15 Dec.*

**Known differences from ngspice** (all documented under "Known model gaps"
at the end): MOSFET Meyer caps under Gear or coarse trapezoidal steps (up to
~1% at fast edges; tests use a small TMAX); `T` lines driving ringing
nonlinear loads can set breakpoints differently (slope-sign noise, <0.5%);
DC operating points agree to ngspice's Newton tolerance (~1e-4 V on diodes);
AC `.sens` (ngspice 42's values are wrong); `.pz` finds the same roots by a
different method.

## Handoff (14 Dec 2026, first round)

*Kept as history; the zip, bundle and `feature/meas` branch it mentions
are gone (`.meas` was redone in the second round).*

**Restore and build.** Unzip `rspice-final.zip`; `rspice/` is the full git repo
(or `git clone rspice-ngspice.bundle rspice`). Needs Rust stable and
`ngspice` 42 on PATH for the comparison tests.

```
cd rspice
cargo build --release
RSPICE_REQUIRE_NGSPICE=1 cargo test --release --workspace   # full check vs ngspice
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all --check
```

Every `examples/*.cir` is compared with `ngspice -b` by `tests/ngspice.rs`
(also with `method=gear`, `xmu=0.3` and Gear up to order 6) and
`tests/ngspice_analyses.rs` (noise, tf, four).

**Branches.**
- `main`: last fully passing state. Done: rows 1-7, 9-15 (level 3), 19 (`T`)
  below. Merges since the import work: op-convergence, temperature, jfet,
  mos3, tline.
- `feature/meas` (not merged): `.meas`/`.measure` for tran, dc and ac in
  `src/analysis/meas.rs` (port of ngspice `com_measure2.c`), results as
  `meas-tran`/`meas-dc`/`meas-ac` tables; `.dc` sweep values now accumulate
  like ngspice's `dctrcurv.c`; new decks `examples/meas_*.cir` and test
  `meas_examples_match_ngspice`. Those decks match ngspice. **Next steps:**
  run the full suite and clippy on the branch (the `.dc` sweep change touches
  every DC deck), fix anything, update the README feature table, merge with
  `--no-ff`.

**Next, in order.**
1. Finish and merge `feature/meas` (above).
2. Lossy line `O` (LTRA, `ngspice/src/spicelib/devices/ltra`, ~3000 lines):
   needs a global time-point list and per-line convolution history in
   `src/analysis/tran.rs`; reuse the breakpoint plumbing added for `T`
   (`src/analysis/tline.rs`).
3. `.sens` (`cktsens.c`), `.pz` (`cktpzstr.c`).
4. MOSFET level 2, then BSIM4, VDMOS, VBIC (rows 15-18).
5. Smaller items: `.nodeset`, `OFF`, several `.temp` values, `temper` in B
   sources, `.dc` over parameters.

**Known differences from ngspice** (all documented under "Known model gaps"
at the end): MOSFET Meyer caps under Gear or coarse trapezoidal steps (up to
~1% at fast edges; tests use a small TMAX); `T` lines driving ringing
nonlinear loads can set breakpoints differently (slope-sign noise, <0.5%);
DC operating points agree to ngspice's Newton tolerance (~1e-4 V on diodes).

## Gap list

Checked against the ngspice 42 manual and source tree (`src/frontend/inpcom.c`,
`subckt.c`, `src/spicelib/devices/*`, `src/spicelib/analysis/*`). Ordered by how
often real-world decks (vendor models, textbook and course decks, PDK corners)
hit the gap. Plan column: **match** = extend our own design to give ngspice's
results; **port** = translate ngspice's C (BSD-3, attribution kept in the file).

## Tier 1: netlist front end (most decks fail to parse without these)

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 1 | `.param`, `{expr}` / `'expr'` everywhere, built-in functions (`sqrt exp log pow abs min max if/ternary` ...), `.func` | inpcom.c, numparam | **done**: match: new preprocessor with an expression evaluator |
| 2 | `.subckt` / `.ends`, `X` instances, subckt parameters (`params:` and defaults), nesting, ngspice name mangling (`x1.n1`, `r.x1.r1`), `.global` | subckt.c | **done**: match: flatten in the preprocessor |
| 3 | `.include`, `.lib file section` / `.lib section` ... `.endl` | inpcom.c | **done**: match |
| 4 | Linear controlled sources `E`, `G` (VCVS, VCCS), `F`, `H` (CCCS, CCVS) | vcvs, vccs, cccs, ccvs | **done**: match: new MNA stamps (DC, tran, AC, noise, tf) |
| 5 | `K` mutual inductance | ind/mutual | **done**: match |
| 6 | Element extras: `M=` multiplier, `TC1/TC2` on R, R/C/L with expressions, `R=` keyword | res, cap, ind | **done**: match |
| 7 | DC value with a waveform (`V1 a 0 DC 1 PULSE(...)`): ngspice uses the DC value for `.op`/`.dc` | vsrc/isrc | **done**: match (known bug) |
| 8 | `.nodeset`, `.temp`, `.options temp/tnom/gmin/abstol...`, `OFF` initial guesses | cktop, ckttemp | **done**: match (`INITJCT`/`INITFIX` phases in `newton.rs`; `gmin`, `itl1`, `itl2`, `defl`/`defw`/`defad`/`defas`) |

## Tier 2: behavioural and switching elements

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 9 | `B` arbitrary sources (`V=`/`I=` expressions of node voltages, branch currents, `time`, `temper`) | asrc | **done**: match: expression tree with exact derivatives; `temper` follows the circuit temperature |
| 10 | `E`/`G` with `VALUE={}` and `TABLE`, `POLY(n)` | inpcom.c rewrites to B / poly | **done**: match (rewrite as ngspice does) |
| 11 | Switches `S` (voltage) / `W` (current) with hysteresis | sw, csw | **done**: port |
| 12 | Operating point for very large circuits (150+ stage chains fail) | cktop.c dynamic GMIN, gillespie source stepping, optran.c | **done**: ported, plus the transient op and ngspice's MOS bulk-junction form; no GMIN on every node any more |

## Tier 3: temperature and more devices

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 13 | Temperature: `.temp`, `TEMP`/`DTEMP` instance params, `TNOM`, temperature equations for D, Q, M1, R, and BSIM3's `b3temp` at any T, `.dc temp` sweeps | *temp.c | **done**: ported (TLEV=0/TLEVC=0 forms); `temper` in B sources and R/C/L expressions; several `.temp` values are rejected by ngspice 42 too (it simulates 27 C), rspice simulates the first |
| 14 | JFET (level 1, Shichman-Hodges) | jfet | **done**: ported (DC, AC, noise, transient, temperature) |
| 15 | MOSFET levels 2, 3, 6, 9 | mos2, mos3, mos6, mos9 | level 3 **done**: ported (DC, AC, noise, transient, temperature, NSUB-derived parameters, ngspice's hand-written derivatives so AC agrees); level 1 also gained NSUB/NSS/TPG, `M`, `RD`/`RS`/`RSH`; level 2 **done**: ported (`mos2load.c` with its hand-written derivatives, Baum's VMAX quartic, UCRIT/UEXP, NFS subthreshold, XJ, DELTA); level 6 **done** (`mos6*.c`: n-th power law; no noise and no AC load in ngspice, rspice does AC); level 9 **done** (ngspice 42's `mos9*.c` is `mos3*.c` with a 1 um geometry check and M in the flicker-noise area) |
| 16 | BSIM4 (level 14/54, v4.8) | bsim4 | port (not started: ~23000 lines) |
| 17 | VDMOS power MOSFET | vdmos | **done**: ported without self-heating (channel, quasi saturation, nonlinear CGD, body diode with breakdown and RB, RG/RS/RDS, PCHAN, temperature, noise as ngspice) |
| 18 | VBIC BJT (level 4/9) | vbic | **done**: ported, isothermal (`vbic_4T_it_cf_fj` with dual numbers, temperature mapping, noise); RTH > 0 runs isothermally with a warning |
| 19 | Lossless transmission line `T`, lossy `O` (LTRA) | tra, ltra | `T` **done**: ported (DC, AC, transient with UIC; also fixed when a step remembers its length before a breakpoint, as ngspice with XSPICE); `O` **done**: ported (RLC, RC, LC, RG; convolution over every accepted point, ngspice's breakpoints and step limits; identical time points on the example decks) |
| 20 | MESFET `Z`, HFET, HiSIM, BSIM-SOI, HICUM | various | port later, on demand; uniform RC line `U` **done** (netlist expansion, `urcsetup.c`) |

## Tier 4: analyses and outputs

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 21 | `.meas` / `.measure` (trig/targ, find/when, avg/rms/min/max/pp/integ/deriv) | frontend measure.c | **done**: ported (`src/analysis/meas.rs`; DERIV/ERR are unsupported in ngspice 42 too); `par('expr')` becomes a B source as in ngspice |
| 22 | `.sens` (DC and AC sensitivity) | cktsens.c | **done** for element values (R, C, L, V, I, AC magnitudes) and semiconductor model/instance parameters (D, Q, J, M levels 1-3, 6, 9, and since 17 Dec BSIM3, VBIC, VDMOS), ngspice's perturbation method; where ngspice 42's device sensitivities are wrong (diode RS, MOSFET IS, levels 2-9) the tests use finite differences. ngspice 42's AC sensitivities are wrong (checked against finite differences), so AC is tested against finite differences |
| 23 | `.pz` pole-zero | cktpzstr.c | **done**: ngspice's matrices (`cktpzset.c`, `cktpzld.c`, AC sources opened), roots by generalised eigenvalues instead of Muller's method; same roots and order as ngspice on the example decks |
| 24 | `.disto` | distoan | **done**: Volterra expansion of every device's conductance and capacitance matrices (numerical second and third derivatives) instead of ngspice's per-device code; same frequencies (f2 fixed at FSTART F2OVERF1), scaling and results as ngspice for D, Q, J, M1 (2f1-f2 of M1-3: ngspice bug, not compared) |
| 25 | `.dc TEMP` and `.dc` over parameters / model params | dctrcurv.c | `.dc TEMP` **done**; ngspice 42 cannot sweep a `.param` or model parameter in `.dc` either (only V, I, R, TEMP), so nothing to match |
| 26 | `.step`-like parameter sweeps (ngspice does this via `.control` `alter`/loops) | frontend | later |
| 27 | `.sp` S-parameters, `.pss` periodic steady state | spaan, pss | later |
| 28 | `.control` scripting, XSPICE `A` code models, digital, CIDER numerical devices | frontend, xspice, ciderlib | out of scope for now |

## Known model gaps in what exists

- BSIM3: `NQSMOD=1`, `ACM>0`.
- Noise of the new elements (controlled sources are noiseless in ngspice too; switches have thermal noise of their resistance).
- `.sens`: AC values differ from ngspice 42's, which are wrong.
- VDMOS, VBIC: no self-heating. ngspice's own VBIC transients with QCO and GAMM depend on the time step (its Qbcx stamp bug); rspice's do not.

**Fixed since first listed** (kept as history):
- BJT: ngspice 42 also puts GMIN across the substrate junction (internal collector to ground for a 3-terminal BJT); rspice had no substrate node, so a large `.options gmin` changed the collector current slightly differently (0.5 uA at GMIN = 1e-7 and 5 V). *Fixed 15 Dec: substrate node and junction with GMIN.*
- `.sens`: only element values; ngspice also lists every semiconductor parameter. *Fixed 15 Dec for D, Q, J, M levels 1-3, 6, 9, and 17 Dec for BSIM3, VBIC and VDMOS.*
- BJT: excess phase PTF was ignored with a warning. *Fixed 17 Dec.*
- A MOSFET whose drain node has no capacitance other than its own Meyer gate-drain capacitance (a resistor-loaded switch with no load capacitor) could differ from ngspice by several percent at the switching edges (levels 1 and 2 alike). *Fixed 15 Dec (100-iteration floor, Meyer charge prediction, ngspice 42's `DEVqmeyer`); two such devices on one node still differed then.*
- Two MOSFETs sharing a drain node whose only capacitance is their Meyer gate-drain capacitance could converge to a different transient than ngspice. *Fixed 18 Dec, see the section at the top.*
- MOSFET levels 1/3 with Meyer capacitances differed from ngspice under `method=gear` and at coarse steps. *Fixed 18 Dec, see the section at the top.*
- Transients with BJTs or diodes differed from ngspice by up to 0.3% at the default RELTOL and TMAX, and by much more at coarse steps: ngspice keeps the charges of its second-to-last Newton iterate. *Fixed 18 Dec, see the section at the top.*
- Plain diodes with transit time: reverse-recovery ringing into an inductor differed from ngspice by about 1%. *Fixed 18 Dec, see the section at the top.*
- VBIC with `RCI=0` or `RBI=0` never conducted. *Fixed 18 Dec.*
- `T` lines into ringing nonlinear loads: breakpoints could differ from ngspice, and some decks never finished. *Fixed 19 Dec, see the section at the top.*
- BJT: `M=` was not supported. *Fixed 17 Dec.*
- Uniform RC line `U` was missing (row 20). *Fixed 17 Dec.*
