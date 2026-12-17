# rspice vs ngspice 42: status and what is missing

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

**Still to do.**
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

**Known differences from ngspice** (all documented under "Known model gaps"
at the end): MOSFET Meyer caps under Gear or coarse trapezoidal steps (up to
~1% at fast edges; tests use a small TMAX); `T` lines driving ringing
nonlinear loads can set breakpoints differently (slope-sign noise, <0.5%);
DC operating points agree to ngspice's Newton tolerance (~1e-4 V on diodes);
AC `.sens` (ngspice 42's values are wrong); `.pz` finds the same roots by a
different method.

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
| 22 | `.sens` (DC and AC sensitivity) | cktsens.c | **done** for element values (R, C, L, V, I, AC magnitudes) and semiconductor model/instance parameters (D, Q, J, M levels 1-3, 6, 9; not BSIM3, VBIC, VDMOS), ngspice's perturbation method; where ngspice 42's device sensitivities are wrong (diode RS, MOSFET IS, levels 2-9) the tests use finite differences. ngspice 42's AC sensitivities are wrong (checked against finite differences), so AC is tested against finite differences |
| 23 | `.pz` pole-zero | cktpzstr.c | **done**: ngspice's matrices (`cktpzset.c`, `cktpzld.c`, AC sources opened), roots by generalised eigenvalues instead of Muller's method; same roots and order as ngspice on the example decks |
| 24 | `.disto` | distoan | **done**: Volterra expansion of every device's conductance and capacitance matrices (numerical second and third derivatives) instead of ngspice's per-device code; same frequencies (f2 fixed at FSTART F2OVERF1), scaling and results as ngspice for D, Q, J, M1 (2f1-f2 of M1-3: ngspice bug, not compared) |
| 25 | `.dc TEMP` and `.dc` over parameters / model params | dctrcurv.c | `.dc TEMP` **done**; ngspice 42 cannot sweep a `.param` or model parameter in `.dc` either (only V, I, R, TEMP), so nothing to match |
| 26 | `.step`-like parameter sweeps (ngspice does this via `.control` `alter`/loops) | frontend | later |
| 27 | `.sp` S-parameters, `.pss` periodic steady state | spaan, pss | later |
| 28 | `.control` scripting, XSPICE `A` code models, digital, CIDER numerical devices | frontend, xspice, ciderlib | out of scope for now |

## Known model gaps in what exists

- BSIM3: `NQSMOD=1`, `ACM>0`.
- `T` lines into ringing nonlinear loads: the slope-change breakpoint test fires on 1e-10 V noise, so breakpoints can differ from ngspice (seen <0.5%).
- MOSFET levels 1/3 with Meyer capacitances under `method=gear` (and trapezoidal at coarse steps): through fast edges at the maximum step, ngspice's truncation-error test shortens a step that ours accepts, giving up to about 1% difference; with a maximum step a few times smaller both agree.
- Noise of the new elements (controlled sources are noiseless in ngspice too; switches have thermal noise of their resistance).
- BJT: excess phase PTF is not modelled (warning).
- Transients with BJTs or diodes differ from ngspice by up to 0.3% at the default RELTOL: ngspice keeps the charges of its second-to-last Newton iterate, rspice those of the converged solution (it is within 1e-6 of the RELTOL=1e-6 result). With tight tolerances both agree to about 1e-6.
- `.sens`: AC values differ from ngspice 42's, which are wrong; BSIM3, VBIC and VDMOS parameters are not listed.
- Two MOSFETs sharing a drain node whose only capacitance is their Meyer gate-drain capacitance can still converge to a different transient than ngspice (one device on such a node now matches).
- VDMOS, VBIC: no self-heating. ngspice's own VBIC transients with QCO and GAMM depend on the time step (its Qbcx stamp bug); rspice's do not.
- Plain diodes with transit time: reverse-recovery ringing into an inductor differs from ngspice by about 1% (trapezoidal ringing phase).
