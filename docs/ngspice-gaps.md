# rspice vs ngspice 42: status and what is missing

## Handoff (14 Dec 2026)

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
| 8 | `.nodeset`, `.temp`, `.options temp/tnom/gmin/abstol...`, `OFF` initial guesses | cktop, ckttemp | match |

## Tier 2: behavioural and switching elements

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 9 | `B` arbitrary sources (`V=`/`I=` expressions of node voltages, branch currents, `time`, `temper`) | asrc | **done**: match: expression tree with exact derivatives |
| 10 | `E`/`G` with `VALUE={}` and `TABLE`, `POLY(n)` | inpcom.c rewrites to B / poly | **done**: match (rewrite as ngspice does) |
| 11 | Switches `S` (voltage) / `W` (current) with hysteresis | sw, csw | **done**: port |
| 12 | Operating point for very large circuits (150+ stage chains fail) | cktop.c dynamic GMIN, gillespie source stepping, optran.c | **done**: ported, plus the transient op and ngspice's MOS bulk-junction form; no GMIN on every node any more |

## Tier 3: temperature and more devices

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 13 | Temperature: `.temp`, `TEMP`/`DTEMP` instance params, `TNOM`, temperature equations for D, Q, M1, R, and BSIM3's `b3temp` at any T, `.dc temp` sweeps | *temp.c | **done**: ported (TLEV=0/TLEVC=0 forms); multiple `.temp` values and `temper` in B sources not yet |
| 14 | JFET (level 1, Shichman-Hodges) | jfet | **done**: ported (DC, AC, noise, transient, temperature) |
| 15 | MOSFET levels 2, 3, 6, 9 | mos2, mos3, mos6, mos9 | level 3 **done**: ported (DC, AC, noise, transient, temperature, NSUB-derived parameters, ngspice's hand-written derivatives so AC agrees); level 1 also gained NSUB/NSS/TPG, `M`, `RD`/`RS`/`RSH`; levels 2, 6, 9 still to port |
| 16 | BSIM4 (level 14/54, v4.8) | bsim4 | port |
| 17 | VDMOS power MOSFET | vdmos | port |
| 18 | VBIC BJT (level 4/9) | vbic | port |
| 19 | Lossless transmission line `T`, lossy `O` (LTRA) | tra, ltra | `T` **done**: ported (DC, AC, transient with UIC; also fixed when a step remembers its length before a breakpoint, as ngspice with XSPICE); `O` still to port |
| 20 | MESFET `Z`, HFET, HiSIM, BSIM-SOI, HICUM, uniform RC line `U` | various | port later, on demand |

## Tier 4: analyses and outputs

| # | Feature | ngspice | Plan |
|---|---------|---------|------|
| 21 | `.meas` / `.measure` (trig/targ, find/when, avg/rms/min/max/pp/integ/deriv) | frontend measure.c | **on branch `feature/meas`**: ported (DERIV/ERR are unsupported in ngspice 42 too); not merged yet |
| 22 | `.sens` (DC and AC sensitivity) | cktsens.c | port |
| 23 | `.pz` pole-zero | cktpzstr.c | port |
| 24 | `.disto` | distoan | port later |
| 25 | `.dc TEMP` and `.dc` over parameters / model params | dctrcurv.c | match |
| 26 | `.step`-like parameter sweeps (ngspice does this via `.control` `alter`/loops) | frontend | later |
| 27 | `.sp` S-parameters, `.pss` periodic steady state | spaan, pss | later |
| 28 | `.control` scripting, XSPICE `A` code models, digital, CIDER numerical devices | frontend, xspice, ciderlib | out of scope for now |

## Known model gaps in what exists

- BSIM3: `NQSMOD=1`, `ACM>0`.
- `T` lines into ringing nonlinear loads: the slope-change breakpoint test fires on 1e-10 V noise, so breakpoints can differ from ngspice (seen <0.5%).
- MOSFET levels 1/3 with Meyer capacitances under `method=gear` (and trapezoidal at coarse steps): through fast edges at the maximum step, ngspice's truncation-error test shortens a step that ours accepts, giving up to about 1% difference; with a maximum step a few times smaller both agree.
- Noise of the new elements (controlled sources are noiseless in ngspice too; switches have thermal noise of their resistance).
