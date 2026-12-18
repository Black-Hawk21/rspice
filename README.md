# rspice

A SPICE-style circuit simulator written in Rust. It reads a subset of the
SPICE3 / ngspice netlist format, so the same deck can be run through ngspice to
check results.

## Status

| Feature | State |
| --- | --- |
| Transient analysis (`.tran`) | done: adaptive step from local truncation error (ngspice's algorithm: Newton-failure cutback, breakpoints, order 1/2 switching), trapezoidal with backward-Euler restarts at source breakpoints |
| Operating point (`.op`) | done: Newton, then ngspice's fallbacks in order (dynamic GMIN stepping, Gillespie source stepping, and the transient operating point: 10 us with sources held, which also settles nodes with no DC path) |
| AC small-signal (`.ac`) | done: `DEC`/`OCT`/`LIN` sweeps, `AC mag [phase]` on V and I sources, complex MNA solve around the operating point |
| DC sweep (`.dc`) | done: sweeps V, I, R or `TEMP` (Celsius), optionally nested over a second one |
| Noise (`.noise`) | done: resistor and series-resistance thermal (`RS`, `RB`, `RC`, `RE`, BSIM3 `RSH`), diode / BJT shot and flicker, level 1 MOSFET channel thermal and flicker (`KF`, `AF`), BSIM3 `NOIMOD` 1-6 (with `EF`, `NOIA/B/C`, `EM`); output and input-referred spectra, per-element contributions, integrated totals, as ngspice |
| Transfer function (`.tf`) | done: DC small-signal gain, input and output resistance for `v(a[,b])` or `i(vsrc)` outputs and V or I inputs |
| Fourier (`.four`) | done: DC and harmonics 1-9 over the last period of `.tran` output, with THD, as ngspice's defaults (200-point grid, linear interpolation) |
| Measurements (`.meas` / `.measure`) | done: port of ngspice's `com_measure2.c` for `tran`, `dc` and `ac`: `TRIG`/`TARG` (with `AT=`), `WHEN`, `FIND ... WHEN` / `AT=`, `AVG`, `MIN`, `MAX`, `MIN_AT`, `MAX_AT`, `PP`, `RMS`, `INTEG`, with `TD`, `FROM`, `TO`, `RISE`/`FALL`/`CROSS` (`LAST`), `vdb`/`vm`/`vp`/`vr`/`vi` in `.ac`, `par('expr')`, and `PARAM='expr'` reading `.param`s and earlier results. `DERIV` and `ERR` fail, as in ngspice 42 |
| Sensitivity (`.sens`) | done: `.sens v(a[,b])\|i(vsrc) [ac dec\|oct\|lin n f1 f2]`, ngspice's method (`cktsens.c`, perturbation of the linearised system at the operating point) for every resistor, capacitor, inductor and independent source value (`r1`, `v1`, `v1_acmag`, ...) and the model and instance parameters of every semiconductor device (diodes, BJTs, VBIC, JFETs, MOSFET levels 1-3, 6, 9, BSIM3, VDMOS: `q1:bf`, `m1_w`, ...; the device is rebuilt from its card for each perturbation). AC sensitivities are exact derivatives; ngspice 42's AC values are wrong (checked against finite differences) |
| Distortion (`.disto`) | done: `.disto dec\|oct\|lin n fstart fstop [f2overf1]` with `DISTOF1 mag [phase]` / `DISTOF2 mag [phase]` on V and I sources: second and third harmonics, or the f1+f2, f1-f2 and 2f1-f2 products (f2 fixed at fstart*f2overf1, as ngspice), by a Volterra expansion of every device's conductance and capacitance matrices; amplitudes scaled as ngspice reports them |
| Pole-zero (`.pz`) | done: `.pz in+ in- out+ out- vol\|cur pol\|zer\|pz` with ngspice's transfer-function definition (AC voltage sources opened, others shorted, unit current drive, `cktpzset.c`); roots as the generalised eigenvalues of `G + sC` (shift-and-invert, Hessenberg QR, Newton polish) instead of ngspice's Muller search, listed in ngspice's order |
| Elements | `R`, `C`, `L` (with `M=`, `SCALE=`, `R=`/`C=`/`L=`), independent `V` and `I`, linear controlled sources `E`, `F`, `G`, `H`, coupled inductors `K`; behavioural `B` sources (`V=`/`I=` expressions of node voltages, branch currents and `time`, exact derivatives), `E`/`G` with `VALUE=`, `TABLE` (ngspice's smoothed XSPICE table) and `POLY(n)`, `F`/`H` with `POLY(n)`; switches `S` (`SW` model) and `W` (`CSW` model) with hysteresis, ported from ngspice (state rules and time-step limit); lossless transmission lines `T` (`Z0=`, `TD=` or `F=`/`NL=`, `IC=`), ported from ngspice's `tra` (delay table with quadratic interpolation, breakpoints where a wave bends, exact `exp(-jwTD)` in `.ac`); lossy lines `O` with `.model ... LTRA(R= L= G= C= LEN=)`: RLC, RC, LC and RG lines ported from ngspice's `ltra`, with two errors in its RLC convolution fixed (impulse-response convolution over the accepted points, exact AC; `.options trytocompact` merges straight stretches of the history, which makes long runs much faster); uniform RC lines `U` with `.model ... URC(K= FMAX= RPERL= CPERL= ISPERL= RSPERL=)`, expanded into ngspice's ladder of resistors and capacitors or junction diodes |
| Semiconductors | done: diode `D` (with breakdown, `RS` and `M=`), BJT `Q` (Gummel-Poon with `RB`/`RBM`/`IRB`, `RC`, `RE`, `XCJC`, `XTF`/`VTF`/`ITF`, excess phase `PTF`), JFET `J` (`NJF`/`PJF`, ngspice's level 1 with the doping-tail `B`, `RD`/`RS`, gate capacitances, noise `NLEV` 2/3), BJT substrate node and junction (`ISS`, `CJS`, `SUBS`, `AREAB`/`AREAC`), parallel multiplier `M=`, VBIC (`LEVEL=4` or `9`, isothermal), MOSFET `M` levels 1, 2 (Grove-Frohman with `UCRIT`/`UEXP`, `VMAX`/`NEFF`, `XJ`, `NFS`, `DELTA`; ngspice's `mos2load.c`), 3 (Meyer gate capacitance, `NSUB`-derived parameters, `M`, `RD`/`RS`/`RSH`), 6 (n-th power law) and 9, BSIM3v3.3 (`LEVEL=8` or `49`, see below), and VDMOS power MOSFETs (three nodes, `.model ... VDMOS([PCHAN] ...)`, body diode, quasi saturation; no self-heating), from `.model` cards; series resistances become internal nodes named as ngspice (`d1#internal`, `q1#collcx`, `m1#drain`, not printed); Newton-Raphson with junction limiting and ngspice's operating-point fallbacks; linearised for `.ac` |
| Sources | `DC`, `PULSE`, `SIN`, `EXP`, `PWL`, `AC`; with both a `DC` value and a waveform, `.op`/`.dc`/`.ac`/`.noise`/`.tf` use the `DC` value and `.tran` the waveform, as ngspice |
| Linear solver | sparse LU (KLU-style: minimum-degree ordering, threshold partial pivoting, pivot sequence reused across Newton iterations, time steps, sweep points and frequencies); the original dense LU with `.options dense` |
| Netlist front end | done: `.param` and `{expr}` / `'expr'` expressions (ngspice's functions and operators), `.func`, `.subckt` / `X` with parameters and nesting (flattened with ngspice's names: `x1.n1`, `r.x1.r1`), `.global`, `.include`, `.lib FILE SECTION` |
| Initial conditions | DC operating point by default; `UIC`, device `IC=`, `.ic V(node)=...`; `.nodeset V(node)=...` and device `OFF` hold nodes and junctions while the operating point starts (ngspice's `MODEINITJCT`/`MODEINITFIX`), so they pick the state of a bistable circuit as ngspice does |
| Temperature | done: `.temp`, `.options temp= tnom=`, model `TNOM`, instance `TEMP=`/`DTEMP=`, `.dc TEMP`; ngspice's temperature equations for D (`EG`, `XTI`, `TCV`, `TTT1/2`, `TM1/2`, `TRS1/2`), Q (`EG`, `XTI`, `XTB`, `TRC1/2`, `TRE1/2`), M level 1 and BSIM3 (`b3temp`), and R (`TC1`, `TC2`, `TCE`); thermal noise at each device's temperature; `temper` in `B` sources and in `R`/`C`/`L` value expressions (re-evaluated at each `.dc TEMP` point). Only the first `.temp` value is simulated (ngspice 42 rejects several values and uses 27 C) |
| Options | `.options` `reltol abstol vntol chgtol trtol itl1 itl2 itl4 maxord xmu method interp trytocompact gmin temp tnom defl defw defad defas`; output-only options (`post`, `nomod`, ...) are accepted silently. Numbers are read as ngspice's `INPevaluate` reads them (`1.2` is `12 * 0.1`), so values meeting a threshold exactly behave the same |
| BSIM4, self-heating (VDMOS, VBIC) | not yet (BSIM4 rejected with an error; `RTH` ignored with a warning) |

## Usage

```sh
cargo run --release -- examples/rlc_series.cir -o rlc.csv
```

The output is CSV: the scale column, then `v(<node>)` for every node and
`i(<name>)` for every voltage source and inductor. The scale is `time` for
`.tran`, `frequency` for `.ac` and the swept element's name (e.g. `v1`) for
`.dc`; `.op` has no scale column and a single row. `.ac` results are complex,
so each signal gets two columns: `mag(v(out))` and `phase(v(out))` (degrees)
by default, or `re(v(out))` and `im(v(out))` with `--ac-format re-im`.
`.noise` gives `noise` (scale `frequency`: `onoise_spectrum` in V/sqrt(Hz),
`inoise_spectrum` referred to the input source, and with PTS_PER_SUMMARY the
per-element `onoise_<elem>` and `onoise_<elem>_<source>`) and `noise-total`
(one row of RMS totals, `onoise_total`, `inoise_total`, ...), with ngspice's
vector names. `.tf` gives one row: `transfer_function`,
`<src>#input_impedance` and `output_impedance_at_v(out)` (or
`<vsrc>#output_impedance` for a current output, where ngspice always prints
1e20 and rspice gives the actual resistance). `.four` gives `four` (scale
`harmonic`, 0 = DC; `freq(...)`, `mag(...)`, `phase(...)` in degrees
relative to a sine, `norm_mag(...)`, `norm_phase(...)` per signal) and
`four-thd` (one row, `thd(v(out))` in percent). `.meas` results come as
`meas-tran`, `meas-dc` and `meas-ac` (one row, one column per measurement,
NaN where it failed; the reason goes to stderr). `.sens` gives `sens` (one
row: `d(output)/d(parameter)` per parameter) or, with `ac`, `sens-ac` (complex
per frequency, like `.ac`). `.disto` gives `disto-2f1` and `disto-3f1`, or with
`f2overf1` `disto-f1+f2`, `disto-f1-f2` and `disto-2f1-f2` (complex per
frequency of f1, like `.ac`). `.pz` gives `pz` (one row: `re(pole(1))`,
`im(pole(1))`, ..., `re(zero(1))`, ...; rad/s). A nested `.dc` sweep adds the outer element's value as
the second column, with the inner sweep running fastest as in ngspice. When a
deck has several analyses, `-o out.csv` writes `out-op.csv`, `out-dc.csv`,
`out-ac.csv`, `out-tran.csv` and so on (stdout gets one block per analysis after a `# op` style line). Currents follow the SPICE sign convention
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
V2 in2 0 DC 1 AC 1 -90                 AC magnitude [phase in degrees]
E1 out 0 inp inn 1e5                   VCVS: v(out) = 1e5 v(inp,inn)
G1 0 out inp inn 1m                    VCCS: 1m*v(inp,inn) from node 0 through G1 into out
F1 a 0 Vsense 2                        CCCS: 2*i(Vsense)
H1 b 0 Vsense 1k                       CCVS: v(b) = 1k*i(Vsense)
K1 L1 L2 0.98                          coupling between inductors L1 and L2
B1 out 0 V={v(a)*v(b) + 0.1*sin(2*pi*1k*time)}   behavioural voltage (I= for a current)
E2 out 0 VALUE={tanh(v(in))}           also G ... CUR={...}
E3 out 0 TABLE {v(in)} = (-1,-1) (0,0) (1,2)
E4 out 0 POLY(2) a 0 b 0 0 1 1 0.5    SPICE2 polynomial (F/H: POLY(n) V1 V2 ...)
S1 a b ctl 0 swm [ON|OFF]              .model swm SW(VT=2.5 VH=1 RON=100 ROFF=10meg)
W1 a b Vsense cswm [ON|OFF]            .model cswm CSW(IT=1m IH=0.2m RON=1 ROFF=1meg)
D1 a k dmod [area] [AREA= M=]
Q1 c b e [substrate] qmod [area] [AREAB= AREAC= M=]
M1 d g s b nmod [L=1u] [W=10u] [AD= AS= PD= PS=]
M2 d g s b n35 L=0.35u W=2u [AD= AS= PD= PS= NRD= NRS= M= DELVTO= MULU0=]   (BSIM3)
.model dmod D(IS=1e-14 N=1 RS=5 CJO=2p TT=5n BV=5.1 KF=1e-16 AF=1)
.model qmod NPN(IS=1e-15 BF=100 VAF=50 RB=100 RBM=20 RC=2 RE=1 CJE=2p CJC=1p TF=0.3n)   (or PNP)
.model nmod NMOS(VTO=0.7 KP=110u GAMMA=0.4 LAMBDA=0.04 TOX=20n)  (or PMOS)
.model n35 NMOS(LEVEL=49 VERSION=3.3 TOX=7.6n VTH0=0.52 U0=420 ...)  (BSIM3, or LEVEL=8)
.ic v(out)=0
.options method=trap                 (or gear, or euler for backward Euler only)
.options reltol=1e-3 abstol=1p vntol=1u chgtol=1e-14 trtol=7 itl4=10 maxord=2 xmu=0.5 interp
.options dense                       (dense LU instead of the default sparse LU)
.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]
.op
.dc V1 0 5 0.1 [I1 0 1m 0.5m]          (source, resistor or TEMP, nested optional)
.ac DEC|OCT|LIN N FSTART FSTOP
.noise V(OUT[,REF]) SRC DEC|OCT|LIN N FSTART FSTOP [PTS_PER_SUMMARY]   (SRC needs an AC value)
.tf V(OUT[,REF])|I(VSRC) SRC
.four FREQ V(NODE[,NODE])|I(VSRC) ...   (needs .tran)
.meas tran tpd TRIG v(in) VAL=0.9 RISE=1 TARG v(out) VAL=0.9 FALL=1
.meas ac f3db WHEN vdb(out)=-3 FALL=1    (also FIND, AVG, MIN, MAX, PP, RMS, INTEG, PARAM=)
.sens V(OUT[,REF])|I(VSRC) [AC DEC|OCT|LIN N FSTART FSTOP]
.pz IN+ IN- OUT+ OUT- VOL|CUR POL|ZER|PZ
.disto DEC 10 1k 100meg [0.9]          (with DISTOF1 [mag [phase]], DISTOF2 on sources)
O1 a 0 b 0 lline                       .model lline LTRA(R=5 L=250n C=100p LEN=0.5)
U1 a b 0 rcline L=100 [N=6]            .model rcline URC(K=2 FMAX=1g RPERL=50 CPERL=2f)
.nodeset v(q)=0 v(qb)=5                (initial guesses for the operating point)
D1 a k dmod OFF                        (OFF on D, Q, J, M: junctions start at zero)
.options gmin=1e-12 itl1=100 itl2=50 defl=100u defw=100u
.end
```

### Parameters, subcircuits and libraries

```
.include models/opamp.inc                 (relative to the deck's directory)
.lib 'corners.lib' tt                      (the .lib tt ... .endl section)
.param vdd=3.3 wn=2u wp={2*wn}             (any order; later lines may be used earlier)
.func half(x) {x/2}
.subckt inv in out vdd params: wn=1u wp=2u
M1 out in 0 0 nch W={wn} L=0.5u
M2 out in vdd vdd pch W=wp L=0.5u        (a bare parameter expression after = also works)
.ends inv
X1 a b vdd inv wn={half(wn)}
```

Expressions follow ngspice: `+ - * / % ^ **`, comparisons, `&& || !`,
`c ? a : b`, and `sqrt exp ln log log10 sin cos tan asin acos atan sinh cosh
tanh abs sgn min max pow pwr int nint floor ceil limit u uramp if`; `pi` and
`e`. Statistical functions (`agauss`, ...) give their nominal value. Inside
instance `x1`, node `n` becomes `x1.n` and element `r1` becomes `r.x1.r1`,
as ngspice prints them.

Values accept the SPICE suffixes `f p n u m k meg g t mil`, and trailing units
are ignored (`10uF`, `1kohm`). `.control` blocks and `.print`, `.plot`,
`.save`, `.probe` are skipped so ngspice decks run unchanged; other
unsupported directives produce a warning, unsupported elements an error.

### BSIM3

`LEVEL=8` and `LEVEL=49` MOSFET cards use a port of ngspice's BSIM3v3.3.0
(`b3set.c`, `b3temp.c`, `b3ld.c`, `b3noi.c`): every model parameter with its
ngspice default, binning (`L`/`W`/`P` prefixes), `TNOM`, `MOBMOD` 1-3,
`CAPMOD` 0-3, `XPART` 0/0.5/1, poly depletion (`NGATE`), `RDSW`, substrate
current, junction diodes with `IJTH`, overlap capacitances, `RSH*NRD` and
`RSH*NRS` drain and source resistors, and the instance parameters `M`,
`DELVTO` and `MULU0`. Values match ngspice's; the Jacobian comes from dual
numbers. The one known difference: with `CAPMOD=0` and `NGATE` set, ngspice's
hand-written capacitances count the poly-depletion derivative twice, so its
`.ac` result differs there while the charges agree. `NQSMOD=1` and `ACM>0`
are rejected; other `VERSION` values are run with the 3.3 equations and a
warning.

### Transient time steps

`.tran` picks its own time steps the way ngspice does. After each step the
local truncation error of every capacitor charge, inductor flux and device
charge is estimated from divided differences; a step whose error is above
tolerance is redone shorter, otherwise the next step is sized from the
estimate (at most twice the last one). A step whose Newton-Raphson iteration
does not converge within ITL4 iterations is redone at an eighth of its
length. Steps land exactly on every source breakpoint (pulse corners, PWL
points); after t = 0 and each breakpoint the order drops to backward Euler
and the step to a tenth of the gap, then returns to trapezoidal once the
error estimate allows. Newton starts each step from a linear extrapolation
of the last two points, as ngspice's devices do.

- TMAX (the fourth `.tran` value) caps the step; by default it is the smaller
  of TSTEP and (TSTOP - TSTART) / 50, as in ngspice. Set TMAX larger to let
  the error control alone pick the step.
- `reltol`, `abstol`, `chgtol` and `trtol` set the error tolerance (larger
  `trtol` allows larger steps), `itl4` the Newton iterations per step,
  and `maxord=1` keeps backward Euler.
- `xmu` (default 0.5, ngspice's XMU) blends the trapezoidal rule with
  backward Euler: smaller values damp trapezoidal ringing.
- The output has one row per accepted time point (see below for `interp`).

#### Gear integration

`method=gear` uses Gear's backward differentiation formulas with
variable-step coefficients computed as ngspice's `NIcomCof` does, and the
Gear truncation-error constants. With the default `maxord=2` it is exactly
ngspice's Gear: every example deck takes the same time steps and gives the
same waveforms. ngspice never goes above second order even with a larger
`maxord`; rspice goes up to `maxord` (at most 6), except in circuits with
MOSFET levels 1, 2, 3, 6, 9 or VDMOS, whose Meyer capacitances jump, so that
higher orders gain nothing there:

- after an accepted step at order 2 or more, the order goes up by one when
  the error estimate at the next order allows a step 5% longer, and down by
  one (from 3 or more) when the lower order allows at least as long a step;
- above second order a step grows by at most 1.25x per step, and the order
  only uses history from after the last breakpoint;
- Gear of order 3 and up is not A-stable: it amplifies lightly damped
  oscillations. Whenever any charge or flux shows an oscillation that is
  resolved by fewer than about 25 points per period (its third and first, or
  fourth and second, derivatives have opposite signs), the order is held at
  2.

On smooth waveforms high orders take far fewer steps for the same accuracy
(an RC response at `reltol=1e-6`: 326 steps at order 2, 125 at order 4),
on oscillators they behave exactly like Gear-2, and with bipolar transistors,
BSIM3 and diodes they are as accurate as Gear-2.

- `rspice deck.cir --stats` prints the accepted and redone steps and the
  highest order used; from Rust, `analysis::tran::transient_with_stats`
  returns them.
#### Output

The output has one row per accepted time point, as ngspice writes by
default; `.options interp` resamples it linearly onto TSTART, TSTART +
TSTEP, ... TSTOP.

## Schematic editor

```sh
cargo run --release -p rspice-gui                     # empty sheet
cargo run --release -p rspice-gui -- crates/schematic/examples/rc_step.rsch
```

Draw with R, C, L, V, I, ground (G), diodes (D), NPN / PNP transistors (Q /
Shift+Q) and NMOS / PMOS transistors (M / Shift+M), wires (W) and net labels
(N). A transistor's `.model` parameters are edited in the side panel, and
parts that name the same model share it; a MOSFET's model can be switched
between level 1 and BSIM3 there. Space
rotates, Del deletes, Ctrl+Z undoes, F5 simulates and plots the result. The
right-hand panel shows the problems found in the drawing and the exact netlist
that is simulated. Simulation settings set the time step, stop time, an
optional max step (TMAX), trapezoidal or Gear integration (with its max
order), an optional relative tolerance and UIC; the status line reports how
many steps were redone and the highest order used. File > Export netlist writes it as a `.cir` deck, and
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

- `tests/analytic.rs`, `tests/dc.rs`, `tests/ac.rs` and `tests/devices.rs`
  check results against closed-form solutions (transfer functions for `.ac`,
  Shockley / Ebers-Moll / square-law and small-signal gain for devices).
- `tests/adaptive.rs` checks the time-step control: accuracy with TMAX =
  TSTOP, tighter `reltol` giving smaller error, steps reaching TMAX,
  breakpoints hit exactly, no trapezoidal ringing after edges, energy kept in
  an LC tank, recovery from Newton failures, LTE rejections, `interp` and
  TSTART; for Gear, fewer steps at orders 3 to 6 on smooth decays, order
  held at 2 on oscillators, damped RLC and device circuits against exact or
  fine-step results. Unit tests in `analysis/mna.rs` check the Gear
  coefficients against the textbook BDF1-6 values and their exactness for
  polynomials on uneven steps.
- `tests/ngspice_analyses.rs` compares `.noise`, `.tf`, `.four`, `.meas`
  (every printed result), DC `.sens` and `.pz` (every root, in order) with
  ngspice; `tests/analyses.rs` checks `.sens ... ac` against finite
  differences of `.ac`. Device parameters in `.sens` are checked in
  `src/analysis/sens.rs` against finite differences of decks with the
  parameter edited in their text.
- `tests/ngspice.rs` runs every deck in `examples/` through rspice and
  `ngspice -b` and requires every signal to agree within 0.5% of its range
  (currently all are within 0.4%, the largest on the fast edges of BJT switching decks; the `.dc`/`.op` decks within 1e-8 V). It is skipped if ngspice is not installed,
  unless `RSPICE_REQUIRE_NGSPICE=1` is set, as CI does. `.ac` decks must
  match ngspice's frequencies exactly and every complex signal to 1e-6
  relative (currently about 1e-13; 2e-3 for decks with transistors, whose
  operating point both simulators only find to Newton tolerance), and a
  separate test checks the `.ac` frequency grid for a range of
  `DEC`/`OCT`/`LIN` sweeps. The diode, BJT and MOSFET decks (DC sweeps,
  switching transients, CMOS inverter, amplifiers in `.ac`), including the
  series-resistance and BSIM3 decks (`bsim3_*`, `ac_bsim3_opamp`,
  `noise_bsim3_*`), agree with ngspice 42 within 0.1%. Every `.tran` deck must also take within 5% as
  many time steps as ngspice: linear decks and the diode rectifier match it
  step for step (the `tran_*_coarse` decks set TMAX = TSTOP so the error
  control alone sets the step), MOSFET circuits with Meyer capacitances take
  ngspice's time points at any TMAX, and a separate test checks a coarse BJT
  switching deck within 10% (its charges are integrated slightly
  differently). The `.tran` decks are run again with `method=gear` and with
  `xmu=0.3`, matching ngspice's waveforms and step counts the same way, and
  with `method=gear maxord=6` against ngspice's Gear waveforms.
- `tests/sparse.rs` runs every deck in `examples/`, and generated RC
  ladders, RC grids and CMOS inverter chains, with the sparse and the dense
  solver: every analysis must give the same points and agree to 1e-7 of each
  signal's peak (linear decks agree to about 1e-13, nonlinear ones within
  2e-8, the difference rounding makes to Newton's last iterate). Unit tests in
  `src/linalg/sparse.rs` compare 500 random real and complex sparse matrices
  with zero diagonals against the dense LU, and check pivot reuse, the
  fallback to fresh pivoting and singular-matrix reporting.
- `crates/schematic/tests/roundtrip.rs` is the GUI-to-simulator contract: the
  example schematics must produce the decks in `examples/` line for line and
  simulate identically, every source type and value must read back exactly,
  moving or rotating a sheet must not change its netlist, and 300 random
  circuits drawn with random rotations, junctions, crossings and labels must
  keep their topology. `tests/diagnostics.rs` checks that drawing mistakes are
  reported instead of producing a wrong netlist.

## Performance

`cargo bench --bench solver` compares the solvers on generated circuits
(4-core cloud VM, release build). The sparse first factorisation includes
ordering and pivoting; every later Newton iteration, time step, sweep point
and frequency on the same circuit only refactors.

Linear solver alone, on the transient MNA matrix:

| Circuit | Unknowns | nnz(A) | nnz(L+U) | Dense factor+solve | Sparse first factor+solve | Sparse refactor+solve | Speedup (dense / refactor) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RC ladder, 100 stages | 102 | 303 | 303 | 59.3 µs | 35.6 µs | 4.6 µs | 13x |
| RC ladder, 1000 stages | 1002 | 3003 | 3003 | 6.02 ms | 360.8 µs | 45.6 µs | 132x |
| RC ladder, 3000 stages | 3002 | 9003 | 9003 | 132.46 ms | 1.02 ms | 127.8 µs | 1036x |
| RC ladder, 10000 stages | 10002 | 30003 | 30003 | (skipped) | 3.80 ms | 444.4 µs |  |
| RC ladder, 100000 stages | 100002 | 300003 | 300003 | (skipped) | 48.19 ms | 4.56 ms |  |
| RC grid, 10 x 10 | 102 | 465 | 1217 | 77.3 µs | 202.3 µs | 17.0 µs | 5x |
| RC grid, 30 x 30 | 902 | 4385 | 19807 | 10.00 ms | 4.45 ms | 531.3 µs | 19x |
| RC grid, 50 x 50 | 2502 | 12305 | 74043 | 154.20 ms | 22.62 ms | 2.62 ms | 59x |
| RC grid, 100 x 100 | 10002 | 49605 | 432069 | (skipped) | 160.62 ms | 18.54 ms |  |
| RC grid, 200 x 200 | 40002 | 199205 | 2404585 | (skipped) | 1.95 s | 189.04 ms |  |

Whole simulations:

| Circuit | Unknowns | Points | Dense | Sparse | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| RC ladder, 200 stages, .tran | 202 | 250 | 20.39 ms | 4.20 ms | 5x |
| RC grid, 20 x 20, .tran | 402 | 3011 | 440.61 ms | 94.98 ms | 5x |
| RC grid, 20 x 20, .ac | 402 | 36 | 171.84 ms | 9.28 ms | 19x |
| Inverter chain, 50 stages, .tran | 54 | 806 | 144.77 ms | 107.14 ms | 1x |
| RC ladder, 1000 stages, .tran | 1002 | 250 | 659.61 ms | 16.23 ms | 41x |
| RC grid, 40 x 40, .tran | 1602 | 3011 | 7.48 s | 429.85 ms | 17x |
| Inverter chain, 100 stages, .tran | 104 | 1202 | 1.04 s | 608.49 ms | 2x |

## Layout

- `src/netlist.rs` netlist parser, `src/units.rs` number parsing
- `src/circuit.rs` circuit model and source waveforms
- `src/analysis/mna.rs` MNA stamps and companion models
- `src/analysis/tran.rs` transient loop with time-step control, and the DC
  operating point
- `src/analysis/dc.rs` `.op` and `.dc` sweeps (one LU factorisation per sweep
  unless a resistor is swept)
- `src/analysis/ac.rs` `.ac` sweep; the small-signal stamps are in
  `mna::stamp_ac`, which gets the operating point so nonlinear devices can
  stamp their linearised models (`AcStamper::transadmittance`)
- `src/devices/` diode, BJT, VBIC (`vbic.rs`), JFET, MOSFET levels 1/2/3/6/9 (`mosfet.rs`), VDMOS (`vdmos.rs`) and BSIM3 (`bsim3.rs`) models, written once with dual
  numbers (`dual.rs`) so the Newton Jacobian and the small-signal model are
  exact; `devices::small_signal` gives each device's `g` and `C` at an
  operating point
- `src/analysis/newton.rs` Newton-Raphson (with ngspice's `INITJCT`/`INITFIX`
  phases for `.nodeset` and `OFF`), DC fallbacks, device charge
  integration for `.tran`
- `src/analysis/ltra.rs` lossy lines, `src/analysis/disto.rs` `.disto`
- `src/analysis/meas.rs` `.meas`, `src/analysis/sens.rs` `.sens`,
  `src/analysis/pz.rs` `.pz` (with a real eigenvalue solver: balancing,
  Hessenberg reduction, Francis QR)
- `src/linalg/` linear solvers over real or complex numbers: `sparse.rs`
  (the stamped matrix and sparse LU), `order.rs` (minimum-degree ordering),
  `dense.rs` (dense LU, the reference); `src/complex.rs` complex numbers
- `src/generate.rs` generated circuits of any size (RC ladder, RC grid,
  inverter chain) for tests and `benches/solver.rs`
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

The remaining gaps to ngspice, in priority order, are in
[docs/ngspice-gaps.md](docs/ngspice-gaps.md): BSIM4 and self-heating for VDMOS and VBIC.
