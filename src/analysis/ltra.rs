//! Lossy transmission line `O` (ngspice's LTRA): uniform RLC, RC, LC and
//! RG lines. Port of ngspice 42's `ltra*.c` (Jaijeet S. Roychowdhury;
//! Berkeley SPICE3 / ngspice, BSD licence).
//!
//! In a transient each port obeys `Y0 v_k - i_k = input_k`, where the
//! input convolves the line's impulse responses (h1', h2, h3') with the
//! waveforms of both ports at every accepted time point, the waveform
//! being taken as piecewise linear between them. The convolution weights
//! of the newest, unknown point go into the matrix; the rest is the
//! right-hand side. DC treats RLC, RC and LC lines as a series resistance
//! `R LEN`; RG lines are solved exactly (also in AC); AC uses the exact
//! propagation constant.

use super::mna::Layout;
use crate::circuit::{Circuit, ElementKind, NodeId};
use std::f64::consts::PI;

/// The kind of line (ngspice's `LTRAspecialCase`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LtraCase {
    Rlc,
    Rc,
    Lc,
    Rg,
}

/// Interpolation of the waveforms delayed by TD.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Interp {
    Linear,
    Quadratic,
    Mixed,
}

/// A lossy line model with its derived quantities.
#[derive(Debug, Clone, PartialEq)]
pub struct LtraLine {
    pub case: LtraCase,
    pub r: f64,
    pub l: f64,
    pub g: f64,
    pub c: f64,
    pub len: f64,
    /// Breakpoint tolerances (`REL=`, `ABS=`, default 1).
    pub reltol: f64,
    pub abstol: f64,
    /// Straight-line tolerances (`COMPACTREL=`, `COMPACTABS=`; default the
    /// circuit's RELTOL and ABSTOL).
    pub st_reltol: f64,
    pub st_abstol: f64,
    /// Step limited to TD (default; `NOSTEPLIMIT` turns it off).
    pub step_limit: bool,
    /// `TRUNCDONTCUT`: no step limit from the RLC impulse responses.
    pub trunc_dont_cut: bool,
    /// `FULLCONTROL` or `HALFCONTROL`: shorten steps whose estimated
    /// convolution error is above tolerance (off by default, as in
    /// ngspice; see [`Lines::step_limit`]).
    pub lte_control: bool,
    /// `TRUNCNR`: with that control, look for the step with
    /// Newton-Raphson iterations instead of halving the limit.
    pub trunc_nr: bool,
    pub interp: Interp,
    /// Initial conditions with UIC: v1, i1, v2, i2.
    pub ic: [f64; 4],
    // Derived (ngspice's `LTRAtemp`).
    pub admit: f64,
    pub imped: f64,
    pub td: f64,
    pub alpha: f64,
    pub beta: f64,
    pub atten: f64,
    pub int_h1: f64,
    pub int_h2: f64,
    pub int_h3: f64,
    pub max_safe_step: f64,
    pub c_by_r: f64,
    pub rclsqr: f64,
    /// RG lines: cosh(len sqrt(RG)) and the two transfer resistances /
    /// conductances.
    pub cosh: f64,
    pub r_rs: f64,
    pub r_gs: f64,
}

impl LtraLine {
    /// The line for model parameters R, L, G, C, LEN (`LTRAsetup` and
    /// `LTRAtemp`); `reltol`, `abstol` are the circuit's.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        r: f64,
        l: f64,
        g: f64,
        c: f64,
        len: f64,
        circuit_reltol: f64,
        circuit_abstol: f64,
    ) -> Result<LtraLine, String> {
        let nonzero = [r, l, g, c].iter().filter(|&&x| x != 0.0).count();
        if nonzero <= 1 {
            return Err("at least two of R, L, G, C must be given and nonzero".into());
        }
        let case = if g != 0.0 {
            if c == 0.0 && l == 0.0 && r != 0.0 {
                LtraCase::Rg
            } else {
                return Err(
                    "lines with nonzero G (other than RG lines) are not supported, as in ngspice"
                        .into(),
                );
            }
        } else if r == 0.0 && c != 0.0 && l != 0.0 {
            LtraCase::Lc
        } else if r != 0.0 && c != 0.0 && l != 0.0 {
            LtraCase::Rlc
        } else if r != 0.0 && c != 0.0 && l == 0.0 {
            LtraCase::Rc
        } else if r != 0.0 && c == 0.0 && l != 0.0 {
            return Err("RL lines are not supported, as in ngspice".into());
        } else {
            return Err("unsupported combination of R, L, G, C".into());
        };
        let mut line = LtraLine {
            case,
            r,
            l,
            g,
            c,
            len,
            reltol: 1.0,
            abstol: 1.0,
            st_reltol: circuit_reltol,
            st_abstol: circuit_abstol,
            step_limit: true,
            trunc_dont_cut: false,
            lte_control: false,
            trunc_nr: false,
            interp: Interp::Quadratic,
            ic: [0.0; 4],
            admit: 0.0,
            imped: 0.0,
            td: 0.0,
            alpha: 0.0,
            beta: 0.0,
            atten: 0.0,
            int_h1: 0.0,
            int_h2: 0.0,
            int_h3: 0.0,
            max_safe_step: f64::INFINITY,
            c_by_r: 0.0,
            rclsqr: 0.0,
            cosh: 0.0,
            r_rs: 0.0,
            r_gs: 0.0,
        };
        line.derive();
        Ok(line)
    }

    /// `LTRAtemp` and the DC set-up of RG lines.
    pub fn derive(&mut self) {
        match self.case {
            LtraCase::Lc => {
                self.imped = (self.l / self.c).sqrt();
                self.admit = 1.0 / self.imped;
                self.td = (self.l * self.c).sqrt() * self.len;
                self.atten = 1.0;
            }
            LtraCase::Rlc => {
                self.imped = (self.l / self.c).sqrt();
                self.admit = 1.0 / self.imped;
                self.td = (self.l * self.c).sqrt() * self.len;
                self.alpha = 0.5 * (self.r / self.l);
                self.beta = self.alpha;
                self.atten = (-self.beta * self.td).exp();
                if self.alpha > 0.0 {
                    self.int_h1 = -1.0;
                    self.int_h2 = 1.0 - self.atten;
                    self.int_h3 = -self.atten;
                }
                self.max_safe_step = if self.trunc_dont_cut {
                    f64::INFINITY
                } else {
                    self.safe_step()
                };
            }
            LtraCase::Rc => {
                self.c_by_r = self.c / self.r;
                self.rclsqr = self.r * self.c * self.len * self.len;
                self.int_h1 = 0.0;
                self.int_h2 = 1.0;
                self.int_h3 = 0.0;
            }
            LtraCase::Rg => {
                let d1 = self.len * (self.r * self.g).sqrt();
                let (e2, e1) = ((-d1).exp(), d1.exp());
                self.cosh = 0.5 * (e1 + e2);
                self.r_rs = if self.g <= 1.0e-10 {
                    self.len * self.r
                } else {
                    0.5 * (e1 - e2) * (self.r / self.g).sqrt()
                };
                self.r_gs = if self.r <= 1.0e-10 {
                    self.len * self.g
                } else {
                    0.5 * (e1 - e2) * (self.g / self.r).sqrt()
                };
            }
        }
    }

    /// Whether slopes `p` and `q` differ by more than REL and ABS allow.
    fn bends(&self, p: f64, q: f64) -> bool {
        (p - q).abs() >= self.reltol * p.abs().max(q.abs()) + self.abstol
    }

    /// The step beyond which h2 is no longer straight enough (ngspice
    /// bisects from 10 TD; its test checks h2 twice).
    fn safe_step(&self) -> f64 {
        let (td, a, b) = (self.td, self.alpha, self.beta);
        let mut xbig = td + 9.0 * td;
        let xsmall = td;
        let mut xmid = 0.5 * (xbig + xsmall);
        let y1small = rlc_h2(xsmall, td, a, b);
        let mut iters = 0;
        loop {
            iters += 1;
            let y1big = rlc_h2(xbig, td, a, b);
            let y1mid = rlc_h2(xmid, td, a, b);
            let ok = straight_line(
                xbig,
                y1big,
                xmid,
                y1mid,
                xsmall,
                y1small,
                self.st_reltol,
                self.st_abstol,
            );
            if ok || iters > 50 {
                break;
            }
            xbig = xmid;
            xmid = 0.5 * (xbig + xsmall);
        }
        xbig - td
    }
}

/// Numerical Recipes' modified Bessel functions, as ngspice has them.
fn bess_i0(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 3.75 {
        let y = (x / 3.75) * (x / 3.75);
        1.0 + y
            * (3.5156229
                + y * (3.0899424
                    + y * (1.2067492 + y * (0.2659732 + y * (0.360768e-1 + y * 0.45813e-2)))))
    } else {
        let y = 3.75 / ax;
        (ax.exp() / ax.sqrt())
            * (0.39894228
                + y * (0.1328592e-1
                    + y * (0.225319e-2
                        + y * (-0.157565e-2
                            + y * (0.916281e-2
                                + y * (-0.2057706e-1
                                    + y * (0.2635537e-1
                                        + y * (-0.1647633e-1 + y * 0.392377e-2))))))))
    }
}

fn bess_i1_tail(y: f64) -> f64 {
    let ans = 0.2282967e-1 + y * (-0.2895312e-1 + y * (0.1787654e-1 - y * 0.420059e-2));
    0.39894228
        + y * (-0.3988024e-1
            + y * (-0.362018e-2 + y * (0.163801e-2 + y * (-0.1031555e-1 + y * ans))))
}

fn bess_i1_poly(y: f64) -> f64 {
    0.5 + y
        * (0.87890594
            + y * (0.51498869
                + y * (0.15084934 + y * (0.2658733e-1 + y * (0.301532e-2 + y * 0.32411e-3)))))
}

fn bess_i1(x: f64) -> f64 {
    let ax = x.abs();
    let ans = if ax < 3.75 {
        ax * bess_i1_poly((x / 3.75) * (x / 3.75))
    } else {
        bess_i1_tail(3.75 / ax) * (ax.exp() / ax.sqrt())
    };
    if x < 0.0 {
        -ans
    } else {
        ans
    }
}

fn bess_i1_over_x(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 3.75 {
        bess_i1_poly((x / 3.75) * (x / 3.75))
    } else {
        bess_i1_tail(3.75 / ax) * (ax.exp() / (ax * ax.sqrt()))
    }
}

/// h2 of an RLC line (`LTRArlcH2Func`).
fn rlc_h2(time: f64, t: f64, alpha: f64, beta: f64) -> f64 {
    if alpha == 0.0 || time < t {
        return 0.0;
    }
    let arg = if time != t {
        alpha * (time * time - t * t).sqrt()
    } else {
        0.0
    };
    alpha * alpha * t * (-beta * time).exp() * bess_i1_over_x(arg)
}

/// Integral of the RLC h3' from TD to `time` (`LTRArlcH3dashIntFunc`).
fn rlc_h3_int(time: f64, t: f64, beta: f64) -> f64 {
    if time <= t || beta == 0.0 {
        return 0.0;
    }
    (-beta * time).exp() * bess_i0(beta * (time * time - t * t).sqrt()) - (-beta * t).exp()
}

/// Whether three points lie close enough to a straight line
/// (`LTRAstraightLineCheck`, an area criterion).
#[allow(clippy::too_many_arguments)]
fn straight_line(
    x1: f64,
    y1: f64,
    x2: f64,
    y2: f64,
    x3: f64,
    y3: f64,
    reltol: f64,
    abstol: f64,
) -> bool {
    let q1 = (y2.abs() + y1.abs()) * 0.5 * (x2 - x1).abs();
    let q2 = (y3.abs() + y2.abs()) * 0.5 * (x3 - x2).abs();
    let q3 = (y3.abs() + y1.abs()) * 0.5 * (x3 - x1).abs();
    let tri = (q3 - q1 - q2).abs();
    (q1 + q2) * reltol + abstol > tri
}

fn intlin(lo: f64, hi: f64, lov: f64, hiv: f64, t1: f64, t2: f64) -> f64 {
    let w = t2 - t1;
    if w == 0.0 {
        return 0.0;
    }
    let m = (hiv - lov) / w;
    (hi - lo) * lov + 0.5 * m * ((hi - t1) * (hi - t1) - (lo - t1) * (lo - t1))
}

#[allow(clippy::too_many_arguments)]
fn twice_intlin(lo: f64, hi: f64, other: f64, lov: f64, hiv: f64, t1: f64, t2: f64) -> f64 {
    let w = t2 - t1;
    if w == 0.0 {
        return 0.0;
    }
    let m = (hiv - lov) / w;
    let (a, b, c) = (hi - t1, lo - t1, other - t1);
    let mut d = lov * ((hi - other) * (hi - other) - (lo - other) * (lo - other));
    d += m * ((a * a * a - b * b * b) / 3.0 - c * c * (hi - lo));
    d * 0.5
}

fn erfc(x: f64) -> f64 {
    libm_erfc(x)
}

/// Complementary error function (W. J. Cody's rational approximations, as
/// in common C libraries; relative error below 1e-15).
fn libm_erfc(x: f64) -> f64 {
    // Use the relation with erf for small |x| and a continued expansion
    // otherwise; accurate to double precision for the arguments here
    // (x >= 0).
    if x < 0.0 {
        return 2.0 - libm_erfc(-x);
    }
    if x < 0.5 {
        return 1.0 - erf_series(x);
    }
    // Lentz continued fraction for erfc.
    let mut f;
    let tiny = 1e-300;
    let b0 = x * x + 0.5;
    f = b0;
    let mut c = b0;
    let mut d = 0.0;
    for n in 1..300 {
        let an = -(n as f64) * (2.0 * n as f64 - 1.0) / 2.0;
        let bn = x * x + 0.5 + 2.0 * n as f64;
        d = bn + an * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = bn + an / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    x * (-x * x).exp() / (PI.sqrt() * f)
}

fn erf_series(x: f64) -> f64 {
    // erf x = 2/sqrt(pi) sum (-1)^n x^(2n+1) / (n! (2n+1))
    let mut sum = 0.0;
    let mut term = x;
    let x2 = x * x;
    for n in 0..60 {
        let t = term / (2 * n + 1) as f64;
        sum += t;
        if t.abs() < 1e-17 * sum.abs() {
            break;
        }
        term *= -x2 / (n + 1) as f64;
    }
    2.0 / PI.sqrt() * sum
}

/// Convolution coefficients at time `t` for accepted points `times`:
/// the weights of the newest (unknown) point and of every accepted one.
struct Coeffs {
    h1_first: f64,
    h2_first: f64,
    h3_first: f64,
    h1: Vec<f64>,
    h2: Vec<f64>,
    h3: Vec<f64>,
    aux: usize,
}

/// `LTRArcCoeffsSetup` (chop tolerance 0, as ngspice's default).
fn rc_coeffs(line: &LtraLine, t: f64, times: &[f64]) -> Coeffs {
    let n = times.len();
    let (cbyr, rclsqr) = (line.c_by_r, line.rclsqr);
    let mut h1 = vec![0.0; n];
    let mut h2 = vec![0.0; n];
    let mut h3 = vec![0.0; n];
    let idx = n - 1;
    let mut delta1 = t - times[idx];
    let mut hilimit1 = delta1;
    let h1v = |hi: f64| (4.0 * cbyr * hi / PI).sqrt();
    let terms = |hi: f64| {
        let temp = rclsqr / (4.0 * hi);
        let t2 = if temp >= 100.0 {
            0.0
        } else {
            erfc(temp.sqrt())
        };
        (t2, (-temp).exp())
    };
    let h2v = |hi: f64, t2: f64, t3: f64| {
        if hi != 0.0 {
            (hi + rclsqr * 0.5) * t2 - (hi * rclsqr / PI).sqrt() * t3
        } else {
            0.0
        }
    };
    let (t4, t5) = (rclsqr.sqrt(), cbyr.sqrt());
    let h3v = |hi: f64, t2: f64, t3: f64| {
        if hi != 0.0 {
            t5 * (2.0 * (hi / PI).sqrt() * t3 - t4 * t2)
        } else {
            0.0
        }
    };
    let mut h1hi = h1v(hilimit1);
    let mut h1d = h1hi / delta1;
    let h1_first = h1d;
    let (t2, t3) = terms(hilimit1);
    let mut h2hi = h2v(hilimit1, t2, t3);
    let mut h2d = h2hi / delta1;
    let h2_first = h2d;
    let mut h3hi = h3v(hilimit1, t2, t3);
    let mut h3d = h3hi / delta1;
    let h3_first = h3d;
    let (h1rel, h2rel, h3rel) = (0.0, 0.0, 0.0);
    let (mut doh1, mut doh2, mut doh3) = (true, true, true);
    for i in (1..=idx).rev() {
        delta1 = times[i] - times[i - 1];
        hilimit1 = t - times[i - 1];
        if doh1 {
            let lo = h1hi;
            h1hi = h1v(hilimit1);
            let prev = h1d;
            h1d = (h1hi - lo) / delta1;
            h1[i] = h1d - prev;
            if h1[i].abs() < h1rel {
                doh1 = false;
            }
        }
        let (t2, t3) = if doh2 || doh3 {
            terms(hilimit1)
        } else {
            (0.0, 0.0)
        };
        if doh2 {
            let lo = h2hi;
            h2hi = h2v(hilimit1, t2, t3);
            let prev = h2d;
            h2d = (h2hi - lo) / delta1;
            h2[i] = h2d - prev;
            if h2[i].abs() < h2rel {
                doh2 = false;
            }
        }
        if doh3 {
            let lo = h3hi;
            h3hi = h3v(hilimit1, t2, t3);
            let prev = h3d;
            h3d = (h3hi - lo) / delta1;
            h3[i] = h3d - prev;
            if h3[i].abs() < h3rel {
                doh3 = false;
            }
        }
    }
    Coeffs {
        h1_first,
        h2_first,
        h3_first,
        h1,
        h2,
        h3,
        aux: idx,
    }
}

/// `LTRArlcCoeffsSetup`, without its chopping of the impulse responses:
/// ngspice drops the rest of the history at the first coefficient that is
/// not above its tolerance, and with the default tolerance of zero that is
/// any coefficient that happens to round to exactly 0.
fn rlc_coeffs(line: &LtraLine, t: f64, times: &[f64]) -> Coeffs {
    let n = times.len();
    let idx = n - 1;
    let (tt, alpha, beta) = (line.td, line.alpha, line.beta);
    let mut h1 = vec![0.0; n];
    let mut h2 = vec![0.0; n];
    let mut h3 = vec![0.0; n];
    let aux = if tt == 0.0 {
        idx
    } else if t - tt <= 0.0 {
        0
    } else {
        let mut exact = false;
        let mut i = idx as isize;
        while i >= 0 {
            let d = t - times[i as usize];
            if d == tt {
                exact = true;
                break;
            }
            if d > tt {
                break;
            }
            i -= 1;
        }
        let i = i.max(0) as usize;
        if exact {
            i.saturating_sub(1)
        } else {
            i
        }
    };
    let alphasq_t = alpha * alpha * tt;
    let expbeta_t = (-beta * tt).exp();
    let h2val = |hi: f64, expterm: f64, arg: f64| {
        if alpha == 0.0 || hi < tt {
            0.0
        } else {
            alphasq_t * expterm * bess_i1_over_x(arg)
        }
    };
    let h3val = |hi: f64, expterm: f64, arg: f64| {
        if hi <= tt || beta == 0.0 {
            0.0
        } else {
            expterm * bess_i0(arg) - expbeta_t
        }
    };
    let h1val = |hi: f64, expterm: f64| {
        if beta == 0.0 {
            hi
        } else if hi == 0.0 {
            0.0
        } else {
            let a = beta * hi;
            (bess_i1(a) + bess_i0(a)) * hi * expterm - hi
        }
    };
    let bessarg = |hi: f64| {
        if hi > tt {
            alpha * (hi * hi - tt * tt).sqrt()
        } else {
            0.0
        }
    };
    let (mut h2_first, mut h3_first) = (0.0, 0.0);
    let (mut h2lo1, mut h2hi1, mut h2d1) = (0.0, 0.0, 0.0);
    let (mut h3hi1, mut h3d1) = (0.0, 0.0);
    if aux != 0 {
        let lolimit1 = tt;
        let hilimit1 = t - times[aux];
        let delta1 = hilimit1 - lolimit1;
        h2lo1 = rlc_h2(tt, tt, alpha, beta);
        let arg = bessarg(hilimit1);
        let expterm = (-beta * hilimit1).exp();
        h2hi1 = h2val(hilimit1, expterm, arg);
        h2d1 = twice_intlin(
            lolimit1, hilimit1, lolimit1, h2lo1, h2hi1, lolimit1, hilimit1,
        ) / delta1;
        h2_first = h2d1;
        h3hi1 = h3val(hilimit1, expterm, arg);
        h3d1 = intlin(lolimit1, hilimit1, 0.0, h3hi1, lolimit1, hilimit1) / delta1;
        h3_first = h3d1;
    }
    let mut lolimit1 = 0.0;
    let mut hilimit1 = t - times[idx];
    let mut delta1 = hilimit1 - lolimit1;
    let mut expterm = (-beta * hilimit1).exp();
    let mut h1hi1 = h1val(hilimit1, expterm);
    let mut h1d1 = h1hi1 / delta1;
    let h1_first = h1d1;
    for i in (1..=idx).rev() {
        let (lolimit2, hilimit2) = (lolimit1, hilimit1);
        lolimit1 = hilimit2;
        hilimit1 = t - times[i - 1];
        delta1 = times[i] - times[i - 1];
        expterm = (-beta * hilimit1).exp();
        let (h1lo1, h1d2) = (h1hi1, h1d1);
        h1hi1 = h1val(hilimit1, expterm);
        h1d1 = (h1hi1 - h1lo1) / delta1;
        h1[i] = h1d1 - h1d2;
        if i <= aux {
            let arg = bessarg(hilimit1);
            let (h2lo2, h2hi2, h2d2) = (h2lo1, h2hi1, h2d1);
            h2lo1 = h2hi2;
            h2hi1 = h2val(hilimit1, expterm, arg);
            h2d1 = twice_intlin(
                lolimit1, hilimit1, lolimit1, h2lo1, h2hi1, lolimit1, hilimit1,
            ) / delta1;
            // h2 starts at TD, inside the interval newer than point `aux`.
            // ngspice has this limit commented out and counts the whole
            // interval, which makes its result jump by up to h2(TD) times
            // the step when a point is TD old.
            let from = if i == aux { tt } else { lolimit2 };
            h2[i] = h2d1 - h2d2 + intlin(from, hilimit2, h2lo2, h2hi2, from, hilimit2);
            let (h3lo, h3d2) = (h3hi1, h3d1);
            h3hi1 = h3val(hilimit1, expterm, arg);
            h3d1 = intlin(lolimit1, hilimit1, h3lo, h3hi1, lolimit1, hilimit1) / delta1;
            h3[i] = h3d1 - h3d2;
        }
    }
    Coeffs {
        h1_first,
        h2_first,
        h3_first,
        h1,
        h2,
        h3,
        aux,
    }
}

/// Transient state of one line: its waveforms at every accepted point.
#[derive(Debug, Clone)]
pub(super) struct LineState {
    /// Element indices of port 1 and port 2.
    e1: usize,
    e2: usize,
    v1: Vec<f64>,
    i1: Vec<f64>,
    v2: Vec<f64>,
    i2: Vec<f64>,
    init: [f64; 4],
    /// `trytocompact`: one window for each of v1, i1, v2, i2.
    windows: [Window; 4],
}

/// Which lines from the last kept point pass within tolerance of every
/// point dropped since, as a range of slopes.
#[derive(Debug, Clone, Copy)]
struct Window {
    lo: f64,
    hi: f64,
    /// Largest magnitude the waveform has reached, for the tolerance.
    peak: f64,
}

impl Window {
    const OPEN: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

    /// Narrow the window for dropping the middle one of three points
    /// `(t, w)`; whether the line from the first to the last passes.
    fn drop_middle(&mut self, t: [f64; 3], w: [f64; 3], reltol: f64, abstol: f64) -> bool {
        self.peak = w.iter().fold(self.peak, |m, v| m.max(v.abs()));
        let tol = reltol * self.peak + abstol;
        let dt = t[1] - t[0];
        self.lo = self.lo.max((w[1] - tol - w[0]) / dt);
        self.hi = self.hi.min((w[1] + tol - w[0]) / dt);
        let slope = (w[2] - w[0]) / (t[2] - t[0]);
        self.lo <= slope && slope <= self.hi
    }

    /// Start again from a newly kept point.
    fn reset(&mut self) {
        (self.lo, self.hi) = Window::OPEN;
    }
}

/// Accepted time points (ngspice's `CKTtimePoints`) and the lines.
#[derive(Debug, Clone, Default)]
pub(super) struct Lines {
    times: Vec<f64>,
    lines: Vec<LineState>,
}

fn line_of(c: &Circuit, idx: usize) -> (&LtraLine, NodeId, NodeId, usize) {
    match &c.elements[idx].kind {
        ElementKind::Ltra { line, partner, .. } => {
            (line, c.elements[idx].pos, c.elements[idx].neg, *partner)
        }
        _ => unreachable!("not a lossy line port"),
    }
}

fn port_values(c: &Circuit, layout: &Layout, idx: usize, x: &[f64]) -> (f64, f64) {
    let e = &c.elements[idx];
    (
        Layout::voltage(x, e.pos) - Layout::voltage(x, e.neg),
        x[layout.branch[idx].unwrap()],
    )
}

/// What a step to `t` adds to the matrix (`(row, column, value)`) and the
/// right-hand side of each port element.
pub(super) struct StepTerms {
    pub entries: Vec<(usize, usize, f64)>,
    pub inputs: Vec<(usize, f64)>,
}

impl Lines {
    pub fn is_empty(&self) -> bool {
        self.lines.is_empty()
    }

    /// The lines at the start of a transient: the starting point `x` is
    /// time point 0; with UIC the waveforms start from the `IC=` values.
    pub fn start(c: &Circuit, layout: &Layout, x: &[f64], uic: bool) -> Lines {
        // RG lines have no history, but their waveforms count when ngspice
        // decides whether to merge time points.
        let keep_rg = c.options.try_to_compact
            && c.elements.iter().any(
                |e| matches!(&e.kind, ElementKind::Ltra { line, .. } if line.case != LtraCase::Rg),
            );
        let mut lines = Vec::new();
        for (idx, e) in c.elements.iter().enumerate() {
            if let ElementKind::Ltra {
                first: true,
                partner,
                ref line,
                ..
            } = e.kind
            {
                if line.case == LtraCase::Rg && !keep_rg {
                    continue;
                }
                let (v1, i1) = port_values(c, layout, idx, x);
                let (v2, i2) = port_values(c, layout, partner, x);
                let init = if uic { line.ic } else { [v1, i1, v2, i2] };
                lines.push(LineState {
                    e1: idx,
                    e2: partner,
                    v1: vec![v1],
                    i1: vec![i1],
                    v2: vec![v2],
                    i2: vec![i2],
                    init,
                    windows: [Window {
                        lo: Window::OPEN.0,
                        hi: Window::OPEN.1,
                        peak: 0.0,
                    }; 4],
                });
            }
        }
        Lines {
            times: if lines.is_empty() {
                Vec::new()
            } else {
                vec![0.0]
            },
            lines,
        }
    }

    /// Matrix and right-hand-side terms for a step to `t` (`LTRAload` at
    /// MODEINITPRED).
    pub fn step(&self, c: &Circuit, layout: &Layout, t: f64) -> StepTerms {
        let mut entries = Vec::new();
        let mut inputs = Vec::new();
        let times = &self.times;
        let idx = times.len() - 1;
        for s in &self.lines {
            let (line, p1, n1, _) = line_of(c, s.e1);
            let (_, p2, n2, _) = line_of(c, s.e2);
            let (b1, b2) = (layout.branch[s.e1].unwrap(), layout.branch[s.e2].unwrap());
            let [iv1, ii1, iv2, ii2] = s.init;
            let tdover = matches!(line.case, LtraCase::Rlc | LtraCase::Lc) && t > line.td;
            // Waveforms TD ago.
            let (mut v1d, mut i1d, mut v2d, mut i2d) = (0.0, 0.0, 0.0, 0.0);
            if tdover {
                let at = t - line.td;
                let mut i = idx as isize;
                while i >= 0 && times[i as usize] >= at {
                    i -= 1;
                }
                if i == idx as isize {
                    i -= 1;
                }
                let i = i.max(0) as usize;
                let (t2, t3) = (times[i], times[i + 1]);
                let quad = i != 0 && line.interp != Interp::Linear;
                let q = if quad {
                    quad_interp(at, times[i - 1], t2, t3)
                } else {
                    None
                };
                let lin = lin_interp(at, t2, t3).unwrap_or((0.0, 0.0));
                let get = |w: &[f64]| -> f64 {
                    let linear = w[i] * lin.0 + w[i + 1] * lin.1;
                    match q {
                        Some((f1, f2, f3)) => {
                            let v = w[i - 1] * f1 + w[i] * f2 + w[i + 1] * f3;
                            let hi = w[i - 1].max(w[i]).max(w[i + 1]);
                            let lo = w[i - 1].min(w[i]).min(w[i + 1]);
                            if line.interp == Interp::Mixed && (v > hi || v < lo) {
                                linear
                            } else {
                                v
                            }
                        }
                        None => linear,
                    }
                };
                v1d = get(&s.v1);
                i1d = get(&s.i1);
                v2d = get(&s.v2);
                i2d = get(&s.i2);
            }
            let (mut in1, mut in2) = (0.0, 0.0);
            match line.case {
                LtraCase::Rlc => {
                    let k = rlc_coeffs(line, t, times);
                    let g = line.admit * k.h1_first;
                    add_v(&mut entries, b1, p1, n1, g);
                    add_v(&mut entries, b2, p2, n2, g);
                    let (mut d1, mut d2) = (0.0, 0.0);
                    for i in (1..=idx).rev() {
                        if k.h1[i] != 0.0 {
                            d1 += k.h1[i] * (s.v1[i] - iv1);
                            d2 += k.h1[i] * (s.v2[i] - iv2);
                        }
                    }
                    d1 += iv1 * line.int_h1 - iv1 * k.h1_first;
                    d2 += iv2 * line.int_h1 - iv2 * k.h1_first;
                    in1 -= d1 * line.admit;
                    in2 -= d2 * line.admit;
                    let (mut d1, mut d2) = (0.0, 0.0);
                    if tdover {
                        d1 = (i2d - ii2) * k.h2_first;
                        d2 = (i1d - ii1) * k.h2_first;
                        for i in (1..=k.aux).rev() {
                            if k.h2[i] != 0.0 {
                                d1 += k.h2[i] * (s.i2[i] - ii2);
                                d2 += k.h2[i] * (s.i1[i] - ii1);
                            }
                        }
                    }
                    d1 += ii2 * line.int_h2;
                    d2 += ii1 * line.int_h2;
                    in1 += d1;
                    in2 += d2;
                    let (mut d1, mut d2) = (0.0, 0.0);
                    if tdover {
                        d1 = (v2d - iv2) * k.h3_first;
                        d2 = (v1d - iv1) * k.h3_first;
                        for i in (1..=k.aux).rev() {
                            if k.h3[i] != 0.0 {
                                d1 += k.h3[i] * (s.v2[i] - iv2);
                                d2 += k.h3[i] * (s.v1[i] - iv1);
                            }
                        }
                    }
                    d1 += iv2 * line.int_h3;
                    d2 += iv1 * line.int_h3;
                    in1 += line.admit * d1;
                    in2 += line.admit * d2;
                    lossless_part(line, tdover, s, (v1d, i1d, v2d, i2d), &mut in1, &mut in2);
                }
                LtraCase::Lc => {
                    lossless_part(line, tdover, s, (v1d, i1d, v2d, i2d), &mut in1, &mut in2);
                }
                LtraCase::Rc => {
                    let k = rc_coeffs(line, t, times);
                    add_v(&mut entries, b1, p1, n1, k.h1_first);
                    add_v(&mut entries, b2, p2, n2, k.h1_first);
                    entries.push((b1, b2, -k.h2_first));
                    entries.push((b2, b1, -k.h2_first));
                    add_v(&mut entries, b1, p2, n2, -k.h3_first);
                    add_v(&mut entries, b2, p1, n1, -k.h3_first);
                    let conv = |h: &[f64], a: &[f64], a0: f64| -> f64 {
                        (1..=idx)
                            .rev()
                            .filter(|&i| h[i] != 0.0)
                            .map(|i| h[i] * (a[i] - a0))
                            .sum()
                    };
                    let d1 = conv(&k.h1, &s.v1, iv1) + iv1 * line.int_h1 - iv1 * k.h1_first;
                    let d2 = conv(&k.h1, &s.v2, iv2) + iv2 * line.int_h1 - iv2 * k.h1_first;
                    in1 -= d1;
                    in2 -= d2;
                    let d1 = conv(&k.h2, &s.i2, ii2) + ii2 * line.int_h2 - ii2 * k.h2_first;
                    let d2 = conv(&k.h2, &s.i1, ii1) + ii1 * line.int_h2 - ii1 * k.h2_first;
                    in1 += d1;
                    in2 += d2;
                    let d1 = conv(&k.h3, &s.v2, iv2) + iv2 * line.int_h3 - iv2 * k.h3_first;
                    let d2 = conv(&k.h3, &s.v1, iv1) + iv1 * line.int_h3 - iv1 * k.h3_first;
                    in1 += d1;
                    in2 += d2;
                }
                LtraCase::Rg => {}
            }
            inputs.push((s.e1, in1));
            inputs.push((s.e2, in2));
        }
        StepTerms { entries, inputs }
    }

    /// Whether any line checks its convolution error (FULLCONTROL or
    /// HALFCONTROL).
    pub fn lte_control(&self, c: &Circuit) -> bool {
        self.lines.iter().any(|s| line_of(c, s.e1).0.lte_control)
    }

    /// Step limit (`LTRAtrunc`) after the trial step to `t` with solution
    /// `x`: TD for LC and RLC lines unless NOSTEPLIMIT, and the RLC lines'
    /// safe step. With FULLCONTROL or HALFCONTROL (the same in ngspice 42),
    /// an RLC line whose estimated convolution error exceeds the tolerance
    /// then halves the limit found so far, or with TRUNCNR solves for the
    /// step that meets the tolerance. `limit` is the limit of the devices
    /// ngspice asks before the lines and `inputs` the ports' right-hand
    /// sides (see [`Lines::step`]).
    ///
    /// ngspice 42 has this code but does not register the two flags, so
    /// there it cannot be turned on from a deck.
    pub fn step_limit(
        &self,
        c: &Circuit,
        layout: &Layout,
        x: &[f64],
        t: f64,
        inputs: &[(usize, f64)],
        mut limit: f64,
    ) -> f64 {
        let opt = &c.options;
        let last = self.times.last().copied().unwrap_or(0.0);
        // Counted over all the lines, as ngspice does.
        let mut iterations = 0;
        for s in &self.lines {
            let (line, ..) = line_of(c, s.e1);
            let new = [
                port_values(c, layout, s.e1, x),
                port_values(c, layout, s.e2, x),
            ];
            // With NOSTEPLIMIT, TD still limits the step while a wave bends.
            if matches!(line.case, LtraCase::Lc | LtraCase::Rlc)
                && (line.step_limit || self.bending(line, s, new, t))
            {
                limit = limit.min(line.td);
            }
            if line.case == LtraCase::Rlc && !line.trunc_dont_cut {
                limit = limit.min(line.max_safe_step);
            }
            if !line.lte_control || line.case != LtraCase::Rlc {
                continue;
            }
            let input: f64 = inputs
                .iter()
                .filter(|(e, _)| *e == s.e1 || *e == s.e2)
                .map(|(_, v)| v.abs())
                .sum();
            let tol = opt.trtol * (opt.reltol * input + opt.abstol);
            let error = |t: f64| self.rlc_error(line, s, new, t);
            let mut y = error(t);
            if y < tol {
                continue;
            }
            if !line.trunc_nr {
                limit *= 0.5;
                continue;
            }
            let mut at = t;
            loop {
                let d = 0.01 * (at - last);
                at += (tol - y) / ((error(at + d) - y) / d);
                iterations += 1;
                if iterations >= 2 {
                    break;
                }
                y = error(at);
            }
            limit = limit.min(at - last);
        }
        limit
    }

    /// Whether the slope of the wave leaving either port changes at the
    /// last accepted point, seen from the trial point at `t` (`REL=`,
    /// `ABS=`).
    fn bending(&self, line: &LtraLine, s: &LineState, new: [(f64, f64); 2], t: f64) -> bool {
        let n = self.times.len() - 1;
        if n == 0 {
            return false;
        }
        let (t1, t0) = (self.times[n], self.times[n - 1]);
        let wave = |v: f64, i: f64| (v * line.admit + i) * line.atten;
        [(new[0], &s.v1, &s.i1), (new[1], &s.v2, &s.i2)]
            .into_iter()
            .any(|((v, i), vs, is)| {
                let mid = wave(vs[n], is[n]);
                let d1 = (wave(v, i) - mid) / (t - t1);
                let d0 = (mid - wave(vs[n - 1], is[n - 1])) / (t1 - t0);
                line.bends(d1, d0)
            })
    }

    /// Estimated error of an RLC line's convolutions at time `t`
    /// (`LTRAlteCalculate`): second derivatives of the delayed waveforms
    /// times the integrals of h2 and h3' over the interval TD ago. `new`
    /// holds both ports' voltage and current at the trial point.
    ///
    /// ngspice also adds a term for the newest interval (and has only that
    /// one for RC lines), but computes it as the difference of two equal
    /// expressions: it is always zero, so RC lines are never controlled.
    fn rlc_error(&self, line: &LtraLine, s: &LineState, new: [(f64, f64); 2], t: f64) -> f64 {
        let (td, tp) = (line.td, &self.times);
        if t <= td {
            return 0.0;
        }
        let idx = tp.len() - 1;
        // The last point at least TD ago, or the one before if exactly TD.
        let k = (0..=idx).rev().find(|&i| t - tp[i] >= td).unwrap_or(0);
        let k = if t - tp[k] == td {
            k.saturating_sub(1)
        } else {
            k
        };
        let hi = t - tp[k];
        let lo = td.max(tp[idx] - tp[k]);
        let w = hi - lo;
        let (a, b) = (
            rlc_h2(lo, td, line.alpha, line.beta),
            rlc_h2(hi, td, line.alpha, line.beta),
        );
        let h2 = 0.5 * (w * w * (2.0 * a + b) / 6.0) * (hi - td) - w * w * w * (3.0 * a + b) / 24.0;
        let (a, b) = (rlc_h3_int(lo, td, line.beta), rlc_h3_int(hi, td, line.beta));
        let h3 = 0.5 * (w * (a + b) / 2.0) * (hi - td) - w * w * (2.0 * a + b) / 6.0;
        // Second divided difference around point k. The waveforms are flat
        // before the first point, and end at the trial point.
        let second = |wave: &[f64], newest: f64| {
            let (t1, v1) = (tp[k], wave[k]);
            let (t0, v0) = if k > 0 {
                (tp[k - 1], wave[k - 1])
            } else {
                (t1, v1)
            };
            let (t2, v2) = if k < idx {
                (tp[k + 1], wave[k + 1])
            } else {
                (t, newest)
            };
            let before = if t1 > t0 { (v1 - v0) / (t1 - t0) } else { 0.0 };
            ((v2 - v1) / (t2 - t1) - before) / (t2 - t0)
        };
        let [(v1, i1), (v2, i2)] = new;
        line.admit * h3.abs() * (second(&s.v1, v1).abs() + second(&s.v2, v2).abs())
            + h2.abs() * (second(&s.i1, i1).abs() + second(&s.i2, i2).abs())
    }

    /// Record the accepted point `t` (`LTRAaccept`) and return the
    /// breakpoints the lines ask for.
    ///
    /// With `.options trytocompact` points are then dropped where straight
    /// lines between the others stay within COMPACTREL (of the waveform's
    /// peak) and COMPACTABS of every dropped one. ngspice only tests each
    /// new point against the last two (`LTRAstraightLineCheck`), so that a
    /// slow bend passes every time and its error has no limit.
    pub fn accept(&mut self, c: &Circuit, layout: &Layout, x: &[f64], t: f64) -> Vec<f64> {
        if self.lines.is_empty() {
            return Vec::new();
        }
        self.times.push(t);
        let n = self.times.len() - 1;
        let tp = &self.times;
        let opt = &c.options;
        let mut breaks = Vec::new();
        // `trytocompact`: whether the last point but one can be dropped,
        // for every waveform of every line.
        let mut straight = opt.try_to_compact && n >= 2;
        for s in &mut self.lines {
            let (line, ..) = line_of(c, s.e1);
            let (v1, i1) = port_values(c, layout, s.e1, x);
            let (v2, i2) = port_values(c, layout, s.e2, x);
            s.v1.push(v1);
            s.i1.push(i1);
            s.v2.push(v2);
            s.i2.push(i2);
            if opt.try_to_compact && n >= 2 {
                let waves = [&s.v1, &s.i1, &s.v2, &s.i2];
                for (win, w) in s.windows.iter_mut().zip(waves) {
                    let t = [tp[n - 2], tp[n - 1], tp[n]];
                    let w = [w[n - 2], w[n - 1], w[n]];
                    straight &= win.drop_middle(t, w, line.st_reltol, line.st_abstol);
                }
            }
            if n == 0 {
                continue;
            }
            let wave = |v: &[f64], i: &[f64], k: usize| (v[k] + i[k] * line.imped) * line.atten;
            let (a1, a2) = (wave(&s.v1, &s.i1, n), wave(&s.v1, &s.i1, n - 1));
            let (b1, b2) = (wave(&s.v2, &s.i2, n), wave(&s.v2, &s.i2, n - 1));
            // (ngspice's test of the waves changing at all is compiled
            // out: only a bend sets a breakpoint.)
            let a3 = if n < 2 { a2 } else { wave(&s.v1, &s.i1, n - 2) };
            let b3 = if n < 2 { b2 } else { wave(&s.v2, &s.i2, n - 2) };
            let d1 = (a1 - a2) / (tp[n] - tp[n - 1]);
            let d2 = if n < 2 {
                0.0
            } else {
                (a2 - a3) / (tp[n - 1] - tp[n - 2])
            };
            let d3 = (b1 - b2) / (tp[n] - tp[n - 1]);
            let d4 = if n < 2 {
                0.0
            } else {
                (b2 - b3) / (tp[n - 1] - tp[n - 2])
            };
            let check = |a: f64, b: f64, cc: f64| {
                a.max(b).max(cc) - a.min(b).min(cc)
                    >= (50.0 * (opt.reltol / 3.0 * (a + b + cc) + opt.abstol)).abs()
            };
            if (line.bends(d1, d2) && check(a1, a2, a3))
                || (line.bends(d3, d4) && check(b1, b2, b3))
            {
                breaks.push(tp[n - 1] + line.td);
            }
        }
        if opt.try_to_compact && !straight {
            for w in self.lines.iter_mut().flat_map(|s| &mut s.windows) {
                w.reset();
            }
        }
        if straight {
            self.times.remove(n - 1);
            for s in &mut self.lines {
                for w in [&mut s.v1, &mut s.i1, &mut s.v2, &mut s.i2] {
                    w.remove(n - 1);
                }
            }
        }
        breaks
    }
}

/// `g (v(p) - v(n))` in row `row`.
fn add_v(out: &mut Vec<(usize, usize, f64)>, row: usize, p: NodeId, n: NodeId, g: f64) {
    if let Some(j) = Layout::row(p) {
        out.push((row, j, g));
    }
    if let Some(j) = Layout::row(n) {
        out.push((row, j, -g));
    }
}

fn put<T>(out: &mut Vec<(usize, usize, T)>, r: usize, n: NodeId, v: T) {
    if let Some(j) = Layout::row(n) {
        out.push((r, j, v));
    }
}

/// The parts of the inputs that resemble a lossless line.
fn lossless_part(
    line: &LtraLine,
    tdover: bool,
    s: &LineState,
    (v1d, i1d, v2d, i2d): (f64, f64, f64, f64),
    in1: &mut f64,
    in2: &mut f64,
) {
    let [iv1, ii1, iv2, ii2] = s.init;
    if !tdover {
        *in1 += line.atten * (iv2 * line.admit + ii2);
        *in2 += line.atten * (iv1 * line.admit + ii1);
    } else {
        *in1 += line.atten * (v2d * line.admit + i2d);
        *in2 += line.atten * (v1d * line.admit + i1d);
    }
}

fn quad_interp(t: f64, t1: f64, t2: f64, t3: f64) -> Option<(f64, f64, f64)> {
    if t == t1 {
        return Some((1.0, 0.0, 0.0));
    }
    if t == t2 {
        return Some((0.0, 1.0, 0.0));
    }
    if t == t3 {
        return Some((0.0, 0.0, 1.0));
    }
    if t2 - t1 == 0.0 || t3 - t2 == 0.0 || t1 - t3 == 0.0 {
        return None;
    }
    let mut f1 = (t - t2) * (t - t3);
    let mut f2 = (t - t1) * (t - t3);
    let mut f3 = (t - t1) * (t - t2);
    f1 /= t1 - t2;
    f2 /= t2 - t1;
    f2 /= t2 - t3;
    f3 /= t2 - t3;
    f1 /= t1 - t3;
    f3 /= t1 - t3;
    Some((f1, f2, f3))
}

fn lin_interp(t: f64, t1: f64, t2: f64) -> Option<(f64, f64)> {
    if t1 == t2 {
        return None;
    }
    if t == t1 {
        return Some((1.0, 0.0));
    }
    if t == t2 {
        return Some((0.0, 1.0));
    }
    let x = (t - t1) / (t2 - t1);
    Some((1.0 - x, x))
}

/// Matrix entries of a port element that do not change during a
/// transient, and its DC entries (`dc`), as `(row, column, value)` with
/// `None` for the ground node.
pub(crate) fn fixed_entries(
    c: &Circuit,
    layout: &Layout,
    idx: usize,
    dc: bool,
) -> Vec<(usize, usize, f64)> {
    let e = &c.elements[idx];
    let ElementKind::Ltra {
        cp,
        cn,
        partner,
        first,
        ref line,
    } = e.kind
    else {
        unreachable!()
    };
    let k = layout.branch[idx].unwrap();
    let kp = layout.branch[partner].unwrap();
    let mut out = Vec::new();
    // KCL: the branch current leaves `pos` into the line.
    if let Some(i) = Layout::row(e.pos) {
        out.push((i, k, 1.0));
    }
    if let Some(j) = Layout::row(e.neg) {
        out.push((j, k, -1.0));
    }
    let gmin = c.options.gmin;
    if line.case == LtraCase::Rg {
        if first {
            put(&mut out, k, e.pos, 1.0);
            put(&mut out, k, e.neg, -1.0);
            put(&mut out, k, cp, -line.cosh);
            put(&mut out, k, cn, line.cosh);
            out.push((k, kp, (1.0 + gmin) * line.r_rs));
        } else {
            out.push((k, k, line.cosh));
            put(&mut out, k, e.pos, -(1.0 + gmin) * line.r_gs);
            put(&mut out, k, e.neg, (1.0 + gmin) * line.r_gs);
            out.push((k, kp, 1.0));
        }
        return out;
    }
    if dc {
        // A resistor R LEN from pos1 to pos2 (ngspice ignores the negative
        // terminals here).
        if first {
            out.push((k, k, 1.0));
            out.push((k, kp, 1.0));
        } else {
            put(&mut out, k, cp, 1.0);
            put(&mut out, k, e.pos, -1.0);
            out.push((k, kp, -line.r * line.len));
        }
        return out;
    }
    out.push((k, k, -1.0));
    if line.case != LtraCase::Rc {
        put(&mut out, k, e.pos, line.admit);
        put(&mut out, k, e.neg, -line.admit);
    }
    out
}

/// Every matrix position a port element may stamp.
pub(crate) fn pattern(c: &Circuit, layout: &Layout, idx: usize) -> Vec<(usize, usize)> {
    let e = &c.elements[idx];
    let ElementKind::Ltra {
        cp, cn, partner, ..
    } = e.kind
    else {
        unreachable!()
    };
    let k = layout.branch[idx].unwrap();
    let kp = layout.branch[partner].unwrap();
    let mut out = vec![(k, k), (k, kp)];
    for n in [e.pos, e.neg, cp, cn] {
        if let Some(j) = Layout::row(n) {
            out.push((k, j));
        }
    }
    for n in [e.pos, e.neg] {
        if let Some(j) = Layout::row(n) {
            out.push((j, k));
        }
    }
    out
}

/// Small-signal entries at angular frequency `omega` (`LTRAacLoad`):
/// `(row, column, value)` with complex values as `(re, im)`.
pub(crate) fn ac_entries(
    c: &Circuit,
    layout: &Layout,
    idx: usize,
    omega: f64,
) -> Vec<(usize, usize, (f64, f64))> {
    let e = &c.elements[idx];
    let ElementKind::Ltra {
        cp,
        cn,
        partner,
        ref line,
        ..
    } = e.kind
    else {
        unreachable!()
    };
    if line.case == LtraCase::Rg {
        return fixed_entries(c, layout, idx, true)
            .into_iter()
            .map(|(r, k, v)| (r, k, (v, 0.0)))
            .collect();
    }
    let (y0, lambda) = match line.case {
        LtraCase::Lc => ((line.admit, 0.0), (0.0, (line.l * line.c).sqrt() * omega)),
        LtraCase::Rlc => {
            let theta = 0.5 * (line.r / (omega * line.l)).atan();
            let z = (line.r * line.r + omega * omega * line.l * line.l).sqrt();
            let mag = (omega * line.c / z).sqrt();
            let y0 = (mag * theta.cos(), mag * theta.sin());
            let th2 = PI / 2.0 - theta;
            let mag2 = mag * z;
            (y0, (mag2 * th2.cos(), mag2 * th2.sin()))
        }
        LtraCase::Rc => {
            let y = (0.5 * omega * line.c_by_r).sqrt();
            let l = (0.5 * omega * line.r * line.c).sqrt();
            ((y, y), (l, l))
        }
        LtraCase::Rg => unreachable!(),
    };
    let (er, ei) = (-lambda.0 * line.len, -lambda.1 * line.len);
    let ex = (er.exp() * ei.cos(), er.exp() * ei.sin());
    let y0ex = (y0.0 * ex.0 - y0.1 * ex.1, y0.0 * ex.1 + y0.1 * ex.0);
    let k = layout.branch[idx].unwrap();
    let kp = layout.branch[partner].unwrap();
    let mut out = Vec::new();
    put(&mut out, k, e.pos, y0);
    put(&mut out, k, e.neg, (-y0.0, -y0.1));
    put(&mut out, k, cp, (-y0ex.0, -y0ex.1));
    put(&mut out, k, cn, y0ex);
    out.push((k, k, (-1.0, 0.0)));
    out.push((k, kp, (-ex.0, -ex.1)));
    if let Some(i) = Layout::row(e.pos) {
        out.push((i, k, (1.0, 0.0)));
    }
    if let Some(j) = Layout::row(e.neg) {
        out.push((j, k, (-1.0, 0.0)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erfc_values() {
        for (x, v) in [
            (0.1, 0.887_537_083_981_715),
            (1.0, 0.157_299_207_050_285_13),
            (3.0, 2.209_049_699_858_544e-5),
        ] {
            assert!(
                (erfc(x) - v).abs() < 1e-14 * v.max(1e-3),
                "{x}: {}",
                erfc(x)
            );
        }
    }
}
