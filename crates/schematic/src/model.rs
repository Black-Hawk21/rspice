//! Schematic data model: components, wires and net labels on an integer grid.
//!
//! Everything here is plain data. It is what the editor manipulates and what
//! is saved to `.rsch` files (JSON); [`crate::export`] turns it into a netlist.

use serde::{Deserialize, Serialize};

/// A point on the schematic grid. `y` grows downwards, as on screen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct Pt {
    pub x: i32,
    pub y: i32,
}

impl Pt {
    pub const fn new(x: i32, y: i32) -> Self {
        Pt { x, y }
    }

    /// Rotate about the origin by `quarter_turns` x 90 degrees clockwise (on screen).
    pub fn rotated(self, quarter_turns: u8) -> Pt {
        let mut p = self;
        for _ in 0..quarter_turns % 4 {
            p = Pt::new(-p.y, p.x);
        }
        p
    }
}

impl std::ops::Add for Pt {
    type Output = Pt;
    fn add(self, o: Pt) -> Pt {
        Pt::new(self.x + o.x, self.y + o.y)
    }
}

impl std::ops::Sub for Pt {
    type Output = Pt;
    fn sub(self, o: Pt) -> Pt {
        Pt::new(self.x - o.x, self.y - o.y)
    }
}

/// Half the pin-to-pin length of a two-terminal symbol, in grid units.
pub const HALF_LEN: i32 = 2;

/// Waveform of an independent source. Parameters are kept as the text the
/// user typed (SPICE numbers such as `1k` or `2.5u`); an empty string means
/// "not given" and is only allowed for trailing optional parameters.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "lowercase")]
pub enum Source {
    Dc {
        value: String,
    },
    /// `PULSE(V1 V2 TD TR TF PW PER)`
    Pulse {
        v1: String,
        v2: String,
        td: String,
        tr: String,
        tf: String,
        pw: String,
        per: String,
    },
    /// `SIN(VO VA FREQ TD THETA PHASE)`
    Sin {
        vo: String,
        va: String,
        freq: String,
        td: String,
        theta: String,
        phase: String,
    },
    /// `EXP(V1 V2 TD1 TAU1 TD2 TAU2)`
    Exp {
        v1: String,
        v2: String,
        td1: String,
        tau1: String,
        td2: String,
        tau2: String,
    },
    /// `PWL(T1 V1 T2 V2 ...)`
    Pwl {
        points: Vec<(String, String)>,
    },
}

impl Source {
    pub fn dc(v: &str) -> Source {
        Source::Dc { value: v.into() }
    }

    /// SPICE keyword of this waveform.
    pub fn keyword(&self) -> &'static str {
        match self {
            Source::Dc { .. } => "DC",
            Source::Pulse { .. } => "PULSE",
            Source::Sin { .. } => "SIN",
            Source::Exp { .. } => "EXP",
            Source::Pwl { .. } => "PWL",
        }
    }

    /// Default waveform of the given kind, used when the user switches type.
    pub fn default_of(keyword: &str) -> Source {
        let s = |v: &str| v.to_string();
        match keyword {
            "PULSE" => Source::Pulse {
                v1: s("0"),
                v2: s("1"),
                td: s("0"),
                tr: s("1u"),
                tf: s("1u"),
                pw: s("0.5m"),
                per: s("1m"),
            },
            "SIN" => Source::Sin {
                vo: s("0"),
                va: s("1"),
                freq: s("1k"),
                td: s(""),
                theta: s(""),
                phase: s(""),
            },
            "EXP" => Source::Exp {
                v1: s("0"),
                v2: s("1"),
                td1: s("0"),
                tau1: s("100u"),
                td2: s("1m"),
                tau2: s("100u"),
            },
            "PWL" => Source::Pwl {
                points: vec![(s("0"), s("0")), (s("1m"), s("1"))],
            },
            _ => Source::dc("1"),
        }
    }

    /// Named parameters in SPICE order (empty for PWL, which is a point list).
    pub fn params(&self) -> Vec<(&'static str, &String)> {
        match self {
            Source::Dc { value } => vec![("value", value)],
            Source::Pulse {
                v1,
                v2,
                td,
                tr,
                tf,
                pw,
                per,
            } => vec![
                ("V1", v1),
                ("V2", v2),
                ("TD", td),
                ("TR", tr),
                ("TF", tf),
                ("PW", pw),
                ("PER", per),
            ],
            Source::Sin {
                vo,
                va,
                freq,
                td,
                theta,
                phase,
            } => vec![
                ("VO", vo),
                ("VA", va),
                ("FREQ", freq),
                ("TD", td),
                ("THETA", theta),
                ("PHASE", phase),
            ],
            Source::Exp {
                v1,
                v2,
                td1,
                tau1,
                td2,
                tau2,
            } => vec![
                ("V1", v1),
                ("V2", v2),
                ("TD1", td1),
                ("TAU1", tau1),
                ("TD2", td2),
                ("TAU2", tau2),
            ],
            Source::Pwl { .. } => vec![],
        }
    }

    /// Mutable access to the same parameters as [`Source::params`].
    pub fn params_mut(&mut self) -> Vec<(&'static str, &mut String)> {
        match self {
            Source::Dc { value } => vec![("value", value)],
            Source::Pulse {
                v1,
                v2,
                td,
                tr,
                tf,
                pw,
                per,
            } => vec![
                ("V1", v1),
                ("V2", v2),
                ("TD", td),
                ("TR", tr),
                ("TF", tf),
                ("PW", pw),
                ("PER", per),
            ],
            Source::Sin {
                vo,
                va,
                freq,
                td,
                theta,
                phase,
            } => vec![
                ("VO", vo),
                ("VA", va),
                ("FREQ", freq),
                ("TD", td),
                ("THETA", theta),
                ("PHASE", phase),
            ],
            Source::Exp {
                v1,
                v2,
                td1,
                tau1,
                td2,
                tau2,
            } => vec![
                ("V1", v1),
                ("V2", v2),
                ("TD1", td1),
                ("TAU1", tau1),
                ("TD2", td2),
                ("TAU2", tau2),
            ],
            Source::Pwl { .. } => vec![],
        }
    }

    /// Number of leading parameters that must be given.
    pub fn required(&self) -> usize {
        match self {
            Source::Dc { .. } => 1,
            _ => 2,
        }
    }
}

/// What a component is, with its electrical parameters.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "lowercase")]
pub enum Device {
    Resistor {
        value: String,
    },
    Capacitor {
        value: String,
        /// Initial voltage (`IC=`); empty for none.
        #[serde(default)]
        ic: String,
    },
    Inductor {
        value: String,
        /// Initial current (`IC=`); empty for none.
        #[serde(default)]
        ic: String,
    },
    /// Pin 1 is `+`.
    Vsource {
        source: Source,
    },
    /// Current flows from pin 1 through the source to pin 2 (SPICE convention).
    Isource {
        source: Source,
    },
    /// Ties its single pin to node `0`.
    Ground,
    /// Pins: anode, cathode.
    Diode {
        model: Model,
    },
    /// Pins: collector, base, emitter.
    Bjt {
        #[serde(default)]
        pnp: bool,
        model: Model,
    },
    /// Pins: drain, gate, source, bulk.
    Mosfet {
        #[serde(default)]
        pmos: bool,
        w: String,
        l: String,
        model: Model,
    },
}

/// A `.model` card: its name and `PARAM=VALUE` pairs as typed. Parts that
/// name the same model must give it the same parameters.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Model {
    pub name: String,
    #[serde(default)]
    pub params: Vec<(String, String)>,
}

impl Model {
    fn new(name: &str, params: &[(&str, &str)]) -> Model {
        Model {
            name: name.into(),
            params: params
                .iter()
                .map(|&(k, v)| (k.to_string(), v.to_string()))
                .collect(),
        }
    }

    /// The editor's starting model for each device kind.
    pub fn default_diode() -> Model {
        Model::new(
            "dmod",
            &[("IS", "1e-14"), ("N", "1"), ("CJO", "2p"), ("TT", "5n")],
        )
    }

    pub fn default_bjt(pnp: bool) -> Model {
        if pnp {
            Model::new("qpnp", &[("IS", "1e-15"), ("BF", "100"), ("VAF", "100")])
        } else {
            Model::new("qnpn", &[("IS", "1e-15"), ("BF", "100"), ("VAF", "100")])
        }
    }

    /// A BSIM3v3.3 (LEVEL=49) starting model for a 0.35 um process.
    pub fn default_bsim3(pmos: bool) -> Model {
        if pmos {
            Model::new(
                "pbsim3",
                &[
                    ("LEVEL", "49"),
                    ("VERSION", "3.3"),
                    ("TOX", "7.6n"),
                    ("VTH0", "-0.62"),
                    ("U0", "130"),
                    ("CGSO", "0.28n"),
                    ("CGDO", "0.28n"),
                    ("CJ", "1.1m"),
                ],
            )
        } else {
            Model::new(
                "nbsim3",
                &[
                    ("LEVEL", "49"),
                    ("VERSION", "3.3"),
                    ("TOX", "7.6n"),
                    ("VTH0", "0.52"),
                    ("U0", "420"),
                    ("CGSO", "0.25n"),
                    ("CGDO", "0.25n"),
                    ("CJ", "0.9m"),
                ],
            )
        }
    }

    /// Whether the card selects BSIM3 (LEVEL 8 or 49).
    pub fn is_bsim3(&self) -> bool {
        self.params.iter().any(|(k, v)| {
            k.trim().eq_ignore_ascii_case("level")
                && matches!(v.trim().parse::<f64>(), Ok(l) if l == 8.0 || l == 49.0)
        })
    }

    pub fn default_mos(pmos: bool) -> Model {
        if pmos {
            Model::new(
                "pmos1",
                &[("VTO", "-0.8"), ("KP", "50u"), ("LAMBDA", "0.05")],
            )
        } else {
            Model::new(
                "nmos1",
                &[("VTO", "0.7"), ("KP", "110u"), ("LAMBDA", "0.04")],
            )
        }
    }
}

/// Commonly used `.model` parameters, offered by the editor.
pub const DIODE_PARAMS: &[&str] = &[
    "IS", "N", "RS", "CJO", "VJ", "M", "TT", "BV", "IBV", "FC", "KF", "AF",
];
pub const BJT_PARAMS: &[&str] = &[
    "IS", "BF", "BR", "NF", "NR", "VAF", "VAR", "IKF", "IKR", "ISE", "NE", "ISC", "NC", "RB",
    "RBM", "IRB", "RC", "RE", "CJE", "VJE", "MJE", "CJC", "VJC", "MJC", "XCJC", "TF", "XTF", "VTF",
    "ITF", "TR", "FC", "KF", "AF",
];
/// BSIM3 (LEVEL=49) parameters offered for MOSFETs whose model is BSIM3.
pub const BSIM3_PARAMS: &[&str] = &[
    "VERSION", "TOX", "NCH", "XJ", "VTH0", "K1", "K2", "K3", "DVT0", "DVT1", "DVT2", "U0", "UA",
    "UB", "UC", "VSAT", "A0", "AGS", "A1", "A2", "KETA", "RDSW", "PRWG", "PRWB", "WR", "LINT",
    "WINT", "DWG", "DWB", "VOFF", "NFACTOR", "CIT", "CDSC", "ETA0", "ETAB", "DSUB", "PCLM",
    "PDIBLC1", "PDIBLC2", "DROUT", "PSCBE1", "PSCBE2", "PVAG", "DELTA", "ALPHA0", "BETA0", "NGATE",
    "RSH", "MOBMOD", "CAPMOD", "XPART", "CGSO", "CGDO", "CGBO", "CJ", "MJ", "PB", "CJSW", "MJSW",
    "PBSW", "JS", "TNOM", "KT1", "UTE", "NOIMOD", "KF", "AF",
];
pub const MOS_PARAMS: &[&str] = &[
    "VTO", "KP", "GAMMA", "PHI", "LAMBDA", "TOX", "UO", "LD", "CGSO", "CGDO", "CGBO", "CBD", "CBS",
    "CJ", "MJ", "CJSW", "MJSW", "PB", "IS", "JS", "FC",
];

impl Device {
    /// Default device for a SPICE element letter (`r c l v i`) or `g` for ground.
    pub fn default_for(letter: char) -> Option<Device> {
        Some(match letter.to_ascii_lowercase() {
            'r' => Device::Resistor { value: "1k".into() },
            'c' => Device::Capacitor {
                value: "1u".into(),
                ic: String::new(),
            },
            'l' => Device::Inductor {
                value: "1m".into(),
                ic: String::new(),
            },
            'v' => Device::Vsource {
                source: Source::dc("1"),
            },
            'i' => Device::Isource {
                source: Source::dc("1m"),
            },
            'g' => Device::Ground,
            'd' => Device::Diode {
                model: Model::default_diode(),
            },
            'q' | 'p' => Device::Bjt {
                pnp: letter == 'p',
                model: Model::default_bjt(letter == 'p'),
            },
            'n' | 'm' => Device::Mosfet {
                pmos: letter == 'm',
                w: "10u".into(),
                l: "1u".into(),
                model: Model::default_mos(letter == 'm'),
            },
            _ => return None,
        })
    }

    /// The device's `.model` card, if it has one.
    pub fn model(&self) -> Option<&Model> {
        match self {
            Device::Diode { model } | Device::Bjt { model, .. } | Device::Mosfet { model, .. } => {
                Some(model)
            }
            _ => None,
        }
    }

    pub fn model_mut(&mut self) -> Option<&mut Model> {
        match self {
            Device::Diode { model } | Device::Bjt { model, .. } | Device::Mosfet { model, .. } => {
                Some(model)
            }
            _ => None,
        }
    }

    /// SPICE model type keyword (`D`, `NPN`, `PNP`, `NMOS`, `PMOS`).
    pub fn model_type(&self) -> Option<&'static str> {
        Some(match self {
            Device::Diode { .. } => "D",
            Device::Bjt { pnp: false, .. } => "NPN",
            Device::Bjt { pnp: true, .. } => "PNP",
            Device::Mosfet { pmos: false, .. } => "NMOS",
            Device::Mosfet { pmos: true, .. } => "PMOS",
            _ => return None,
        })
    }

    /// Names of the pins, in netlist order.
    pub fn pin_names(&self) -> &'static [&'static str] {
        match self {
            Device::Ground => &["gnd"],
            Device::Vsource { .. } => &["+", "-"],
            Device::Diode { .. } => &["anode", "cathode"],
            Device::Bjt { .. } => &["collector", "base", "emitter"],
            Device::Mosfet { .. } => &["drain", "gate", "source", "bulk"],
            _ => &["1", "2"],
        }
    }

    /// SPICE element letter, or `None` for ground.
    pub fn letter(&self) -> Option<char> {
        match self {
            Device::Resistor { .. } => Some('R'),
            Device::Capacitor { .. } => Some('C'),
            Device::Inductor { .. } => Some('L'),
            Device::Vsource { .. } => Some('V'),
            Device::Isource { .. } => Some('I'),
            Device::Diode { .. } => Some('D'),
            Device::Bjt { .. } => Some('Q'),
            Device::Mosfet { .. } => Some('M'),
            Device::Ground => None,
        }
    }

    pub fn display_name(&self) -> &'static str {
        match self {
            Device::Resistor { .. } => "Resistor",
            Device::Capacitor { .. } => "Capacitor",
            Device::Inductor { .. } => "Inductor",
            Device::Vsource { .. } => "Voltage source",
            Device::Isource { .. } => "Current source",
            Device::Ground => "Ground",
            Device::Diode { .. } => "Diode",
            Device::Bjt { pnp: false, .. } => "NPN transistor",
            Device::Bjt { pnp: true, .. } => "PNP transistor",
            Device::Mosfet { pmos: false, .. } => "NMOS transistor",
            Device::Mosfet { pmos: true, .. } => "PMOS transistor",
        }
    }

    /// Pin positions relative to the component origin, before rotation.
    pub fn local_pins(&self) -> &'static [Pt] {
        const TWO: [Pt; 2] = [Pt::new(0, -HALF_LEN), Pt::new(0, HALF_LEN)];
        const ONE: [Pt; 1] = [Pt::new(0, 0)];
        // Collector / drain on top, emitter / source below, base / gate to
        // the left, bulk to the right.
        // PNP and PMOS are drawn the other way up (emitter / source on top),
        // as is conventional, so pins keep their netlist order.
        const NPN: [Pt; 3] = [Pt::new(0, -2), Pt::new(-2, 0), Pt::new(0, 2)];
        const PNP: [Pt; 3] = [Pt::new(0, 2), Pt::new(-2, 0), Pt::new(0, -2)];
        const NMOS: [Pt; 4] = [Pt::new(0, -2), Pt::new(-2, 0), Pt::new(0, 2), Pt::new(1, 0)];
        const PMOS: [Pt; 4] = [Pt::new(0, 2), Pt::new(-2, 0), Pt::new(0, -2), Pt::new(1, 0)];
        match self {
            Device::Ground => &ONE,
            Device::Bjt { pnp: false, .. } => &NPN,
            Device::Bjt { pnp: true, .. } => &PNP,
            Device::Mosfet { pmos: false, .. } => &NMOS,
            Device::Mosfet { pmos: true, .. } => &PMOS,
            _ => &TWO,
        }
    }
}

/// A placed symbol.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Component {
    /// SPICE element name, e.g. `R1`. Unused for ground.
    #[serde(default)]
    pub name: String,
    pub pos: Pt,
    /// Clockwise quarter turns, 0 to 3. At 0 the symbol is vertical with pin 1 on top.
    #[serde(default)]
    pub rotation: u8,
    #[serde(flatten)]
    pub device: Device,
}

impl Component {
    pub fn new(name: &str, device: Device, pos: Pt, rotation: u8) -> Self {
        Component {
            name: name.into(),
            pos,
            rotation: rotation % 4,
            device,
        }
    }

    /// Absolute pin positions, pin 1 first.
    pub fn pins(&self) -> Vec<Pt> {
        self.device
            .local_pins()
            .iter()
            .map(|p| self.pos + p.rotated(self.rotation))
            .collect()
    }
}

/// A straight wire segment between two grid points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Wire {
    pub a: Pt,
    pub b: Pt,
}

impl Wire {
    pub fn new(a: Pt, b: Pt) -> Self {
        Wire { a, b }
    }

    /// Whether `p` lies on the segment, endpoints included.
    pub fn contains(&self, p: Pt) -> bool {
        let (a, b) = (self.a, self.b);
        let cross =
            (b.x - a.x) as i64 * (p.y - a.y) as i64 - (b.y - a.y) as i64 * (p.x - a.x) as i64;
        cross == 0
            && p.x >= a.x.min(b.x)
            && p.x <= a.x.max(b.x)
            && p.y >= a.y.min(b.y)
            && p.y <= a.y.max(b.y)
    }

    /// Whether `p` lies on the segment strictly between its endpoints.
    pub fn contains_interior(&self, p: Pt) -> bool {
        p != self.a && p != self.b && self.contains(p)
    }
}

/// A net name attached to whatever is at `pos`. Labels with the same name
/// are connected; `0` or `gnd` means ground.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Label {
    pub pos: Pt,
    pub name: String,
}

/// Integration method of the transient analysis (`.options method=`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum IntegrationMethod {
    /// Trapezoidal rule, the SPICE default.
    #[default]
    Trap,
    /// Gear (backward differentiation) up to order [`TranSettings::maxord`].
    Gear,
}

/// Transient analysis settings, emitted as `.tran TSTEP TSTOP [0 TMAX]
/// [UIC]`, preceded by `.options method=gear maxord=N reltol=X` when any
/// of those differs from the default.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TranSettings {
    pub tstep: String,
    pub tstop: String,
    #[serde(default)]
    pub uic: bool,
    /// Largest time step (TMAX); empty for the simulator's default (the
    /// smaller of TSTEP and TSTOP / 50).
    #[serde(default)]
    pub tmax: String,
    #[serde(default)]
    pub method: IntegrationMethod,
    /// Highest Gear order, 1 to 6 (2 is the default and what ngspice uses);
    /// ignored for trapezoidal.
    #[serde(default = "default_maxord")]
    pub maxord: u32,
    /// Relative tolerance (RELTOL) of the time-step control and Newton
    /// iterations; empty for the default 1e-3.
    #[serde(default)]
    pub reltol: String,
}

fn default_maxord() -> u32 {
    2
}

impl Default for TranSettings {
    fn default() -> Self {
        TranSettings {
            tstep: "10u".into(),
            tstop: "10m".into(),
            uic: false,
            tmax: String::new(),
            method: IntegrationMethod::Trap,
            maxord: default_maxord(),
            reltol: String::new(),
        }
    }
}

/// File format version written to `.rsch` files.
pub const FORMAT_VERSION: u32 = 1;

/// A whole schematic.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Schematic {
    #[serde(default = "format_version")]
    pub version: u32,
    #[serde(default)]
    pub title: String,
    #[serde(default)]
    pub components: Vec<Component>,
    #[serde(default)]
    pub wires: Vec<Wire>,
    #[serde(default)]
    pub labels: Vec<Label>,
    #[serde(default)]
    pub tran: TranSettings,
}

fn format_version() -> u32 {
    FORMAT_VERSION
}

impl Default for Schematic {
    fn default() -> Self {
        Schematic {
            version: FORMAT_VERSION,
            title: "Untitled".into(),
            components: Vec::new(),
            wires: Vec::new(),
            labels: Vec::new(),
            tran: TranSettings::default(),
        }
    }
}

impl Schematic {
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("schematic serializes")
    }

    pub fn from_json(text: &str) -> Result<Schematic, String> {
        let s: Schematic = serde_json::from_str(text).map_err(|e| e.to_string())?;
        if s.version > FORMAT_VERSION {
            return Err(format!(
                "file format version {} is newer than this program supports ({})",
                s.version, FORMAT_VERSION
            ));
        }
        Ok(s)
    }

    /// First free name `<letter><n>` (e.g. `R3`), case-insensitively.
    pub fn next_name(&self, letter: char) -> String {
        let letter = letter.to_ascii_uppercase();
        (1..)
            .map(|n| format!("{}{}", letter, n))
            .find(|cand| {
                !self
                    .components
                    .iter()
                    .any(|c| c.name.eq_ignore_ascii_case(cand))
            })
            .unwrap()
    }

    /// Add a component with an automatically chosen name; returns its index.
    pub fn add(&mut self, device: Device, pos: Pt, rotation: u8) -> usize {
        let name = device
            .letter()
            .map(|l| self.next_name(l))
            .unwrap_or_default();
        self.components
            .push(Component::new(&name, device, pos, rotation));
        self.components.len() - 1
    }

    /// Add a wire; zero-length wires are ignored.
    pub fn wire(&mut self, a: Pt, b: Pt) {
        if a != b {
            self.wires.push(Wire::new(a, b));
        }
    }

    pub fn label(&mut self, pos: Pt, name: &str) {
        self.labels.push(Label {
            pos,
            name: name.into(),
        });
    }

    /// Rotate the whole sheet about the origin, then shift it by `offset`.
    pub fn transform(&mut self, rotation: u8, offset: Pt) {
        for c in &mut self.components {
            c.pos = c.pos.rotated(rotation) + offset;
            c.rotation = (c.rotation + rotation) % 4;
        }
        for w in &mut self.wires {
            w.a = w.a.rotated(rotation) + offset;
            w.b = w.b.rotated(rotation) + offset;
        }
        for l in &mut self.labels {
            l.pos = l.pos.rotated(rotation) + offset;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotation_is_clockwise_on_screen() {
        // Up (negative y) turns to the right.
        assert_eq!(Pt::new(0, -2).rotated(1), Pt::new(2, 0));
        assert_eq!(Pt::new(0, -2).rotated(2), Pt::new(0, 2));
        assert_eq!(Pt::new(0, -2).rotated(4), Pt::new(0, -2));
    }

    #[test]
    fn wire_contains() {
        let w = Wire::new(Pt::new(0, 0), Pt::new(4, 0));
        assert!(w.contains(Pt::new(2, 0)));
        assert!(w.contains_interior(Pt::new(2, 0)));
        assert!(!w.contains_interior(Pt::new(4, 0)));
        assert!(!w.contains(Pt::new(5, 0)));
        assert!(!w.contains(Pt::new(2, 1)));
        let d = Wire::new(Pt::new(0, 0), Pt::new(4, 4));
        assert!(d.contains(Pt::new(2, 2)));
        assert!(!d.contains(Pt::new(2, 1)));
    }

    #[test]
    fn names_and_json() {
        let mut s = Schematic::default();
        s.add(Device::default_for('r').unwrap(), Pt::new(0, 0), 0);
        s.add(Device::default_for('r').unwrap(), Pt::new(4, 0), 1);
        s.add(Device::Ground, Pt::new(0, 4), 0);
        assert_eq!(s.components[1].name, "R2");
        assert_eq!(s.components[1].pins(), vec![Pt::new(6, 0), Pt::new(2, 0)]);
        let back = Schematic::from_json(&s.to_json()).unwrap();
        assert_eq!(back, s);
    }
}
