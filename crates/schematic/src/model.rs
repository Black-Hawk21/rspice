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
}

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
            _ => return None,
        })
    }

    /// SPICE element letter, or `None` for ground.
    pub fn letter(&self) -> Option<char> {
        match self {
            Device::Resistor { .. } => Some('R'),
            Device::Capacitor { .. } => Some('C'),
            Device::Inductor { .. } => Some('L'),
            Device::Vsource { .. } => Some('V'),
            Device::Isource { .. } => Some('I'),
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
        }
    }

    /// Pin positions relative to the component origin, before rotation.
    pub fn local_pins(&self) -> &'static [Pt] {
        const TWO: [Pt; 2] = [Pt::new(0, -HALF_LEN), Pt::new(0, HALF_LEN)];
        const ONE: [Pt; 1] = [Pt::new(0, 0)];
        match self {
            Device::Ground => &ONE,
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

/// Transient analysis settings, emitted as `.tran TSTEP TSTOP [UIC]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TranSettings {
    pub tstep: String,
    pub tstop: String,
    #[serde(default)]
    pub uic: bool,
}

impl Default for TranSettings {
    fn default() -> Self {
        TranSettings {
            tstep: "10u".into(),
            tstop: "10m".into(),
            uic: false,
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
