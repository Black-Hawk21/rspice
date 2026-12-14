//! Editing operations on a schematic, independent of any GUI toolkit so they
//! can be unit tested: hit testing, placing, wiring, moving, deleting, undo.

use rspice_schematic::{Device, Pt, Schematic, Source};

/// A point in grid units, not snapped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GridPos {
    pub x: f32,
    pub y: f32,
}

impl GridPos {
    pub fn snapped(self) -> Pt {
        Pt::new(self.x.round() as i32, self.y.round() as i32)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Selection {
    Component(usize),
    Wire(usize),
    Label(usize),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tool {
    Select,
    Wire,
    Label,
    /// Place a part: `r c l v i` or `g` for ground.
    Place(char),
}

/// Rotate a float vector the same way as [`Pt::rotated`].
pub fn rotate(x: f32, y: f32, quarter_turns: u8) -> (f32, f32) {
    let (mut x, mut y) = (x, y);
    for _ in 0..quarter_turns % 4 {
        (x, y) = (-y, x);
    }
    (x, y)
}

/// Body outline of a device in local coordinates: (min, max) corners.
pub fn local_bounds(device: &Device) -> ((f32, f32), (f32, f32)) {
    match device {
        Device::Ground => ((-1.0, -0.2), (1.0, 1.4)),
        Device::Vsource { .. } | Device::Isource { .. } => ((-1.3, -2.0), (1.3, 2.0)),
        Device::Bjt { .. } => ((-2.0, -2.0), (0.5, 2.0)),
        Device::Mosfet { .. } => ((-2.0, -2.0), (1.0, 2.0)),
        _ => ((-0.8, -2.0), (0.8, 2.0)),
    }
}

/// Axis-aligned bounds of a placed component in grid units.
pub fn bounds(c: &rspice_schematic::Component) -> (GridPos, GridPos) {
    let ((x0, y0), (x1, y1)) = local_bounds(&c.device);
    let a = rotate(x0, y0, c.rotation);
    let b = rotate(x1, y1, c.rotation);
    (
        GridPos {
            x: c.pos.x as f32 + a.0.min(b.0),
            y: c.pos.y as f32 + a.1.min(b.1),
        },
        GridPos {
            x: c.pos.x as f32 + a.0.max(b.0),
            y: c.pos.y as f32 + a.1.max(b.1),
        },
    )
}

fn dist_to_segment(p: GridPos, a: Pt, b: Pt) -> f32 {
    let (ax, ay, bx, by) = (a.x as f32, a.y as f32, b.x as f32, b.y as f32);
    let (dx, dy) = (bx - ax, by - ay);
    let len2 = dx * dx + dy * dy;
    let t = if len2 == 0.0 {
        0.0
    } else {
        (((p.x - ax) * dx + (p.y - ay) * dy) / len2).clamp(0.0, 1.0)
    };
    let (cx, cy) = (ax + t * dx, ay + t * dy);
    ((p.x - cx).powi(2) + (p.y - cy).powi(2)).sqrt()
}

/// Approximate size of a label's text box, in grid units.
pub fn label_box(label: &rspice_schematic::Label) -> (GridPos, GridPos) {
    let w = 0.7 * label.name.chars().count().max(1) as f32 + 0.6;
    (
        GridPos {
            x: label.pos.x as f32,
            y: label.pos.y as f32 - 1.4,
        },
        GridPos {
            x: label.pos.x as f32 + w,
            y: label.pos.y as f32,
        },
    )
}

fn inside(p: GridPos, (lo, hi): (GridPos, GridPos)) -> bool {
    p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y
}

/// What is under the cursor: labels first, then wires, then components.
pub fn hit_test(s: &Schematic, p: GridPos) -> Option<Selection> {
    if let Some(i) = s.labels.iter().rposition(|l| inside(p, label_box(l))) {
        return Some(Selection::Label(i));
    }
    let wire = s
        .wires
        .iter()
        .enumerate()
        .map(|(i, w)| (i, dist_to_segment(p, w.a, w.b)))
        .filter(|&(_, d)| d < 0.35)
        .min_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((i, _)) = wire {
        return Some(Selection::Wire(i));
    }
    s.components
        .iter()
        .rposition(|c| inside(p, bounds(c)))
        .map(Selection::Component)
}

/// The two wires of a Manhattan route from `a` to `b`, horizontal first
/// unless `vertical_first`. Zero-length legs are left out.
pub fn route(a: Pt, b: Pt, vertical_first: bool) -> Vec<(Pt, Pt)> {
    let corner = if vertical_first {
        Pt::new(a.x, b.y)
    } else {
        Pt::new(b.x, a.y)
    };
    [(a, corner), (corner, b)]
        .into_iter()
        .filter(|(p, q)| p != q)
        .collect()
}

/// Whether something connectable (a pin or any point of a wire) is at `p`.
pub fn is_connection_point(s: &Schematic, p: Pt) -> bool {
    s.components.iter().any(|c| c.pins().contains(&p)) || s.wires.iter().any(|w| w.contains(p))
}

/// Short text for the value shown next to a symbol.
pub fn value_summary(device: &Device) -> String {
    match device {
        Device::Resistor { value } => value.clone(),
        Device::Capacitor { value, ic } | Device::Inductor { value, ic } => {
            if ic.trim().is_empty() {
                value.clone()
            } else {
                format!("{} IC={}", value, ic)
            }
        }
        Device::Vsource { source } | Device::Isource { source } => source_summary(source),
        Device::Ground => String::new(),
        Device::Diode { model } | Device::Bjt { model, .. } => model.name.clone(),
        Device::Mosfet { model, w, l, .. } => format!("{} {}/{}", model.name, w, l),
    }
}

pub fn source_summary(src: &Source) -> String {
    match src {
        Source::Dc { value } => value.clone(),
        Source::Pwl { points } => format!("PWL ({} points)", points.len()),
        _ => {
            // Keep it short next to the symbol; the full set is in the panel.
            let vals: Vec<&str> = src
                .params()
                .into_iter()
                .map(|(_, v)| v.trim())
                .filter(|v| !v.is_empty())
                .collect();
            let more = if vals.len() > 3 { " ..." } else { "" };
            let shown: Vec<&str> = vals.into_iter().take(3).collect();
            format!("{}({}{})", src.keyword(), shown.join(" "), more)
        }
    }
}

/// The editor's document: the schematic plus selection and undo history.
pub struct Document {
    pub sch: Schematic,
    pub selection: Option<Selection>,
    /// Last state recorded in the undo history.
    committed: Schematic,
    undo: Vec<Schematic>,
    redo: Vec<Schematic>,
    /// State at the last save, to show unsaved changes.
    saved: Schematic,
}

impl Document {
    pub fn new(sch: Schematic) -> Self {
        Document {
            committed: sch.clone(),
            saved: sch.clone(),
            sch,
            selection: None,
            undo: Vec::new(),
            redo: Vec::new(),
        }
    }

    /// Record the current state as one undo step if it changed. The GUI
    /// calls this when no drag or text edit is in progress, so a whole drag
    /// or a whole typed value is undone at once.
    pub fn commit(&mut self) {
        if self.sch != self.committed {
            let prev = std::mem::replace(&mut self.committed, self.sch.clone());
            self.undo.push(prev);
            self.redo.clear();
            if self.undo.len() > 200 {
                self.undo.remove(0);
            }
        }
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty() || self.sch != self.committed
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    pub fn undo(&mut self) {
        self.commit();
        if let Some(prev) = self.undo.pop() {
            self.redo.push(std::mem::replace(&mut self.sch, prev));
            self.committed = self.sch.clone();
            self.fix_selection();
        }
    }

    pub fn redo(&mut self) {
        if let Some(next) = self.redo.pop() {
            self.undo.push(std::mem::replace(&mut self.sch, next));
            self.committed = self.sch.clone();
            self.fix_selection();
        }
    }

    pub fn is_modified(&self) -> bool {
        self.sch != self.saved
    }

    pub fn mark_saved(&mut self) {
        self.saved = self.sch.clone();
    }

    fn fix_selection(&mut self) {
        let ok = match self.selection {
            Some(Selection::Component(i)) => i < self.sch.components.len(),
            Some(Selection::Wire(i)) => i < self.sch.wires.len(),
            Some(Selection::Label(i)) => i < self.sch.labels.len(),
            None => true,
        };
        if !ok {
            self.selection = None;
        }
    }

    pub fn place(&mut self, letter: char, pos: Pt, rotation: u8) -> usize {
        let device = Device::default_for(letter).expect("known part letter");
        let i = self.sch.add(device, pos, rotation);
        self.selection = Some(Selection::Component(i));
        i
    }

    pub fn add_label(&mut self, pos: Pt) -> usize {
        let name = (1..)
            .map(|n| format!("net{}", n))
            .find(|n| {
                !self
                    .sch
                    .labels
                    .iter()
                    .any(|l| l.name.eq_ignore_ascii_case(n))
            })
            .unwrap();
        self.sch.label(pos, &name);
        let i = self.sch.labels.len() - 1;
        self.selection = Some(Selection::Label(i));
        i
    }

    /// Add the wires of a route from `a` to `b`.
    pub fn add_route(&mut self, a: Pt, b: Pt, vertical_first: bool) {
        for (p, q) in route(a, b, vertical_first) {
            self.sch.wire(p, q);
        }
    }

    pub fn delete_selected(&mut self) {
        match self.selection.take() {
            Some(Selection::Component(i)) => {
                self.sch.components.remove(i);
            }
            Some(Selection::Wire(i)) => {
                self.sch.wires.remove(i);
            }
            Some(Selection::Label(i)) => {
                self.sch.labels.remove(i);
            }
            None => {}
        }
    }

    /// After the model of component `i` was edited, give every other part
    /// using the same model name the same parameters, so a model is edited
    /// in one place like a library entry.
    pub fn sync_model(&mut self, i: usize) {
        let Some(model) = self.sch.components[i].device.model().cloned() else {
            return;
        };
        let kind = self.sch.components[i].device.model_type();
        for (k, c) in self.sch.components.iter_mut().enumerate() {
            if k != i && c.device.model_type() == kind {
                if let Some(m) = c.device.model_mut() {
                    if m.name.trim().eq_ignore_ascii_case(model.name.trim()) {
                        m.params = model.params.clone();
                    }
                }
            }
        }
    }

    pub fn rotate_selected(&mut self) {
        if let Some(Selection::Component(i)) = self.selection {
            let c = &mut self.sch.components[i];
            c.rotation = (c.rotation + 1) % 4;
        }
    }

    /// Wire ends attached to the pins of component `i`, as (wire, end) with
    /// end 0 = `a`, 1 = `b`. They follow the component when it is dragged.
    pub fn attached_wire_ends(&self, i: usize) -> Vec<(usize, u8)> {
        let pins = self.sch.components[i].pins();
        let mut out = Vec::new();
        for (w, wire) in self.sch.wires.iter().enumerate() {
            if pins.contains(&wire.a) {
                out.push((w, 0));
            }
            if pins.contains(&wire.b) {
                out.push((w, 1));
            }
        }
        out
    }

    /// Move the selection by `d` grid units; `attached` (from
    /// [`Document::attached_wire_ends`]) stretch along with a component.
    pub fn move_selected(&mut self, d: Pt, attached: &[(usize, u8)]) {
        if d == Pt::new(0, 0) {
            return;
        }
        match self.selection {
            Some(Selection::Component(i)) => {
                self.sch.components[i].pos = self.sch.components[i].pos + d;
                for &(w, end) in attached {
                    if let Some(wire) = self.sch.wires.get_mut(w) {
                        let p = if end == 0 { &mut wire.a } else { &mut wire.b };
                        *p = *p + d;
                    }
                }
            }
            Some(Selection::Wire(i)) => {
                let w = &mut self.sch.wires[i];
                w.a = w.a + d;
                w.b = w.b + d;
            }
            Some(Selection::Label(i)) => {
                self.sch.labels[i].pos = self.sch.labels[i].pos + d;
            }
            None => {}
        }
    }

    /// Remove wires that a drag shrank to nothing.
    pub fn drop_empty_wires(&mut self) {
        let before = self.sch.wires.len();
        self.sch.wires.retain(|w| w.a != w.b);
        if self.sch.wires.len() != before {
            if let Some(Selection::Wire(_)) = self.selection {
                self.selection = None;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rspice_schematic::export;

    fn gp(x: f32, y: f32) -> GridPos {
        GridPos { x, y }
    }

    #[test]
    fn routes_are_manhattan() {
        let r = route(Pt::new(0, 0), Pt::new(3, 4), false);
        assert_eq!(
            r,
            vec![
                (Pt::new(0, 0), Pt::new(3, 0)),
                (Pt::new(3, 0), Pt::new(3, 4))
            ]
        );
        assert_eq!(route(Pt::new(0, 0), Pt::new(0, 4), false).len(), 1);
        assert_eq!(
            route(Pt::new(0, 0), Pt::new(3, 4), true)[0].1,
            Pt::new(0, 4)
        );
    }

    #[test]
    fn hit_testing() {
        let mut d = Document::new(Schematic::default());
        d.place('r', Pt::new(0, 0), 1); // horizontal, pins at (2,0) and (-2,0)
        d.sch.wire(Pt::new(2, 0), Pt::new(2, 5));
        d.add_label(Pt::new(2, 5));
        assert_eq!(
            hit_test(&d.sch, gp(0.3, 0.2)),
            Some(Selection::Component(0))
        );
        assert_eq!(hit_test(&d.sch, gp(0.0, 1.5)), None);
        assert_eq!(hit_test(&d.sch, gp(2.1, 3.0)), Some(Selection::Wire(0)));
        assert_eq!(hit_test(&d.sch, gp(2.5, 4.5)), Some(Selection::Label(0)));
    }

    #[test]
    fn drawing_a_circuit_gives_the_expected_netlist() {
        // What a user does with the mouse: place V1, R1, C1, ground, wire it up.
        let mut d = Document::new(Schematic::default());
        d.place('v', Pt::new(0, 0), 0);
        d.place('r', Pt::new(4, -4), 3);
        d.place('c', Pt::new(8, 0), 0);
        d.place('g', Pt::new(0, 2), 0);
        d.add_route(Pt::new(0, -2), Pt::new(2, -4), true);
        d.add_route(Pt::new(6, -4), Pt::new(8, -2), false);
        d.add_route(Pt::new(8, 2), Pt::new(0, 2), false);
        let l = d.add_label(Pt::new(8, -4));
        d.sch.labels[l].name = "out".into();
        let text = export(&d.sch).netlist.unwrap();
        assert!(text.contains("V1 n1 0 DC 1\n"), "{}", text);
        assert!(text.contains("R1 n1 out 1k\n"), "{}", text);
        assert!(text.contains("C1 out 0 1u\n"), "{}", text);
    }

    #[test]
    fn dragging_a_part_keeps_it_wired() {
        let mut d = Document::new(Schematic::default());
        d.place('r', Pt::new(0, 0), 0);
        d.place('g', Pt::new(0, 6), 0);
        d.sch.wire(Pt::new(0, 2), Pt::new(0, 6));
        d.sch.wire(Pt::new(0, -2), Pt::new(5, -2));
        d.selection = Some(Selection::Component(0));
        let attached = d.attached_wire_ends(0);
        assert_eq!(attached.len(), 2);
        let before = export(&d.sch).connectivity.component_nets;
        d.move_selected(Pt::new(3, 1), &attached);
        assert_eq!(export(&d.sch).connectivity.component_nets, before);
    }

    #[test]
    fn transistors_place_and_share_models() {
        let mut d = Document::new(Schematic::default());
        let q1 = d.place('q', Pt::new(0, 0), 0);
        let q2 = d.place('q', Pt::new(10, 0), 0);
        let m1 = d.place('m', Pt::new(20, 0), 0);
        assert_eq!(d.sch.components[q2].name, "Q2");
        assert_eq!(d.sch.components[m1].name, "M1");
        assert_eq!(d.sch.components[m1].pins().len(), 4);
        d.sch.components[q1].device.model_mut().unwrap().params[1].1 = "42".into();
        d.sync_model(q1);
        assert_eq!(
            d.sch.components[q2].device.model().unwrap().params[1].1,
            "42"
        );
        // Hit testing covers the base lead.
        assert_eq!(
            hit_test(&d.sch, gp(-1.5, 0.1)),
            Some(Selection::Component(q1))
        );
    }

    #[test]
    fn undo_redo() {
        let mut d = Document::new(Schematic::default());
        d.place('r', Pt::new(0, 0), 0);
        d.commit();
        d.sch.components[0].name = "Rx".into(); // typing, not yet committed
        d.undo(); // undoes the rename
        assert_eq!(d.sch.components[0].name, "R1");
        d.undo(); // undoes the placement
        assert!(d.sch.components.is_empty());
        assert_eq!(d.selection, None);
        d.redo();
        d.redo();
        assert_eq!(d.sch.components[0].name, "Rx");
        assert!(!d.can_redo());
    }
}
