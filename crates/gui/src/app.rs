//! The editor window: menus, tool bar, canvas, property panel, results plot.
//!
//! The simulator is only ever reached through the netlist text produced by
//! `rspice_schematic::export`, exactly as if the user had saved the netlist
//! and run `rspice` on it.

use crate::editor::{self, Document, GridPos, Selection, Tool};
use crate::symbols;
use eframe::egui::{
    self, Align2, Color32, FontId, Key, Modifiers, PointerButton, Pos2, Rect, Sense, Stroke, Vec2,
};
use rspice::analysis::tran::TranStats;
use rspice::analysis::Waveforms;
use rspice_schematic::value::parse_spice_number;
use rspice_schematic::{
    export, Device, Export, IntegrationMethod, Model, Pt, Schematic, Severity, Source, Subject,
    BJT_PARAMS, BSIM3_PARAMS, DIODE_PARAMS, MOS_PARAMS,
};
use std::collections::BTreeSet;
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver};

const WIRE: Color32 = Color32::from_rgb(90, 200, 120);
const PART: Color32 = Color32::from_rgb(220, 220, 225);
const SELECTED: Color32 = Color32::from_rgb(255, 210, 60);
const HIGHLIGHT: Color32 = Color32::from_rgb(140, 255, 170);
const ERROR: Color32 = Color32::from_rgb(255, 90, 90);
const WARNING: Color32 = Color32::from_rgb(255, 165, 60);
const LABEL: Color32 = Color32::from_rgb(110, 200, 255);
const TEXT: Color32 = Color32::from_rgb(170, 170, 180);

pub const EXAMPLES: [(&str, &str); 8] = [
    (
        "RC step response",
        include_str!("../../schematic/examples/rc_step.rsch"),
    ),
    (
        "Series RLC ringing",
        include_str!("../../schematic/examples/rlc_series.rsch"),
    ),
    (
        "Current source into RC",
        include_str!("../../schematic/examples/isrc_rc.rsch"),
    ),
    (
        "LC tank (UIC)",
        include_str!("../../schematic/examples/lc_tank_uic.rsch"),
    ),
    (
        "Diode rectifier",
        include_str!("../../schematic/examples/diode_rectifier.rsch"),
    ),
    (
        "BJT switch",
        include_str!("../../schematic/examples/bjt_switch.rsch"),
    ),
    (
        "CMOS inverter",
        include_str!("../../schematic/examples/cmos_inverter_step.rsch"),
    ),
    (
        "BSIM3 CMOS inverter",
        include_str!("../../schematic/examples/bsim3_inverter_step.rsch"),
    ),
];

/// (part code, tool bar name, shortcut text, key, with Shift)
const PARTS: [(char, &str, &str, Key, bool); 11] = [
    ('r', "Resistor", "R", Key::R, false),
    ('c', "Capacitor", "C", Key::C, false),
    ('l', "Inductor", "L", Key::L, false),
    ('v', "Voltage source", "V", Key::V, false),
    ('i', "Current source", "I", Key::I, false),
    ('g', "Ground", "G", Key::G, false),
    ('d', "Diode", "D", Key::D, false),
    ('q', "NPN", "Q", Key::Q, false),
    ('p', "PNP", "Shift+Q", Key::Q, true),
    ('n', "NMOS", "M", Key::M, false),
    ('m', "PMOS", "Shift+M", Key::M, true),
];

/// Canvas view: grid point at the centre and pixels per grid unit.
struct View {
    center: (f32, f32),
    zoom: f32,
}

impl View {
    fn to_screen(&self, rect: Rect, x: f32, y: f32) -> Pos2 {
        rect.center() + Vec2::new(x - self.center.0, y - self.center.1) * self.zoom
    }
    fn pt(&self, rect: Rect, p: Pt) -> Pos2 {
        self.to_screen(rect, p.x as f32, p.y as f32)
    }
    fn to_grid(&self, rect: Rect, pos: Pos2) -> GridPos {
        let d = (pos - rect.center()) / self.zoom;
        GridPos {
            x: d.x + self.center.0,
            y: d.y + self.center.1,
        }
    }
}

struct Drag {
    last: Pt,
    attached: Vec<(usize, u8)>,
}

enum SimState {
    Idle,
    Running(Receiver<Result<(Waveforms, TranStats), String>>),
}

#[derive(Clone)]
enum Pending {
    New,
    Open,
    Example(usize),
    Quit,
}

pub struct App {
    doc: Document,
    path: Option<PathBuf>,
    tool: Tool,
    place_rotation: u8,
    wire_start: Option<Pt>,
    wire_vertical_first: bool,
    view: View,
    drag: Option<Drag>,
    export: Export,
    exported: Schematic,
    sim: SimState,
    results: Option<Waveforms>,
    sim_error: Option<String>,
    shown: BTreeSet<String>,
    status: String,
    pending: Option<Pending>,
    allow_close: bool,
    focus_name: bool,
    title: String,
}

impl App {
    pub fn new(path: Option<PathBuf>) -> Self {
        let mut app = App {
            doc: Document::new(Schematic::default()),
            path: None,
            tool: Tool::Select,
            place_rotation: 0,
            wire_start: None,
            wire_vertical_first: false,
            view: View {
                center: (0.0, 0.0),
                zoom: 20.0,
            },
            drag: None,
            export: export(&Schematic::default()),
            exported: Schematic::default(),
            sim: SimState::Idle,
            results: None,
            sim_error: None,
            shown: BTreeSet::new(),
            status: "Pick a part from the tool bar (or press its key: R, C, L, V, I, G, D, Q, M), then click on the sheet.".into(),
            pending: None,
            allow_close: false,
            focus_name: false,
            title: String::new(),
        };
        if let Some(p) = path {
            app.load(p);
        }
        app
    }

    // ----- documents -----------------------------------------------------

    fn set_document(&mut self, sch: Schematic, path: Option<PathBuf>) {
        self.doc = Document::new(sch);
        self.path = path;
        self.results = None;
        self.sim_error = None;
        self.wire_start = None;
        self.drag = None;
        self.fit_view();
    }

    fn load(&mut self, path: PathBuf) {
        match std::fs::read_to_string(&path)
            .map_err(|e| e.to_string())
            .and_then(|t| Schematic::from_json(&t))
        {
            Ok(s) => {
                self.status = format!("Opened {}", path.display());
                self.set_document(s, Some(path));
            }
            Err(e) => self.status = format!("Could not open {}: {}", path.display(), e),
        }
    }

    fn save(&mut self, save_as: bool) {
        let path = match (&self.path, save_as) {
            (Some(p), false) => Some(p.clone()),
            _ => rfd::FileDialog::new()
                .add_filter("rspice schematic", &["rsch"])
                .set_file_name(format!("{}.rsch", file_stem(&self.doc.sch.title)))
                .save_file(),
        };
        let Some(path) = path else { return };
        match std::fs::write(&path, self.doc.sch.to_json() + "\n") {
            Ok(()) => {
                self.doc.mark_saved();
                self.status = format!("Saved {}", path.display());
                self.path = Some(path);
            }
            Err(e) => self.status = format!("Could not save {}: {}", path.display(), e),
        }
    }

    fn export_netlist(&mut self) {
        let Some(text) = self.export.netlist.clone() else {
            self.status = "Fix the errors listed under Problems before exporting.".into();
            return;
        };
        let stem = self
            .path
            .as_ref()
            .and_then(|p| p.file_stem())
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| file_stem(&self.doc.sch.title));
        if let Some(path) = rfd::FileDialog::new()
            .add_filter("SPICE netlist", &["cir", "sp", "net"])
            .set_file_name(format!("{}.cir", stem))
            .save_file()
        {
            self.status = match std::fs::write(&path, text) {
                Ok(()) => format!("Netlist written to {}", path.display()),
                Err(e) => format!("Could not write {}: {}", path.display(), e),
            };
        }
    }

    /// Run `action` now, or ask first if that would lose unsaved changes.
    fn request(&mut self, action: Pending, ctx: &egui::Context) {
        if self.doc.is_modified() {
            self.pending = Some(action);
        } else {
            self.perform(action, ctx);
        }
    }

    fn perform(&mut self, action: Pending, ctx: &egui::Context) {
        match action {
            Pending::New => {
                self.set_document(Schematic::default(), None);
                self.status = "New schematic.".into();
            }
            Pending::Open => {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("rspice schematic", &["rsch"])
                    .pick_file()
                {
                    self.load(p);
                }
            }
            Pending::Example(k) => {
                let s = Schematic::from_json(EXAMPLES[k].1).expect("bundled example");
                self.set_document(s, None);
                self.status = format!("Loaded example: {}", EXAMPLES[k].0);
            }
            Pending::Quit => {
                self.allow_close = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }

    fn fit_view(&mut self) {
        let s = &self.doc.sch;
        let mut pts: Vec<Pt> = s.components.iter().flat_map(|c| c.pins()).collect();
        pts.extend(s.wires.iter().flat_map(|w| [w.a, w.b]));
        pts.extend(s.labels.iter().map(|l| l.pos));
        if pts.is_empty() {
            self.view.center = (0.0, 0.0);
            return;
        }
        let (x0, x1) = (
            pts.iter().map(|p| p.x).min().unwrap(),
            pts.iter().map(|p| p.x).max().unwrap(),
        );
        let (y0, y1) = (
            pts.iter().map(|p| p.y).min().unwrap(),
            pts.iter().map(|p| p.y).max().unwrap(),
        );
        self.view.center = ((x0 + x1) as f32 / 2.0, (y0 + y1) as f32 / 2.0);
        let span = ((x1 - x0).max(y1 - y0) as f32 + 8.0).max(1.0);
        self.view.zoom = (600.0 / span).clamp(6.0, 30.0);
    }

    // ----- simulation ----------------------------------------------------

    fn run_simulation(&mut self, ctx: &egui::Context) {
        let Some(text) = self.export.netlist.clone() else {
            self.status = "Fix the errors listed under Problems before simulating.".into();
            return;
        };
        let (tx, rx) = channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            // What `rspice deck.cir` does (the deck's only analysis is
            // .tran), keeping the step counts for the status line.
            let result = rspice::netlist::parse(&text)
                .map_err(|e| format!("netlist {}", e))
                .and_then(|c| {
                    rspice::analysis::tran::transient_with_stats(&c).map_err(|e| e.to_string())
                });
            let _ = tx.send(result);
            ctx.request_repaint();
        });
        self.sim = SimState::Running(rx);
        self.status = "Simulating...".into();
    }

    fn poll_simulation(&mut self) {
        let SimState::Running(rx) = &self.sim else {
            return;
        };
        let Ok(result) = rx.try_recv() else { return };
        self.sim = SimState::Idle;
        match result {
            Ok((w, stats)) => {
                let rejected = stats.rejected_lte + stats.rejected_newton;
                self.status = format!(
                    "Simulation done: {} time points ({} steps redone, highest order {}), {} signals.",
                    w.time.len(),
                    rejected,
                    stats.max_order,
                    w.names.len()
                );
                // Keep the user's choice of signals where it still applies;
                // otherwise show the labelled node voltages (or all of them).
                self.shown.retain(|s| w.names.contains(s));
                if self.shown.is_empty() {
                    let labelled: BTreeSet<String> = self
                        .doc
                        .sch
                        .labels
                        .iter()
                        .map(|l| format!("v({})", l.name.trim().to_ascii_lowercase()))
                        .filter(|n| w.names.contains(n))
                        .collect();
                    self.shown = if labelled.is_empty() {
                        w.names
                            .iter()
                            .filter(|n| n.starts_with("v("))
                            .cloned()
                            .collect()
                    } else {
                        labelled
                    };
                }
                self.results = Some(w);
                self.sim_error = None;
            }
            Err(e) => {
                self.status = "Simulation failed.".into();
                self.sim_error = Some(e);
            }
        }
    }

    // ----- input ---------------------------------------------------------

    fn set_tool(&mut self, tool: Tool) {
        if tool != self.tool {
            self.place_rotation = 0;
        }
        self.tool = tool;
        self.wire_start = None;
        if tool != Tool::Select {
            self.doc.selection = None;
        }
    }

    fn shortcuts(&mut self, ctx: &egui::Context) {
        let cmd = |key| ctx.input_mut(|i| i.consume_key(Modifiers::COMMAND, key));
        if cmd(Key::S) {
            self.save(false);
        }
        if cmd(Key::O) {
            self.request(Pending::Open, ctx);
        }
        if cmd(Key::N) {
            self.request(Pending::New, ctx);
        }
        if ctx.input_mut(|i| i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::Z))
            || cmd(Key::Y)
        {
            self.doc.redo();
        }
        if cmd(Key::Z) {
            self.doc.undo();
        }
        if ctx.input_mut(|i| i.consume_key(Modifiers::NONE, Key::F5)) {
            self.run_simulation(ctx);
        }
        if ctx.egui_wants_keyboard_input() {
            return;
        }
        let key = |k| ctx.input_mut(|i| i.consume_key(Modifiers::NONE, k));
        // Shifted shortcuts first, in case a plain one also matches Shift.
        let ordered = PARTS
            .iter()
            .filter(|p| p.4)
            .chain(PARTS.iter().filter(|p| !p.4));
        for &(letter, _, _, k, shift) in ordered {
            let mods = if shift {
                Modifiers::SHIFT
            } else {
                Modifiers::NONE
            };
            if ctx.input_mut(|i| i.consume_key(mods, k)) {
                self.set_tool(Tool::Place(letter));
            }
        }
        if key(Key::W) {
            self.set_tool(Tool::Wire);
        }
        if key(Key::N) {
            self.set_tool(Tool::Label);
        }
        if key(Key::Escape) {
            if self.wire_start.is_some() {
                self.wire_start = None;
            } else {
                self.set_tool(Tool::Select);
                self.doc.selection = None;
            }
        }
        if key(Key::Space) {
            match self.tool {
                Tool::Place(_) => self.place_rotation = (self.place_rotation + 1) % 4,
                Tool::Wire => self.wire_vertical_first = !self.wire_vertical_first,
                _ => self.doc.rotate_selected(),
            }
        }
        if key(Key::Delete) || key(Key::Backspace) {
            self.doc.delete_selected();
        }
        if key(Key::F) {
            self.fit_view();
        }
    }

    // ----- panels --------------------------------------------------------

    fn menu_bar(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        egui::MenuBar::new().ui(ui, |ui| {
            ui.menu_button("File", |ui| {
                if ui.button("New            Ctrl+N").clicked() {
                    self.request(Pending::New, &ctx);
                }
                if ui.button("Open...        Ctrl+O").clicked() {
                    self.request(Pending::Open, &ctx);
                }
                ui.menu_button("Open example", |ui| {
                    for (k, (name, _)) in EXAMPLES.iter().enumerate() {
                        if ui.button(*name).clicked() {
                            self.request(Pending::Example(k), &ctx);
                        }
                    }
                });
                ui.separator();
                if ui.button("Save           Ctrl+S").clicked() {
                    self.save(false);
                }
                if ui.button("Save as...").clicked() {
                    self.save(true);
                }
                if ui
                    .add_enabled(
                        self.export.netlist.is_some(),
                        egui::Button::new("Export netlist..."),
                    )
                    .clicked()
                {
                    self.export_netlist();
                }
                ui.separator();
                if ui.button("Quit").clicked() {
                    self.request(Pending::Quit, &ctx);
                }
            });
            ui.menu_button("Edit", |ui| {
                if ui
                    .add_enabled(self.doc.can_undo(), egui::Button::new("Undo   Ctrl+Z"))
                    .clicked()
                {
                    self.doc.undo();
                }
                if ui
                    .add_enabled(self.doc.can_redo(), egui::Button::new("Redo   Ctrl+Y"))
                    .clicked()
                {
                    self.doc.redo();
                }
                ui.separator();
                let has_sel = self.doc.selection.is_some();
                if ui
                    .add_enabled(has_sel, egui::Button::new("Rotate   Space"))
                    .clicked()
                {
                    self.doc.rotate_selected();
                }
                if ui
                    .add_enabled(has_sel, egui::Button::new("Delete   Del"))
                    .clicked()
                {
                    self.doc.delete_selected();
                }
            });
            ui.menu_button("View", |ui| {
                if ui.button("Fit to window   F").clicked() {
                    self.fit_view();
                }
            });
            ui.menu_button("Help", |ui| {
                ui.label(HELP);
            });
        });
    }

    fn tool_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            let mut tool = self.tool;
            ui.selectable_value(&mut tool, Tool::Select, "Select (Esc)");
            ui.selectable_value(&mut tool, Tool::Wire, "Wire (W)");
            ui.selectable_value(&mut tool, Tool::Label, "Net label (N)");
            ui.separator();
            for (letter, name, key, _, _) in PARTS {
                ui.selectable_value(
                    &mut tool,
                    Tool::Place(letter),
                    format!("{} ({})", name, key),
                );
            }
            if tool != self.tool {
                self.set_tool(tool);
            }
            ui.separator();
            let running = matches!(self.sim, SimState::Running(_));
            let can_run = self.export.netlist.is_some() && !running;
            if ui
                .add_enabled(
                    can_run,
                    egui::Button::new(if running { "Running..." } else { "Run (F5)" }),
                )
                .clicked()
            {
                self.run_simulation(ui.ctx());
            }
        });
    }

    fn properties(&mut self, ui: &mut egui::Ui) {
        match self.doc.selection {
            Some(Selection::Component(i)) => self.component_properties(ui, i),
            Some(Selection::Label(i)) => {
                ui.heading("Net label");
                let r = ui.horizontal(|ui| {
                    ui.label("Name");
                    ui.text_edit_singleline(&mut self.doc.sch.labels[i].name)
                });
                if std::mem::take(&mut self.focus_name) {
                    r.inner.request_focus();
                }
                ui.small("Labels with the same name are connected. Use 0 or gnd for ground.");
                if ui.button("Delete").clicked() {
                    self.doc.delete_selected();
                }
            }
            Some(Selection::Wire(i)) => {
                ui.heading("Wire");
                if let Some(&n) = self.export.connectivity.wire_nets.get(i) {
                    ui.label(format!("Net: {}", self.export.connectivity.net_names[n]));
                }
                if ui.button("Delete").clicked() {
                    self.doc.delete_selected();
                }
            }
            None => {
                ui.heading("Sheet");
                ui.small("Select a part, wire or label to edit it.");
            }
        }
        ui.separator();
        egui::CollapsingHeader::new("Simulation settings")
            .default_open(true)
            .show(ui, |ui| {
                let s = &mut self.doc.sch;
                egui::Grid::new("sim").num_columns(2).show(ui, |ui| {
                    ui.label("Title");
                    ui.text_edit_singleline(&mut s.title);
                    ui.end_row();
                    ui.label("Time step");
                    number_edit(ui, &mut s.tran.tstep, false);
                    ui.end_row();
                    ui.label("Stop time");
                    number_edit(ui, &mut s.tran.tstop, false);
                    ui.end_row();
                    ui.label("Max step")
                        .on_hover_text("TMAX: the time step adapts to the waveform but never exceeds this. Empty: the smaller of the time step and stop time / 50.");
                    number_edit(ui, &mut s.tran.tmax, true);
                    ui.end_row();
                    ui.label("Integration");
                    egui::ComboBox::from_id_salt("method")
                        .selected_text(match s.tran.method {
                            IntegrationMethod::Trap => "Trapezoidal",
                            IntegrationMethod::Gear => "Gear",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut s.tran.method, IntegrationMethod::Trap, "Trapezoidal");
                            ui.selectable_value(&mut s.tran.method, IntegrationMethod::Gear, "Gear");
                        });
                    ui.end_row();
                    if s.tran.method == IntegrationMethod::Gear {
                        ui.label("Max order")
                            .on_hover_text("Highest Gear order. Orders above 2 take fewer steps on smooth waveforms; the simulator stays at 2 on oscillations.");
                        ui.add(egui::DragValue::new(&mut s.tran.maxord).range(1..=6));
                        ui.end_row();
                    }
                    ui.label("Rel. tolerance")
                        .on_hover_text("RELTOL: accuracy of the time-step control and Newton iterations. Empty: 1e-3.");
                    number_edit(ui, &mut s.tran.reltol, true);
                    ui.end_row();
                });
                ui.checkbox(&mut s.tran.uic, "Use initial conditions (UIC)");
            });
    }

    fn component_properties(&mut self, ui: &mut egui::Ui, i: usize) {
        let comp = &mut self.doc.sch.components[i];
        ui.heading(comp.device.display_name());
        egui::Grid::new("props").num_columns(2).show(ui, |ui| {
            if comp.device != Device::Ground {
                ui.label("Name");
                ui.text_edit_singleline(&mut comp.name);
                ui.end_row();
            }
            match &mut comp.device {
                Device::Resistor { value } => {
                    ui.label("Resistance");
                    number_edit(ui, value, false);
                    ui.end_row();
                }
                Device::Capacitor { value, ic } | Device::Inductor { value, ic } => {
                    ui.label("Value");
                    number_edit(ui, value, false);
                    ui.end_row();
                    ui.label("IC");
                    number_edit(ui, ic, true);
                    ui.end_row();
                }
                Device::Vsource { source } | Device::Isource { source } => {
                    ui.label("Waveform");
                    let mut kw = source.keyword();
                    egui::ComboBox::from_id_salt("wave")
                        .selected_text(kw)
                        .show_ui(ui, |ui| {
                            for k in ["DC", "PULSE", "SIN", "EXP", "PWL"] {
                                ui.selectable_value(&mut kw, k, k);
                            }
                        });
                    if kw != source.keyword() {
                        *source = Source::default_of(kw);
                    }
                    ui.end_row();
                    let required = source.required();
                    for (k, (name, v)) in source.params_mut().into_iter().enumerate() {
                        ui.label(name);
                        number_edit(ui, v, k >= required);
                        ui.end_row();
                    }
                }
                Device::Bjt { pnp, model } => {
                    ui.label("Type");
                    let mut p = *pnp;
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut p, false, "NPN");
                        ui.selectable_value(&mut p, true, "PNP");
                    });
                    if p != *pnp {
                        *pnp = p;
                        *model = Model::default_bjt(p);
                    }
                    ui.end_row();
                }
                Device::Mosfet { pmos, w, l, model } => {
                    ui.label("Type");
                    let mut p = *pmos;
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut p, false, "NMOS");
                        ui.selectable_value(&mut p, true, "PMOS");
                    });
                    let bsim3 = model.is_bsim3();
                    if p != *pmos {
                        *pmos = p;
                        *model = if bsim3 {
                            Model::default_bsim3(p)
                        } else {
                            Model::default_mos(p)
                        };
                    }
                    ui.end_row();
                    ui.label("Model");
                    let mut b = bsim3;
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut b, false, "Level 1");
                        ui.selectable_value(&mut b, true, "BSIM3");
                    })
                    .response
                    .on_hover_text("Level 1 (Shichman-Hodges) or BSIM3v3.3 (LEVEL=49)");
                    if b != bsim3 {
                        *model = if b {
                            Model::default_bsim3(*pmos)
                        } else {
                            Model::default_mos(*pmos)
                        };
                    }
                    ui.end_row();
                    ui.label("W");
                    number_edit(ui, w, false);
                    ui.end_row();
                    ui.label("L");
                    number_edit(ui, l, false);
                    ui.end_row();
                }
                Device::Ground | Device::Diode { .. } => {}
            }
        });
        if comp.device.model().is_some() {
            let known: &[&str] = match comp.device {
                Device::Diode { .. } => DIODE_PARAMS,
                Device::Bjt { .. } => BJT_PARAMS,
                Device::Mosfet { ref model, .. } if model.is_bsim3() => BSIM3_PARAMS,
                _ => MOS_PARAMS,
            };
            let kind = comp.device.model_type().unwrap_or("");
            let model = comp.device.model_mut().unwrap();
            let before = model.clone();
            ui.separator();
            ui.horizontal(|ui| {
                ui.strong(format!(".model ({})", kind));
                ui.text_edit_singleline(&mut model.name);
            });
            let mut remove = None;
            for (k, (name, value)) in model.params.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(name).desired_width(70.0));
                    number_edit(ui, value, false);
                    if ui.small_button("x").clicked() {
                        remove = Some(k);
                    }
                });
            }
            if let Some(k) = remove {
                model.params.remove(k);
            }
            let missing: Vec<&str> = known
                .iter()
                .copied()
                .filter(|p| !model.params.iter().any(|(n, _)| n.eq_ignore_ascii_case(p)))
                .collect();
            egui::ComboBox::from_id_salt("addparam")
                .selected_text("+ parameter")
                .show_ui(ui, |ui| {
                    for p in missing {
                        if ui.selectable_label(false, p).clicked() {
                            model.params.push((p.to_string(), String::new()));
                        }
                    }
                });
            ui.small("Parts that use the same model name share these parameters.");
            if *model != before {
                self.doc.sync_model(i);
            }
        }
        let comp = &mut self.doc.sch.components[i];
        if let Device::Vsource {
            source: Source::Pwl { points },
        }
        | Device::Isource {
            source: Source::Pwl { points },
        } = &mut comp.device
        {
            let mut remove = None;
            egui::Grid::new("pwl").num_columns(3).show(ui, |ui| {
                ui.label("time");
                ui.label("value");
                ui.end_row();
                for (k, (t, v)) in points.iter_mut().enumerate() {
                    number_edit(ui, t, false);
                    number_edit(ui, v, false);
                    if ui.small_button("x").clicked() {
                        remove = Some(k);
                    }
                    ui.end_row();
                }
            });
            if let Some(k) = remove {
                points.remove(k);
            }
            if ui.button("+ point").clicked() {
                let last = points.last().cloned().unwrap_or_default();
                points.push(last);
            }
        }
        match comp.device {
            Device::Vsource { .. } => {
                ui.small("Pin 1 (+) is the end marked +.");
            }
            Device::Isource { .. } => {
                ui.small("Current flows through the source in the direction of the arrow.");
            }
            _ => {}
        }
        ui.horizontal(|ui| {
            if ui.button("Rotate (Space)").clicked() {
                self.doc.rotate_selected();
            }
            if ui.button("Delete (Del)").clicked() {
                self.doc.delete_selected();
            }
        });
    }

    fn problems_and_netlist(&mut self, ui: &mut egui::Ui) {
        let diags = &self.export.diagnostics;
        let errors = diags
            .iter()
            .filter(|d| d.severity == Severity::Error)
            .count();
        let warnings = diags.len() - errors;
        let header = if diags.is_empty() {
            "Problems (none)".to_string()
        } else {
            format!("Problems ({})", count_text(errors, warnings))
        };
        egui::CollapsingHeader::new(header)
            .id_salt("problems")
            .default_open(true)
            .show(ui, |ui| {
                let mut select = None;
                for d in diags {
                    let (icon, color) = match d.severity {
                        Severity::Error => ("Error:", ERROR),
                        Severity::Warning => ("Warning:", WARNING),
                    };
                    let text = egui::RichText::new(format!("{} {}", icon, d.message)).color(color);
                    if ui
                        .add(egui::Label::new(text).sense(Sense::click()))
                        .clicked()
                    {
                        select = Some(d.subject);
                    }
                }
                match select {
                    Some(Subject::Component(i)) => {
                        self.doc.selection = Some(Selection::Component(i))
                    }
                    Some(Subject::Wire(i)) => self.doc.selection = Some(Selection::Wire(i)),
                    Some(Subject::Label(i)) => self.doc.selection = Some(Selection::Label(i)),
                    _ => {}
                }
            });
        egui::CollapsingHeader::new("Netlist")
            .default_open(true)
            .show(ui, |ui| match self.export.netlist.clone() {
                Some(text) => {
                    ui.horizontal(|ui| {
                        if ui.button("Copy").clicked() {
                            ui.ctx().copy_text(text.clone());
                        }
                        if ui.button("Export...").clicked() {
                            self.export_netlist();
                        }
                    });
                    egui::ScrollArea::both()
                        .id_salt("netlist")
                        .max_height(260.0)
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(egui::RichText::new(&text).monospace()).extend(),
                            );
                        });
                }
                None => {
                    ui.colored_label(ERROR, "No netlist until the errors above are fixed.");
                }
            });
    }

    fn results_panel(&mut self, ui: &mut egui::Ui) {
        if let Some(e) = &self.sim_error {
            ui.colored_label(ERROR, format!("Simulation failed: {}", e));
        }
        let Some(w) = &self.results else { return };
        ui.horizontal_top(|ui| {
            egui::ScrollArea::vertical()
                .id_salt("signals")
                .max_width(170.0)
                .show(ui, |ui| {
                    ui.set_min_width(150.0);
                    ui.strong("Signals");
                    for name in &w.names {
                        let mut on = self.shown.contains(name);
                        if ui.checkbox(&mut on, name).changed() {
                            if on {
                                self.shown.insert(name.clone());
                            } else {
                                self.shown.remove(name);
                            }
                        }
                    }
                });
            ui.separator();
            egui_plot::Plot::new("results")
                .legend(egui_plot::Legend::default())
                .x_axis_label("time")
                .x_axis_formatter(|m, _| format!("{}s", eng(m.value)))
                .show(ui, |pui| {
                    for (k, name) in w.names.iter().enumerate() {
                        if self.shown.contains(name) {
                            let pts: Vec<[f64; 2]> = w
                                .time
                                .iter()
                                .zip(&w.data[k])
                                .map(|(&t, &v)| [t, v])
                                .collect();
                            pui.line(egui_plot::Line::new(name.clone(), pts));
                        }
                    }
                });
        });
    }

    // ----- canvas --------------------------------------------------------

    fn canvas(&mut self, ui: &mut egui::Ui) {
        let (rect, resp) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 0.0, Color32::from_rgb(24, 26, 30));

        // Zoom about the cursor, pan with the middle or right button.
        if let Some(hover) = resp.hover_pos() {
            let (scroll, pinch) = ui.input(|i| (i.smooth_scroll_delta().y, i.zoom_delta()));
            let factor = (scroll * 0.002).exp() * pinch;
            if factor != 1.0 {
                let before = self.view.to_grid(rect, hover);
                self.view.zoom = (self.view.zoom * factor).clamp(3.0, 80.0);
                let after = self.view.to_grid(rect, hover);
                self.view.center.0 += before.x - after.x;
                self.view.center.1 += before.y - after.y;
            }
        }
        if resp.dragged_by(PointerButton::Middle) || resp.dragged_by(PointerButton::Secondary) {
            let d = resp.drag_delta() / self.view.zoom;
            self.view.center.0 -= d.x;
            self.view.center.1 -= d.y;
        }

        let hover = resp.hover_pos().map(|p| self.view.to_grid(rect, p));
        let snapped = hover.map(GridPos::snapped);

        // Primary button.
        match self.tool {
            Tool::Select => {
                if resp.drag_started_by(PointerButton::Primary) {
                    let origin = ui
                        .input(|i| i.pointer.press_origin())
                        .unwrap_or(rect.center());
                    let g = self.view.to_grid(rect, origin);
                    self.doc.selection = editor::hit_test(&self.doc.sch, g);
                    if self.doc.selection.is_some() {
                        let attached = match self.doc.selection {
                            Some(Selection::Component(i)) => self.doc.attached_wire_ends(i),
                            _ => Vec::new(),
                        };
                        self.drag = Some(Drag {
                            last: g.snapped(),
                            attached,
                        });
                    }
                }
                if let (Some(drag), Some(p)) = (&mut self.drag, snapped) {
                    if resp.dragged_by(PointerButton::Primary) {
                        let d = p - drag.last;
                        drag.last = p;
                        let attached = drag.attached.clone();
                        self.doc.move_selected(d, &attached);
                    }
                }
                if resp.drag_stopped() && self.drag.take().is_some() {
                    self.doc.drop_empty_wires();
                }
                if resp.clicked() {
                    self.doc.selection = hover.and_then(|g| editor::hit_test(&self.doc.sch, g));
                }
                if resp.double_clicked() {
                    if let Some(Selection::Label(_)) = self.doc.selection {
                        self.focus_name = true;
                    }
                }
            }
            Tool::Place(letter) => {
                if let (true, Some(p)) = (resp.clicked(), snapped) {
                    self.doc.place(letter, p, self.place_rotation);
                }
            }
            Tool::Wire => {
                if let (true, Some(p)) = (resp.clicked(), snapped) {
                    match self.wire_start {
                        None => self.wire_start = Some(p),
                        Some(start) if start == p => self.wire_start = None,
                        Some(start) => {
                            // Ending on something connectable finishes the wire.
                            let ends = editor::is_connection_point(&self.doc.sch, p);
                            self.doc.add_route(start, p, self.wire_vertical_first);
                            self.wire_start = if ends { None } else { Some(p) };
                        }
                    }
                }
                if resp.secondary_clicked() || resp.double_clicked() {
                    self.wire_start = None;
                }
            }
            Tool::Label => {
                if let (true, Some(p)) = (resp.clicked(), snapped) {
                    self.doc.add_label(p);
                    self.focus_name = true;
                    self.set_tool(Tool::Select);
                    self.doc.selection = Some(Selection::Label(self.doc.sch.labels.len() - 1));
                }
            }
        }
        if resp.hovered() {
            ui.ctx().set_cursor_icon(match self.tool {
                Tool::Select if self.drag.is_some() => egui::CursorIcon::Grabbing,
                Tool::Select => egui::CursorIcon::Default,
                _ => egui::CursorIcon::Crosshair,
            });
        }

        self.refresh_export();
        self.draw(&painter, rect, snapped);
    }

    fn refresh_export(&mut self) {
        if self.doc.sch != self.exported {
            self.export = export(&self.doc.sch);
            self.exported = self.doc.sch.clone();
        }
    }

    fn draw(&self, painter: &egui::Painter, rect: Rect, cursor: Option<Pt>) {
        let v = &self.view;
        let sch = &self.doc.sch;
        let conn = &self.export.connectivity;
        let z = v.zoom;
        let width = (z * 0.12).clamp(1.0, 3.0);

        // Grid.
        let step = if z < 6.0 {
            4
        } else if z < 10.0 {
            2
        } else {
            1
        };
        let lo = v.to_grid(rect, rect.min);
        let hi = v.to_grid(rect, rect.max);
        let dot = Color32::from_gray(70);
        let mut gx = (lo.x.floor() as i32).div_euclid(step) * step;
        while gx as f32 <= hi.x {
            let mut gy = (lo.y.floor() as i32).div_euclid(step) * step;
            while gy as f32 <= hi.y {
                painter.rect_filled(
                    Rect::from_center_size(v.pt(rect, Pt::new(gx, gy)), Vec2::splat(1.5)),
                    0.0,
                    dot,
                );
                gy += step;
            }
            gx += step;
        }

        if sch.components.is_empty() && sch.wires.is_empty() {
            painter.text(
                rect.center(),
                Align2::CENTER_CENTER,
                "Empty sheet.\nPick a part (R, C, L, V, I, G, D, Q, M) and click to place it,\nthen draw wires (W) between the pin ends.\nFile > Open example shows finished circuits.",
                FontId::proportional(16.0),
                TEXT,
            );
        }

        // Net under the cursor, highlighted.
        let hot_net = cursor.and_then(|p| {
            let n = conn.net_at(sch, p)?;
            conn.net_names.iter().position(|x| x == n)
        });

        let severity_of = |subject: Subject| {
            self.export
                .diagnostics
                .iter()
                .filter(|d| d.subject == subject)
                .map(|d| d.severity)
                .min_by_key(|s| match s {
                    Severity::Error => 0,
                    Severity::Warning => 1,
                })
        };

        // Wires.
        for (i, w) in sch.wires.iter().enumerate() {
            let color = if self.doc.selection == Some(Selection::Wire(i)) {
                SELECTED
            } else if hot_net.is_some() && conn.wire_nets.get(i).copied() == hot_net {
                HIGHLIGHT
            } else {
                WIRE
            };
            painter.line_segment(
                [v.pt(rect, w.a), v.pt(rect, w.b)],
                Stroke::new(width, color),
            );
        }
        for &j in &conn.junctions {
            painter.circle_filled(v.pt(rect, j), (z * 0.25).max(2.5), WIRE);
        }

        // Pins that touch nothing else.
        let mut items_on = vec![0usize; conn.net_names.len()];
        for nets in &conn.component_nets {
            for &n in nets {
                items_on[n] += 1;
            }
        }
        for &n in &conn.wire_nets {
            items_on[n] += 1;
        }

        // Components.
        let font = FontId::proportional((z * 0.9).clamp(9.0, 18.0));
        for (i, c) in sch.components.iter().enumerate() {
            let color = if self.doc.selection == Some(Selection::Component(i)) {
                SELECTED
            } else {
                match severity_of(Subject::Component(i)) {
                    Some(Severity::Error) => ERROR,
                    Some(Severity::Warning) => WARNING,
                    None => PART,
                }
            };
            self.draw_device(painter, rect, &c.device, c.pos, c.rotation, color, width);
            for (k, pin) in c.pins().iter().enumerate() {
                let n = conn.component_nets.get(i).and_then(|ns| ns.get(k)).copied();
                let open = n.is_some_and(|n| items_on[n] == 1) && c.device != Device::Ground;
                if open {
                    painter.circle_stroke(
                        v.pt(rect, *pin),
                        (z * 0.2).max(2.0),
                        Stroke::new(1.0, WARNING),
                    );
                } else if hot_net.is_some() && n == hot_net {
                    painter.circle_filled(v.pt(rect, *pin), (z * 0.15).max(2.0), HIGHLIGHT);
                }
            }
            if c.device != Device::Ground {
                let vertical = c.rotation % 2 == 0;
                let off = match c.device {
                    Device::Vsource { .. } | Device::Isource { .. } | Device::Mosfet { .. } => 1.7,
                    _ => 1.3,
                };
                let (name_at, value_at, anchors) = if vertical {
                    (
                        (c.pos.x as f32 + off, c.pos.y as f32 - 0.5),
                        (c.pos.x as f32 + off, c.pos.y as f32 + 0.5),
                        (Align2::LEFT_CENTER, Align2::LEFT_CENTER),
                    )
                } else {
                    (
                        (c.pos.x as f32, c.pos.y as f32 - off),
                        (c.pos.x as f32, c.pos.y as f32 + off),
                        (Align2::CENTER_BOTTOM, Align2::CENTER_TOP),
                    )
                };
                painter.text(
                    v.to_screen(rect, name_at.0, name_at.1),
                    anchors.0,
                    &c.name,
                    font.clone(),
                    color,
                );
                painter.text(
                    v.to_screen(rect, value_at.0, value_at.1),
                    anchors.1,
                    editor::value_summary(&c.device),
                    font.clone(),
                    TEXT,
                );
            }
        }

        // Labels.
        for (i, l) in sch.labels.iter().enumerate() {
            let color = if self.doc.selection == Some(Selection::Label(i)) {
                SELECTED
            } else if severity_of(Subject::Label(i)).is_some() {
                WARNING
            } else {
                LABEL
            };
            let at = v.pt(rect, l.pos);
            painter.circle_filled(at, (z * 0.15).max(2.0), color);
            painter.text(
                at + Vec2::new(z * 0.2, -z * 0.2),
                Align2::LEFT_BOTTOM,
                &l.name,
                font.clone(),
                color,
            );
        }

        // Tool previews.
        if let Some(p) = cursor {
            let ghost = Color32::from_rgba_unmultiplied(220, 220, 225, 110);
            match self.tool {
                Tool::Place(letter) => {
                    let d = Device::default_for(letter).unwrap();
                    self.draw_device(painter, rect, &d, p, self.place_rotation, ghost, width);
                }
                Tool::Wire => {
                    painter.circle_stroke(v.pt(rect, p), z * 0.3, Stroke::new(1.0, WIRE));
                    if let Some(start) = self.wire_start {
                        for (a, b) in editor::route(start, p, self.wire_vertical_first) {
                            painter.line_segment(
                                [v.pt(rect, a), v.pt(rect, b)],
                                Stroke::new(
                                    width,
                                    Color32::from_rgba_unmultiplied(90, 200, 120, 140),
                                ),
                            );
                        }
                    }
                }
                Tool::Label => {
                    painter.circle_stroke(v.pt(rect, p), z * 0.3, Stroke::new(1.0, LABEL));
                }
                Tool::Select => {}
            }
            if let Some(n) = hot_net {
                painter.text(
                    v.pt(rect, p) + Vec2::new(12.0, 12.0),
                    Align2::LEFT_TOP,
                    format!("net {}", conn.net_names[n]),
                    FontId::proportional(13.0),
                    HIGHLIGHT,
                );
            }
        }

        // Summary in the corner.
        let errors = self.export.errors().count();
        let warnings = self.export.warnings().count();
        if errors + warnings > 0 && !sch.components.is_empty() {
            painter.text(
                rect.left_top() + Vec2::new(8.0, 8.0),
                Align2::LEFT_TOP,
                format!("{} (see Problems)", count_text(errors, warnings)),
                FontId::proportional(13.0),
                if errors > 0 { ERROR } else { WARNING },
            );
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn draw_device(
        &self,
        painter: &egui::Painter,
        rect: Rect,
        device: &Device,
        pos: Pt,
        rotation: u8,
        color: Color32,
        width: f32,
    ) {
        let v = &self.view;
        let tf = |(x, y): (f32, f32)| {
            let (rx, ry) = editor::rotate(x, y, rotation);
            v.to_screen(rect, pos.x as f32 + rx, pos.y as f32 + ry)
        };
        let art = symbols::artwork(device);
        for line in art.lines {
            painter.add(egui::Shape::line(
                line.into_iter().map(tf).collect(),
                Stroke::new(width, color),
            ));
        }
        for (c, r) in art.circles {
            painter.circle_stroke(tf(c), r * v.zoom, Stroke::new(width, color));
        }
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.poll_simulation();

        // Ask before closing with unsaved changes.
        if ctx.input(|i| i.viewport().close_requested())
            && !self.allow_close
            && self.doc.is_modified()
        {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.pending = Some(Pending::Quit);
        }

        if self.pending.is_none() {
            self.shortcuts(&ctx);
        }

        egui::Panel::top("menu").show(ui, |ui| self.menu_bar(ui));
        egui::Panel::top("tools").show(ui, |ui| self.tool_bar(ui));
        egui::Panel::bottom("status").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(&self.status);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.small(match self.tool {
                        Tool::Wire => "Click to start/continue a wire, right-click or Esc to stop, Space flips the corner",
                        Tool::Place(_) => "Click to place, Space rotates, Esc stops",
                        Tool::Label => "Click on a wire or pin to name its net",
                        Tool::Select => "Drag to move, scroll to zoom, right-drag to pan",
                    });
                });
            });
        });
        egui::Panel::right("side")
            .resizable(true)
            .default_size(330.0)
            .show(ui, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    self.properties(ui);
                    ui.separator();
                    self.refresh_export();
                    self.problems_and_netlist(ui);
                });
            });
        if self.results.is_some() || self.sim_error.is_some() {
            egui::Panel::bottom("results")
                .resizable(true)
                .default_size(280.0)
                .show(ui, |ui| self.results_panel(ui));
        }
        egui::CentralPanel::default()
            .frame(egui::Frame::NONE)
            .show(ui, |ui| self.canvas(ui));

        if let Some(action) = self.pending.clone() {
            let modal = egui::Modal::new(egui::Id::unique("unsaved")).show(&ctx, |ui| {
                ui.heading("Unsaved changes");
                ui.label("The schematic has changes that are not saved.");
                let mut choice = None;
                ui.horizontal(|ui| {
                    if ui.button("Save").clicked() {
                        choice = Some(true);
                    }
                    if ui.button("Discard").clicked() {
                        choice = Some(false);
                    }
                    if ui.button("Cancel").clicked() {
                        self.pending = None;
                    }
                });
                choice
            });
            match modal.inner {
                Some(save) => {
                    self.pending = None;
                    if save {
                        self.save(false);
                    }
                    if !save || !self.doc.is_modified() {
                        self.perform(action, &ctx);
                    }
                }
                None if modal.should_close() => self.pending = None,
                None => {}
            }
        }

        // One undo step per finished gesture or edit.
        let busy = self.drag.is_some() || ctx.egui_wants_keyboard_input();
        if !busy {
            self.doc.commit();
        }
        self.update_title(&ctx);
    }
}

impl App {
    fn update_title(&mut self, ctx: &egui::Context) {
        let name = self
            .path
            .as_ref()
            .and_then(|p| p.file_name())
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| "untitled".into());
        let title = format!(
            "{}{} - rspice schematic editor",
            name,
            if self.doc.is_modified() { " *" } else { "" }
        );
        if title != self.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.title = title;
        }
    }
}

/// A text field for a SPICE number, red when it does not parse.
fn number_edit(ui: &mut egui::Ui, text: &mut String, optional: bool) -> egui::Response {
    let bad = !(optional && text.trim().is_empty()) && parse_spice_number(text).is_none();
    let mut edit = egui::TextEdit::singleline(text).desired_width(120.0);
    if optional {
        edit = edit.hint_text("optional");
    }
    if bad {
        edit = edit.text_color(ERROR);
    }
    ui.add(edit)
}

fn count_text(errors: usize, warnings: usize) -> String {
    let plural = |n: usize, word: &str| format!("{} {}{}", n, word, if n == 1 { "" } else { "s" });
    format!(
        "{}, {}",
        plural(errors, "error"),
        plural(warnings, "warning")
    )
}

fn file_stem(title: &str) -> String {
    let s: String = title
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() {
                c.to_ascii_lowercase()
            } else {
                '_'
            }
        })
        .collect();
    let s = s.trim_matches('_').to_string();
    if s.is_empty() {
        "schematic".into()
    } else {
        s.chars().take(40).collect()
    }
}

/// Engineering notation with SPICE-style suffixes: 0.0025 -> "2.5m".
pub fn eng(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{}", x);
    }
    let prefixes = [
        (1e12, "T"),
        (1e9, "G"),
        (1e6, "M"),
        (1e3, "k"),
        (1.0, ""),
        (1e-3, "m"),
        (1e-6, "u"),
        (1e-9, "n"),
        (1e-12, "p"),
        (1e-15, "f"),
    ];
    let a = x.abs();
    let (scale, p) = prefixes
        .iter()
        .find(|(s, _)| a >= *s * 0.9995)
        .copied()
        .unwrap_or((1e-15, "f"));
    let v = x / scale;
    let s = format!("{:.3}", v);
    let s = s.trim_end_matches('0').trim_end_matches('.');
    format!("{}{}", s, p)
}

const HELP: &str = "\
Parts: R C L V I, G (ground), D (diode), Q / Shift+Q (NPN / PNP) and
M / Shift+M (NMOS / PMOS). Press the key or use the tool bar, click to
place, Space to rotate before or after placing. Transistor pins: collector or
drain on top (emitter / source on top for PNP / PMOS), base or gate on the
left, MOSFET bulk on the right. Their .model parameters are edited in the
side panel.

Wires (W): click a start point, then click corners; a wire ends when it reaches
a pin or another wire, or on right-click / Esc. Space flips which way the corner
goes. A wire end on another wire makes a junction (dot); wires that only cross
are not connected.

Net labels (N) name a node, e.g. out, which is then v(out) in the results.
Labels with the same name are connected. Every circuit needs a ground.

The netlist on the right is exactly what the simulator runs. Run with F5.";

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn engineering_notation() {
        assert_eq!(eng(0.0025), "2.5m");
        assert_eq!(eng(1000.0), "1k");
        assert_eq!(eng(-3.3e-6), "-3.3u");
        assert_eq!(eng(1.0), "1");
        assert_eq!(eng(0.0), "0");
    }

    #[test]
    fn bundled_examples_load_and_export() {
        for (name, text) in EXAMPLES {
            let s = Schematic::from_json(text).unwrap();
            let out = export(&s);
            assert!(out.netlist.is_some(), "{}: {:?}", name, out.diagnostics);
        }
    }

    #[test]
    fn file_stems() {
        assert_eq!(file_stem("RC low-pass, step"), "rc_low_pass__step");
        assert_eq!(file_stem("  "), "schematic");
    }
}
