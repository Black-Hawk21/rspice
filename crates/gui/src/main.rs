//! rspice-gui: a schematic editor for rspice.
//!
//! `rspice-gui [schematic.rsch]`

mod app;
mod editor;
mod symbols;

fn main() -> eframe::Result {
    let path = std::env::args_os().nth(1).map(std::path::PathBuf::from);
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_inner_size([1280.0, 820.0])
            .with_min_inner_size([700.0, 450.0])
            .with_title("rspice schematic editor"),
        ..Default::default()
    };
    eframe::run_native(
        "rspice schematic editor",
        options,
        Box::new(move |_cc| Ok(Box::new(app::App::new(path)))),
    )
}
