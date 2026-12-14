//! Symbol artwork as polylines and circles in local grid units (pin 1 at
//! (0, -2), pin 2 at (0, 2) for two-terminal parts; ground's pin at (0, 0)).

use rspice_schematic::Device;
use std::f32::consts::PI;

pub struct Artwork {
    pub lines: Vec<Vec<(f32, f32)>>,
    /// (centre, radius)
    pub circles: Vec<((f32, f32), f32)>,
}

pub fn artwork(device: &Device) -> Artwork {
    let mut lines = Vec::new();
    let mut circles = Vec::new();
    match device {
        Device::Resistor { .. } => {
            lines.push(vec![(0.0, -2.0), (0.0, -1.2)]);
            let mut zig = vec![(0.0, -1.2)];
            for k in 0..6 {
                let y = -1.2 + 0.4 * (k as f32 + 0.5);
                zig.push((if k % 2 == 0 { 0.5 } else { -0.5 }, y));
            }
            zig.push((0.0, 1.2));
            lines.push(zig);
            lines.push(vec![(0.0, 1.2), (0.0, 2.0)]);
        }
        Device::Capacitor { .. } => {
            lines.push(vec![(0.0, -2.0), (0.0, -0.25)]);
            lines.push(vec![(-0.9, -0.25), (0.9, -0.25)]);
            lines.push(vec![(-0.9, 0.25), (0.9, 0.25)]);
            lines.push(vec![(0.0, 0.25), (0.0, 2.0)]);
        }
        Device::Inductor { .. } => {
            lines.push(vec![(0.0, -2.0), (0.0, -1.2)]);
            for k in 0..4 {
                let cy = -0.9 + 0.6 * k as f32;
                let arc = (0..=12)
                    .map(|j| {
                        let t = -PI / 2.0 + PI * j as f32 / 12.0;
                        (0.3 * t.cos(), cy + 0.3 * t.sin())
                    })
                    .collect();
                lines.push(arc);
            }
            lines.push(vec![(0.0, 1.2), (0.0, 2.0)]);
        }
        Device::Vsource { .. } => {
            circles.push(((0.0, 0.0), 1.1));
            lines.push(vec![(0.0, -2.0), (0.0, -1.1)]);
            lines.push(vec![(0.0, 1.1), (0.0, 2.0)]);
            // + near pin 1, - near pin 2
            lines.push(vec![(-0.25, -0.55), (0.25, -0.55)]);
            lines.push(vec![(0.0, -0.8), (0.0, -0.3)]);
            lines.push(vec![(-0.25, 0.55), (0.25, 0.55)]);
        }
        Device::Isource { .. } => {
            circles.push(((0.0, 0.0), 1.1));
            lines.push(vec![(0.0, -2.0), (0.0, -1.1)]);
            lines.push(vec![(0.0, 1.1), (0.0, 2.0)]);
            // Arrow from pin 1 towards pin 2: the direction of current flow.
            lines.push(vec![(0.0, -0.65), (0.0, 0.65)]);
            lines.push(vec![(-0.3, 0.3), (0.0, 0.65), (0.3, 0.3)]);
        }
        Device::Ground => {
            lines.push(vec![(0.0, 0.0), (0.0, 0.6)]);
            lines.push(vec![(-0.8, 0.6), (0.8, 0.6)]);
            lines.push(vec![(-0.5, 0.9), (0.5, 0.9)]);
            lines.push(vec![(-0.2, 1.2), (0.2, 1.2)]);
        }
    }
    Artwork { lines, circles }
}
