use super::{egui, small, Color32, RichText, Ui, INK, J};
use crate::{
    data::{Data, Molecule},
    mesh::{list, vec3, Mesh},
};
use glam::Vec3;

#[derive(Clone, Copy, Debug, PartialEq,serde::Serialize,serde::Deserialize)]
pub enum Scope {
    All,
    Leaders,
    Single,
}

pub fn rows<'a>(data: &'a Data, system: usize, edit: &str) -> Vec<&'a [J]> {
    match system {
        0 => vec![list(&data.cp["variants"][edit]["runs"])],
        1 => vec![list(&data.cf["poses"])],
        _ => list(&data.abl["results"]["runs"])
            .iter()
            .map(|run| list(&run["poses"]))
            .collect(),
    }
}

pub struct Comparison<'a> {
    pub rows: Vec<&'a [J]>,
    pub selected: (usize, usize),
    pub scope: Scope,
    pub cloud: bool,
    pub selected_visible: bool,
    pub opacity: f32,
}

pub fn limits(rows: &[&[J]]) -> Option<(f64, f64)> {
    let scores = rows
        .iter()
        .flat_map(|row| row.iter())
        .map(|p| p["score"].as_f64());
    let values = scores.collect::<Option<Vec<_>>>()?;
    let low = values.iter().copied().fold(f64::INFINITY, f64::min);
    let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Some((low, high))
}

impl Comparison<'_> {
    pub fn draw_traces(&self, mesh: &mut Mesh, mol: &Molecule) -> Option<Vec3> {
        let (low, high) = limits(&self.rows)?;
        let mut selected_color = None;
        for (i, row) in self.rows.iter().enumerate() {
            for (j, p) in row.iter().enumerate() {
                let score = p["score"].as_f64()?;
                let c = thermal(if high == low {
                    0.
                } else {
                    (score - low) / (high - low)
                });
                let color = Vec3::new(c.r() as f32, c.g() as f32, c.b() as f32) / 255.;
                if (i, j) == self.selected {
                    selected_color = Some(color);
                    continue;
                }
                // CP-17 already contains one leader per seed. Only ABL has multiple ranks per run.
                if self.cloud
                    || self.scope == Scope::Single
                    || (self.scope == Scope::Leaders && self.rows.len() > 1 && j != 0)
                {
                    continue;
                }
                let xyz = coordinates(p);
                for &[a, b] in &mol.bonds {
                    mesh.cylinder(xyz[a], xyz[b], 0.055, color);
                }
            }
        }
        selected_color
    }
}

pub fn coordinates(p: &J) -> Vec<Vec3> {
    if p["xyz"].is_array() {
        list(&p["xyz"]).iter().map(vec3).collect()
    } else {
        list(&p["atoms"]).iter().map(|a| vec3(&a[1])).collect()
    }
}

const STOPS: [[u8; 3]; 5] = [
    [95, 240, 232],
    [110, 176, 255],
    [194, 149, 255],
    [255, 132, 137],
    [255, 209, 101],
];

fn thermal(t: f64) -> Color32 {
    let x = t.clamp(0., 1.) * 4.;
    let i = (x as usize).min(3);
    let channel = |k: usize| {
        let a = STOPS[i][k] as f64;
        (a + (STOPS[i + 1][k] as f64 - a) * (x - i as f64)).round() as u8
    };
    Color32::from_rgb(channel(0), channel(1), channel(2))
}

pub fn show(ui: &mut Ui, rows: &[&[J]], trial: &mut usize, pose: &mut usize) {
    let Some((low, high)) = limits(rows) else {
        small(ui, "Missing score. Comparison unavailable.");
        return;
    };
    let span = high - low;
    ui.heading("Vina scores · kcal/mol");
    small(
        ui,
        if rows.len() > 1 {
            "Rows are runs. Columns are pose ranks. Select a score to inspect the pose."
        } else {
            "Select a score to inspect the pose in 3D."
        },
    );
    let cols = rows.iter().map(|r| r.len()).max().unwrap_or(0);
    // Single searches may have more ranks than fit across the inspector.
    egui::ScrollArea::horizontal().show(ui, |ui| {
        // Leave room for the inspector scrollbar at the default five-rank width.
        ui.spacing_mut().button_padding.x = 3.;
        egui::Grid::new("thermal").min_col_width(26.).spacing([3., 4.]).show(ui, |ui| {
            ui.small(if rows.len() > 1 { "Run" } else { "" });
            for j in 1..=cols {
                ui.add_sized([47.,20.],egui::Label::new(RichText::new(format!("#{j}")).small()));
            }
            ui.end_row();
            for (i, row) in rows.iter().enumerate() {
                ui.small(format!("{}", i + 1));
                for (j, p) in row.iter().enumerate() {
                    let score = p["score"].as_f64().unwrap();
                    let t = if span == 0. { 0. } else { (score - low) / span };
                    let mut cell = egui::Button::new(
                        RichText::new(format!("{score:.2}")).size(12.).color(INK),
                    )
                    .fill(thermal(t));
                    if (i, j) == (*trial, *pose) {
                        cell = cell.stroke(egui::Stroke::new(2.5_f32, INK));
                    }
                    if ui.add_sized([47., 32.], cell).clicked() {
                        *trial = i;
                        *pose = j;
                    }
                }
                ui.end_row();
            }
        });
    });
    ui.horizontal(|ui| {
        ui.small(format!("{low:.3}"));
        let (bar, _) = ui.allocate_exact_size(
            egui::vec2(ui.available_width() - 60., 8.),
            egui::Sense::hover(),
        );
        for k in 0..64 {
            let start = bar.left() + bar.width() * k as f32 / 64.;
            let rect = egui::Rect::from_min_size(
                egui::pos2(start, bar.top()),
                egui::vec2(bar.width() / 64. + 0.5, 8.),
            );
            ui.painter().rect_filled(
                rect,
                0.,
                thermal(if span == 0. { 0. } else { k as f64 / 63. }),
            );
        }
        ui.small(format!("{high:.3}"));
    });
    let p = &rows[*trial][*pose];
    let score = p["score"].as_f64().unwrap();
    ui.strong(format!(
        "Pose {}   {score:.3}   (+{:.3} kcal/mol)",
        *pose + 1,
        score - low
    ));
    if let Some(seed) = p["seed"].as_i64() {
        ui.label(format!("Seed {seed}"));
    }
    if let Some(rmsd) = p["rmsd"].as_f64() {
        ui.label(format!("Reference RMSD   {rmsd:.2} Å"));
    }
    small(ui, "Gap from the lowest sampled score. This ranking cannot establish an ideal pose or binding free energy.");
}

pub struct Equilibrium {
    kd_nm: f64,
    kelvin: f64,
}

impl Default for Equilibrium {
    fn default() -> Self {
        Self {
            kd_nm: 100.,
            kelvin: 298.15,
        }
    }
}

impl Equilibrium {
    fn binding_g(&self) -> f64 {
        0.00198720425864 * self.kelvin * (self.kd_nm / 1e9).ln()
    }

    pub fn show(&mut self, ui: &mut Ui) {
        ui.collapsing("Binding free energy example", |ui| {
            small(
                ui,
                "ΔG° = RT ln(Kd / 1 M). Example inputs only. No pose-specific Kd is available.",
            );
            ui.add(
                egui::Slider::new(&mut self.kd_nm, 0.001..=1e9)
                    .logarithmic(true)
                    .text("Kd (nM)"),
            );
            ui.add(
                egui::Slider::new(&mut self.kelvin, 250.0..=400.0)
                    .fixed_decimals(2)
                    .text("T (K)"),
            );
            ui.strong(format!("ΔG°   {:.3} kcal/mol", self.binding_g()));
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_state_and_decade() {
        let mut example = Equilibrium {
            kd_nm: 1e9,
            kelvin: 298.15,
        };
        assert_eq!(example.binding_g(), 0.);
        example.kd_nm /= 10.;
        assert!((example.binding_g() + 1.36425).abs() < 0.0001);
        assert_eq!(thermal(1.), Color32::from_rgb(255, 209, 101));
    }
}
