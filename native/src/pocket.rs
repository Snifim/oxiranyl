//! Display-only measurements of saved structures in their original coordinate frame.
use super::*;
use egui::{pos2, vec2, Pos2, Rect};
use glam::Vec3;
use std::collections::BTreeSet;

#[derive(Clone)]
struct Atom {
    name: String,
    xyz: Vec3,
}

struct Residue {
    id: String,
    atoms: Vec<Atom>,
    extra: bool,
}

pub struct Catalog {
    hash: String,
    rows: Vec<Residue>,
}

impl Catalog {
    pub fn custom(model: &J) -> Self {
        let rows = list(&model["rows"]).iter().zip(list(&model["labels"])).map(|(r,names)| {
            let id = format!("{} {} {}", r[0].as_str().unwrap_or_default(), names[0].as_str().unwrap_or_default(),r[1]);
            let atoms=list(names).iter().skip(1).enumerate().map(|(k,n)|Atom {
                name:n.as_str().unwrap_or_default().into(),
                xyz: Vec3::from_array(std::array::from_fn(|j|num(&r[3+3*k+j]) as f32*0.001)),
            }).collect();
            Residue{id,atoms,extra:false}
        }).collect();
        Self {hash:model["sha256"].as_str().unwrap_or_default().into(),rows}
    }
    pub fn read(code: &str, model: &J) -> Self {
        let labels = &data::json(include_str!("../data/labels.json"))[code];
        assert_eq!(labels["source"], model["sha256"]);
        assert_eq!(list(&model["rows"]).len(), list(&labels["indices"]).len());
        let mut rows = Vec::new();
        for (i, r) in list(&model["rows"]).iter().enumerate() {
            let idx = labels["indices"][i].as_u64().unwrap() as usize;
            let layout = list(&labels["layouts"][idx]);
            assert_eq!(layout.len() - 1, r[2].as_str().unwrap().len());
            let id = format!(
                "{} {} {}",
                r[0].as_str().unwrap(),
                layout[0].as_str().unwrap(),
                r[1]
            );
            let atoms = layout[1..]
                .iter()
                .enumerate()
                .map(|(k, name)| Atom {
                    name: name.as_str().unwrap().into(),
                    xyz: Vec3::from_array(std::array::from_fn(|j| {
                        num(&r[3 + 3 * k + j]) as f32 * 0.001
                    })),
                })
                .collect();
            rows.push(Residue {
                id,
                atoms,
                extra: false,
            });
        }
        for r in list(&labels["extras"]) {
            let id = format!(
                "{} {} {}",
                r[0].as_str().unwrap(),
                r[2].as_str().unwrap(),
                r[1]
            );
            let xyz = Vec3::from_array(std::array::from_fn(|j| num(&r[4 + j]) as f32 * 0.001));
            rows.push(Residue {
                id,
                atoms: vec![Atom {
                    name: r[3].as_str().unwrap().into(),
                    xyz,
                }],
                extra: true,
            });
        }
        Self {
            hash: labels["archive"].as_str().unwrap().into(),
            rows,
        }
    }
}

struct Contact {
    row: usize,
    atom: usize,
    ligand: usize,
    distance: f32,
}

fn nearby(catalog: &Catalog, mol: &Molecule) -> Vec<Contact> {
    let mut result = Vec::new();
    for (row, r) in catalog.rows.iter().enumerate() {
        let mut best = f32::INFINITY;
        let mut pair = (0, 0);
        for (i, a) in r.atoms.iter().enumerate() {
            for (j, p) in mol.xyz.iter().enumerate() {
                if matches!(mol.symbols[j].as_str(), "H" | "D" | "HD" | "HS") {
                    continue;
                }
                let d = p.distance_squared(a.xyz);
                if d < best {
                    best = d;
                    pair = (i, j);
                }
            }
        }
        if best <= 100. {
            result.push(Contact {
                row,
                atom: pair.0,
                ligand: pair.1,
                distance: best.sqrt(),
            });
        }
    }
    result.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    result
}

pub struct Pocket {
    pub active: bool,
    pub key: String,
    source: String,
    pub isolate: bool,
    pub opacity: f32,
    pub center: Option<Vec3>,
    radius: f32,
    mode: usize,
    backbone: bool,
    side: bool,
    extras: bool,
    pinned: BTreeSet<String>,
    hidden: BTreeSet<String>,
    highlight: Option<usize>,
    name: String,
    contacts: Vec<Contact>,
    measure: usize,
    points: Vec<Atom>,
    notice: String,
}

impl Default for Pocket {
    fn default() -> Self {
        Self {
            active: false,
            key: String::new(),
            source: String::new(),
            isolate: false,
            opacity: 0.62,
            center: None,
            radius: 5.,
            mode: 2,
            backbone: true,
            side: true,
            extras: false,
            pinned: Default::default(),
            hidden: Default::default(),
            highlight: None,
            name: String::new(),
            contacts: Vec::new(),
            measure: 0,
            points: Vec::new(),
            notice: String::new(),
        }
    }
}

fn measurement(points: &[Atom]) -> Option<String> {
    match points {
        [a, b] => Some(format!("{:.2} Å", a.xyz.distance(b.xyz))),
        [a, b, c] => {
            let x = (a.xyz - b.xyz).try_normalize()?;
            let y = (c.xyz - b.xyz).try_normalize()?;
            Some(format!(
                "{:.1}°",
                x.dot(y).clamp(-1., 1.).acos().to_degrees()
            ))
        }
        _ => None,
    }
}

impl Pocket {
    pub fn update(&mut self, catalog: &Catalog, key: String, mol: &Molecule) {
        if self.key == key {
            return;
        }
        if self.source != catalog.hash {
            self.pinned.clear();
            self.hidden.clear();
            self.name.clear();
            self.source = catalog.hash.clone();
            self.notice.clear();
        }
        self.center = None;
        self.highlight = None;
        self.points.clear();
        self.contacts = nearby(catalog, mol);
        self.key = key;
    }

    fn restore(&mut self, catalog: &Catalog, text: &str) -> Result<(), &'static str> {
        let obj: J = serde_json::from_str(text).map_err(|_| "Invalid selection file.")?;
        if obj["source"] != catalog.hash || obj["schema"] != "oxiranyl-pocket/1" {
            return Err("Choose a selection from this structure.");
        }
        let name = obj["name"]
            .as_str()
            .filter(|s| !s.trim().is_empty() && s.len() <= 128)
            .ok_or("Invalid pocket name.")?;
        let radius = obj["radius"]
            .as_f64()
            .filter(|x| (3.0..=10.0).contains(x))
            .ok_or("Invalid radius.")?;
        let mut pins = BTreeSet::new();
        for item in list(&obj["pinned"]) {
            let id = item
                .as_str()
                .filter(|s| catalog.rows.iter().any(|r| r.id == *s))
                .ok_or("Unknown residue.")?;
            pins.insert(id.to_owned());
        }
        if pins.is_empty() {
            return Err("No pinned residues.");
        }
        self.pinned = pins;
        self.name = name.into();
        self.hidden.clear();
        self.radius = radius as f32;
        self.extras = catalog
            .rows
            .iter()
            .any(|r| r.extra && self.pinned.contains(&r.id));
        self.mode = 4;
        Ok(())
    }

    pub fn controls(&mut self, ui: &mut Ui, model: &Catalog, v: &mut View, system: usize) {
        ui.heading("Pocket labels");
        small(
            ui,
            if system == 4 {"Imported model   ·   Author residue IDs"} else if system==2 {
                "1IEP   ·   Author chain and residue number"
            } else {
                "8P0T   ·   PDB label chain and sequence number"
            },
        );
        if self.source != model.hash {
            ui.ctx().request_repaint();
            return;
        }
        ui.horizontal_wrapped(|ui| {
            for (i, name) in ["Off", "Hover", "Nearby", "Interacting", "Pinned", "All"]
                .iter()
                .enumerate()
            {
                ui.selectable_value(&mut self.mode, i, *name);
            }
        });
        ui.add(
            egui::Slider::new(&mut self.radius, 3.0..=10.0)
                .step_by(0.5)
                .suffix(" Å")
                .text("Radius"),
        );
        small(ui,"Nearest heavy atoms. Interacting uses ≤4 Å within the radius. Proximity alone cannot establish binding.");
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut self.isolate, "Isolate pocket");
            if ui.button("Recenter").clicked() {
                self.center = None;
                v.reset();
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut self.backbone, "Backbone");
            ui.checkbox(&mut self.side, "Side chains");
            if model.rows.iter().any(|r| r.extra) {
                ui.checkbox(&mut self.extras, "Water / metal");
            }
        });
        ui.add_enabled(
            !self.isolate,
            egui::Slider::new(&mut self.opacity, 0.0..=1.).text("Protein opacity"),
        );
        ui.horizontal_wrapped(|ui| {
            for (n, s) in [(0, "Pin"), (2, "Distance"), (3, "Angle")] {
                if ui.selectable_value(&mut self.measure, n, s).changed() {
                    self.points.clear();
                }
            }
            if ui.button("Clear").clicked() {
                self.points.clear();
                self.highlight = None;
            }
        });
        if self.measure > 0 {
            small(
                ui,
                "Click atom markers. The second atom is the angle vertex.",
            );
            for (i, p) in self.points.iter().enumerate() {
                ui.label(format!("{}   {}", i + 1, p.name));
            }
            if self.points.len() == self.measure {
                ui.strong(measurement(&self.points).unwrap_or_else(|| "Undefined angle".into()));
            }
        }
        ui.horizontal_wrapped(|ui| {
            ui.add(
                egui::TextEdit::singleline(&mut self.name)
                    .desired_width(115.)
                    .hint_text("Pocket name")
                    .char_limit(32),
            );
            if ui
                .add_enabled(
                    !self.pinned.is_empty() && !self.name.trim().is_empty(),
                    egui::Button::new("Save"),
                )
                .clicked()
            {
                let obj = serde_json::json!({"schema":"oxiranyl-pocket/1","source":model.hash,
                    "name":self.name,"radius":self.radius,"pinned":self.pinned});
                self.notice = save("pocket.json", obj.to_string().as_bytes());
            }
            if ui.button("Restore").clicked() {
                match pick(&["json"], 65536) {
                    Ok(Some((_, s))) => {
                        self.notice = self
                            .restore(model, &s)
                            .err()
                            .unwrap_or("Selection restored")
                            .into()
                    }
                    Err(e) => self.notice = e,
                    _ => (),
                }
            }
        });
        if !self.notice.is_empty() {
            ui.label(&self.notice);
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Show hidden").clicked() {
                self.hidden.clear();
            }
            if ui.button("Unpin all").clicked() {
                self.pinned.clear();
            }
        });
        let mut count = 0;
        for c in &self.contacts {
            let r = &model.rows[c.row];
            if c.distance > self.radius || (r.extra && !self.extras) {
                continue;
            }
            let pinned = self.pinned.contains(&r.id);
            if pinned {
                count += 1;
            }
            let hidden = self.hidden.contains(&r.id);
            ui.horizontal_wrapped(|ui| {
                if ui
                    .selectable_label(
                        self.highlight == Some(c.row),
                        format!("{}   {:.2} Å", r.id, c.distance),
                    )
                    .on_hover_text(format!(
                        "{} to ligand atom {} · Center and highlight",
                        r.atoms[c.atom].name,
                        c.ligand + 1
                    ))
                    .clicked()
                {
                    self.highlight = Some(c.row);
                    self.hidden.remove(&r.id);
                    self.center = Some(r.atoms[c.atom].xyz);
                    v.reset();
                }
                if ui
                    .selectable_label(pinned, if pinned { "Unpin" } else { "Pin" })
                    .clicked()
                {
                    if !self.pinned.remove(&r.id) {
                        self.pinned.insert(r.id.clone());
                        self.hidden.remove(&r.id);
                    }
                }
                if ui.button(if hidden { "Show" } else { "Hide" }).clicked()
                    && !self.hidden.remove(&r.id)
                {
                    self.hidden.insert(r.id.clone());
                }
            });
        }
        if count < self.pinned.len() {
            small(ui, "Some pins are outside the visible radius or layers.");
        }
    }

    pub fn paint(
        &mut self,
        ui: &Ui,
        model: &Catalog,
        mol: &Molecule,
        cam: &render::Camera,
        origin: Vec3,
        radius: f32,
        rect: Rect,
        clicked: bool,
    ) {
        if !rect.is_positive() {
            return;
        }
        let paint = ui.painter().with_clip_rect(rect);
        let project = |xyz| {
            let p: Vec3 = cam.rot * (xyz - origin);
            rect.center()
                + cam.pan
                + vec2(p.x, -p.y) * cam.zoom * rect.width().min(rect.height()) / (2. * radius)
        };
        let pointer = ui.ctx().pointer_hover_pos().filter(|p| rect.contains(*p));
        let mut nearest = None;
        let mut best = 11.;
        let mut consider = |p: Pos2, xyz: Vec3, row: Option<usize>, name: &str| {
            if let Some(mouse) = pointer {
                let d = mouse.distance(p);
                if d < best {
                    nearest = Some((
                        row,
                        Atom {
                            name: name.into(),
                            xyz,
                        },
                    ));
                    best = d;
                }
            }
        };
        let mut labels = Vec::new();
        for c in &self.contacts {
            let r = &model.rows[c.row];
            if c.distance > self.radius || (r.extra && !self.extras) || self.hidden.contains(&r.id)
            {
                continue;
            }
            let pinned = self.pinned.contains(&r.id);
            let highlighted = self.highlight == Some(c.row);
            let mut anchor = None;
            for (i, a) in r.atoms.iter().enumerate() {
                let main = matches!(a.name.as_str(), "N" | "C" | "CA" | "O" | "OXT");
                if !r.extra && !(if main { self.backbone } else { self.side }) {
                    continue;
                }
                let p = project(a.xyz);
                if !rect.contains(p) {
                    continue;
                }
                if anchor.is_none() || i == c.atom {
                    anchor = Some(p);
                }
                let color = if highlighted {
                    Color32::from_rgb(255, 178, 55)
                } else if pinned {
                    Color32::from_rgb(100, 219, 179)
                } else if r.extra {
                    Color32::from_rgb(200, 154, 225)
                } else if main {
                    Color32::from_gray(196)
                } else {
                    Color32::from_rgb(165, 192, 174)
                };
                let size = if highlighted || pinned { 4.5 } else { 2.7 };
                paint.circle(
                    p,
                    size,
                    color,
                    egui::Stroke::new(0.75_f32, Color32::from_black_alpha(130)),
                );
                consider(p, a.xyz, Some(c.row), &a.name);
            }
            if let Some(p) = anchor {
                labels.push((c, p, pinned, highlighted));
            }
        }
        for (i, &xyz) in mol.xyz.iter().enumerate() {
            let p = project(xyz);
            if rect.contains(p) && self.measure > 0 {
                paint.circle_stroke(p, 3., egui::Stroke::new(1_f32, Color32::WHITE));
                consider(
                    p,
                    xyz,
                    None,
                    &format!("Ligand {} {}", mol.symbols[i], i + 1),
                );
            }
        }
        let hover = nearest.as_ref().and_then(|(row, _)| *row);
        if let Some((row, mut atom)) = nearest {
            if let Some(k) = row {
                atom.name = format!("{} {}", model.rows[k].id, atom.name);
            }
            if self.mode != 0 || self.measure > 0 {
                paint.circle_stroke(
                    project(atom.xyz),
                    7.,
                    egui::Stroke::new(2_f32, Color32::GOLD),
                );
                paint.text(
                    rect.left_top() + vec2(8., 8.),
                    egui::Align2::LEFT_TOP,
                    &atom.name,
                    egui::FontId::proportional(13.),
                    ui.visuals().text_color(),
                );
            }
            if clicked {
                if self.measure > 0 {
                    if self.points.len() == self.measure {
                        self.points.clear();
                    }
                    self.points.push(atom);
                } else if let Some(k) = row {
                    let id = &model.rows[k].id;
                    if !self.pinned.remove(id) {
                        self.pinned.insert(id.clone());
                    }
                }
                ui.ctx().request_repaint();
            }
        }
        let mut used = vec![Rect::from_min_size(rect.min, vec2(160., 28.))];
        for line in self.points.windows(2) {
            paint.line_segment(
                [project(line[0].xyz), project(line[1].xyz)],
                egui::Stroke::new(2_f32, Color32::GOLD),
            );
        }
        for (i, a) in self.points.iter().enumerate() {
            let p = project(a.xyz);
            paint.circle_filled(p, 9., Color32::GOLD);
            paint.text(
                p,
                egui::Align2::CENTER_CENTER,
                (i + 1).to_string(),
                egui::FontId::monospace(12.),
                Color32::BLACK,
            );
            used.push(Rect::from_center_size(p, vec2(22., 22.)));
        }
        labels.sort_by_key(|(c, _, pin, highlight)| (hover != Some(c.row), !*highlight, !*pin));
        let mut drawn = 0;
        for (c, p, pinned, highlighted) in labels {
            let eligible = match self.mode {
                0 => false,
                1 => hover == Some(c.row),
                2 => drawn < 8,
                3 => c.distance <= 4.,
                4 => pinned,
                _ => true,
            };
            if !eligible {
                continue;
            }
            let r = &model.rows[c.row];
            let text = format!("{}   {:.2} Å", r.id, c.distance);
            let color = if pinned || highlighted {
                Color32::GOLD
            } else {
                Color32::WHITE
            };
            let galley = paint.layout_no_wrap(text, egui::FontId::proportional(12.), color);
            let size = galley.size() + vec2(16., 10.);
            if let Some(box_rect) = place_label(rect, &used, p, size) {
                let edge = box_rect.clamp(p);
                paint.line_segment([p, edge], egui::Stroke::new(1_f32, Color32::from_gray(148)));
                paint.rect_filled(box_rect, crate::appearance::CONTROL_RADIUS, Color32::from_black_alpha(214));
                paint.galley(box_rect.min + vec2(8., 5.), galley, color);
                used.push(box_rect.expand(3.));
                drawn += 1;
            }
        }
    }
}

fn place_label(frame: Rect, used: &[Rect], anchor: Pos2, size: egui::Vec2) -> Option<Rect> {
    for n in 0..13 {
        let dy = ((n + 1) / 2) as f32 * (size.y + 5.) * if n % 2 == 0 { 1. } else { -1. };
        for side in [1., -1.] {
            let center = pos2(anchor.x + side * (size.x * 0.5 + 18.), anchor.y + dy);
            let r = Rect::from_center_size(center, size);
            if frame.contains_rect(r) && !used.iter().any(|other| r.intersects(*other)) {
                return Some(r);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    fn atom(xyz: Vec3) -> Atom {
        Atom {
            name: "C".into(),
            xyz,
        }
    }
    #[test]
    fn saved_catalogs_are_complete() {
        let d = Data::new();
        for (catalog, expected) in d.catalogs.iter().zip([47550, 2229]) {
            assert_eq!(
                catalog
                    .rows
                    .iter()
                    .filter(|r| !r.extra)
                    .map(|r| r.atoms.len())
                    .sum::<usize>(),
                expected
            );
            assert_eq!(
                catalog
                    .rows
                    .iter()
                    .map(|r| &r.id)
                    .collect::<BTreeSet<_>>()
                    .len(),
                catalog.rows.len()
            );
        }
    }
    #[test]
    fn synthetic_geometry_and_selection() {
        let pts = [atom(Vec3::X), atom(Vec3::ZERO), atom(Vec3::Y)];
        assert_eq!(measurement(&pts).unwrap(), "90.0°");
        assert_eq!(measurement(&pts[..2]).unwrap(), "1.00 Å");
        let model = Catalog {
            hash: "synthetic".into(),
            rows: vec![Residue {
                id: "A GLY 1".into(),
                atoms: vec![atom(Vec3::ZERO)],
                extra: false,
            }],
        };
        let mol = Molecule {
            xyz: vec![Vec3::ZERO, Vec3::X * 4.],
            symbols: vec!["H".into(), "C".into()],
            ..Default::default()
        };
        assert_eq!(nearby(&model, &mol)[0].distance, 4.);
        let mut p = Pocket::default();
        let obj = serde_json::json!({"schema":"oxiranyl-pocket/1","source":"synthetic","name":"A","pinned":["A GLY 1"],"radius":5});
        p.restore(&model, &obj.to_string()).unwrap();
        assert!(p
            .restore(&model, &obj.to_string().replace("synthetic", "wrong"))
            .is_err());
        assert_eq!(p.pinned.len(), 1);
    }
    #[test]
    fn labels_fit_without_collision() {
        let frame = Rect::from_min_size(Pos2::ZERO, vec2(400., 300.));
        let a = place_label(frame, &[], frame.center(), vec2(116., 24.)).unwrap();
        let b = place_label(frame, &[a], frame.center(), vec2(116., 24.)).unwrap();
        assert!(!a.intersects(b) && frame.contains_rect(b));
    }
}
