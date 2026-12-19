use super::*;
use base64::Engine;
use std::collections::HashSet;

#[derive(Default)]
pub(super) struct Playback {
    pub cam: render::Camera,
    pub frame: usize,
    pub play: bool,
    rate: f64,
    last: f64,
    views: Vec<Vec<Vec<Vec3>>>,
    ids: [usize; 2],
    choice: [usize; 2],
    sample: Vec<usize>,
    center: Vec3,
    extent: f32,
    drawn: Option<(usize, String, bool, bool)>,
    pub water: bool,
    shells: Vec<Vec<J>>,
    pub full: bool,
    draws: [Option<render::Draw>; 2],
}
fn coords(x: &J, n: usize) -> Result<Vec<Vec3>, String> {
    let b = base64::engine::general_purpose::STANDARD
        .decode(raw(x))
        .map_err(|_| "Invalid view data.")?;
    if b.len() != 12 * n || n == 0 || n > 5000 {
        return Err("Atom count mismatch.".into());
    }
    b.chunks_exact(12)
        .map(|v| {
            let f = |i| f32::from_le_bytes(v[i..i + 4].try_into().unwrap());
            let point = Vec3::new(f(0), f(4), f(8));
            if point.is_finite() && point.abs().max_element() < 1e5 {
                Ok(point)
            } else {
                Err("Invalid trajectory point.".into())
            }
        })
        .collect()
}
impl Playback {
    pub(super) fn points(&self) -> impl Iterator<Item = [f32; 3]> + '_ {
        self.views.iter().flatten().flatten().map(|v| v.to_array())
    }
    pub fn len(&self) -> usize {
        self.sample.len()
    }
    pub fn new(data: &J, views: &J) -> Result<Self, String> {
        let mut out = Self {
            rate: 8.,
            ..Default::default()
        };
        if list(&data["runs"]).is_empty() {
            return Ok(out);
        }
        let n = list(&data["atoms"]).len();
        let split = count(&data["split"]);
        if list(views).len() != 2 || split >= n || split == 0 {
            return Err("Missing comparison data.".into());
        }
        for (i, v) in list(views).iter().enumerate() {
            let leg = count(&v["leg"]);
            if leg >= list(&data["runs"]).len() {
                return Err("Missing leg.".into());
            }
            out.ids[i] = leg;
            out.choice[i] = leg;
            let mut frames = vec![];
            for f in list(&v["frames"]) {
                let s = count(&f["sample"]);
                if s > count(&data["plan"]["intervals"]) {
                    return Err("Sample outside study.".into());
                }
                if i == 0 {
                    out.sample.push(s);
                } else if out.sample.get(frames.len()) != Some(&s) {
                    return Err("Mismatched time grid.".into());
                }
                frames.push(coords(&f["xyz"], n)?);
            }
            if frames.len() != out.len() || frames.len() < 2 {
                return Err("Incomplete trajectory.".into());
            }
            out.shells.push(
                list(&v["frames"])
                    .iter()
                    .map(|f| f["shell"].clone())
                    .collect(),
            );
            out.views.push(frames);
        }
        let x = &out.views[0][0];
        out.center = x[split..].iter().copied().sum::<Vec3>() / (n - split) as f32;
        out.extent = x[split..]
            .iter()
            .map(|p| p.distance(out.center))
            .fold(5., f32::max)
            * 1.53;
        Ok(out)
    }
    fn draw(&mut self, renderer: &Arc<render::Renderer>, doc: &J, selected: &str) {
        let cache = (self.frame, selected.to_owned(), self.full, self.water);
        if self.drawn.as_ref() == Some(&cache) {
            return;
        }
        let atoms = list(&doc["atoms"]);
        let split = count(&doc["split"]);
        let residue = |i: usize| raw(&atoms[i][1]).rsplit_once(':').map_or("", |x| x.0);
        for slot in 0..2 {
            let x = &self.views[slot][self.frame];
            let mut mesh = mesh::Mesh::default();
            let mut pocket = HashSet::new();
            for (i, v) in x[..split].iter().enumerate() {
                if raw(&atoms[i][0]) != "H"
                    && (self.full
                        || residue(i) == selected
                        || x[split..].iter().enumerate().any(|(j, l)| {
                            raw(&atoms[split + j][0]) != "H" && l.distance_squared(*v) < 25.
                        }))
                {
                    pocket.insert(residue(i));
                }
            }
            let visible =
                |i: usize| raw(&atoms[i][0]) != "H" && (i >= split || pocket.contains(residue(i)));
            let color = |i: usize| {
                mesh::element(
                    raw(&atoms[i][0]),
                    if i >= split {
                        mesh::GOLD
                    } else if residue(i) == selected {
                        Vec3::new(0.9, 0.9, 0.9)
                    } else {
                        Vec3::new(0.41, 0.47, 0.54)
                    },
                )
            };
            let mut nearest = None;
            let mut best = 4.0;
            for (i, point) in x.iter().enumerate() {
                if !visible(i) {
                    continue;
                }
                if i >= split {
                    mesh.ball(*point, 0.25, color(i), 9, 14);
                } else if residue(i) == selected {
                    mesh.ball(*point, 0.14, color(i), 8, 10);
                    for j in split..x.len() {
                        let d = point.distance(x[j]);
                        if visible(j) && d <= best {
                            best = d;
                            nearest = Some((i, j));
                        }
                    }
                }
            }
            for b in list(&doc["bonds"]) {
                let (i, j) = (count(&b[0]), count(&b[1]));
                if i >= x.len() || j >= x.len() || !visible(i) || !visible(j) {
                    continue;
                }
                let center = (x[i] + x[j]) * 0.5;
                let rad = if i >= split {
                    0.116
                } else if residue(i) == selected {
                    0.09
                } else {
                    0.055
                };
                for k in [i, j] {
                    if i >= split && b[2] == 2 {
                        let off = (x[j] - x[i]).normalize_or_zero().any_orthonormal_vector() * 0.08;
                        for shift in [-off, off] {
                            mesh.cylinder(x[k] + shift, center + shift, 0.046, color(k));
                        }
                    } else {
                        mesh.cylinder(x[k], center, rad, color(k));
                    }
                }
            }
            if let Some((i, j)) = nearest {
                mesh.dash_tint(x[i], x[j], mesh::TEAL);
            }
            if self.water {
                for point in list(&self.shells[slot][self.frame]) {
                    let pos = Vec3::new(
                        num(&point[2]) as f32,
                        num(&point[3]) as f32,
                        num(&point[4]) as f32,
                    );
                    let (radius, color) = match raw(&point[0]) {
                        "O" => (0.18, Vec3::new(0.95, 0.25, 0.22)),
                        "Na" => (0.31, mesh::VIOLET),
                        "Cl" => (0.33, Vec3::new(0.24, 0.85, 0.36)),
                        _ => continue,
                    };
                    mesh.ball(pos, radius, color, 8, 12);
                }
            }
            renderer.update_dynamic(&mut self.draws[slot], &mesh);
        }
        self.drawn = Some(cache);
    }
}

impl Study {
    pub(super) fn compare_ui(
        &mut self,
        ui: &mut Ui,
        renderer: &Arc<render::Renderer>,
        layout: &mut crate::analysis_panel::Layout,
    ) {
        let d = &self.result;
        let p = &mut self.playback;
        let runs = list(&d["runs"]);
        if p.len() == 0 {
            return;
        }
        if runs.len() == 1 {
            ui.label("One complete run. Both views show the same trajectory.");
        }
        ui.horizontal_wrapped(|ui| {
            for (slot, prefix) in ["A", "B"].iter().enumerate() {
                egui::ComboBox::from_id_salt(("compare-leg", slot))
                    .width(176.)
                    .selected_text(format!("{prefix}    {}", label(&runs[p.choice[slot]])))
                    .show_ui(ui, |ui| {
                        for (idx, r) in runs.iter().enumerate() {
                            ui.selectable_value(&mut p.choice[slot], idx, label(r));
                        }
                    });
            }
            if ui.button("Reset view").clicked() {
                p.cam.reset_view();
            }
            ui.toggle_value(&mut p.full, "Whole solute");
            ui.toggle_value(&mut p.water, "Nearby solvent");
            layout.toggle(ui);
        });
        if p.ids != p.choice {
            self.swapping = true;
            let job = json!({"op":"load","key":d["key"],"left":p.choice[0],"right":p.choice[1]});
            self.send(job);
            return;
        }
        let now = ui.input(|i| i.time);
        if p.play {
            if now - p.last >= 1. / p.rate {
                p.frame = (p.frame + 1) % p.len();
                p.last = now;
            }
            ui.ctx().request_repaint_after(Duration::from_millis(20));
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button(if p.play { "Pause" } else { "Play" }).clicked() {
                p.play = !p.play;
                p.last = now
            }
            if ui.button("‹").clicked() {
                p.play = false;
                p.frame = p.frame.saturating_sub(1)
            }
            if ui.button("›").clicked() {
                p.play = false;
                p.frame = (p.frame + 1).min(p.len() - 1)
            }
            let end = p.len() - 1;
            ui.spacing_mut().slider_width = (ui.available_width() - 265.).clamp(105., 410.);
            if ui
                .add(egui::Slider::new(&mut p.frame, 0..=end).show_value(false))
                .changed()
            {
                p.play = false;
            }
            ui.label(format!(
                "{:.3} ps   ·   sample {}",
                num(&runs[0]["traces"]["ps"][p.sample[p.frame]]),
                p.sample[p.frame] + 1
            ));
            ui.add(
                egui::DragValue::new(&mut p.rate)
                    .range(1.0..=30.0)
                    .suffix(" fps"),
            );
        });
        muted(ui,format!("{} matched snapshots · protein Cα fit · select a residue in Contacts to follow its nearest pair",p.len()));
        if p.water {
            muted(ui,"Within 6 Å of ligand heavy atoms · red spheres are water O, violet Na⁺, green Cl⁻.");
        }
        layout.show(ui, "solvent", |ui| {
            ui.spacing_mut().item_spacing.y = 4.;
            ui.columns(2, |cols| {
                for (col, (key, name)) in cols.iter_mut().zip([
                    ("rmsd", "Ligand RMSD · Å"),
                    ("potential", "Box potential · kJ/mol"),
                ]) {
                    let series = |i: usize| {
                        list(&runs[p.ids[i]]["traces"][key])
                            .iter()
                            .map(J::as_f64)
                            .collect::<Option<Vec<_>>>()
                    };
                    if let (Some(a), Some(b)) = (series(0), series(1)) {
                        col.horizontal_wrapped(|ui| {
                            ui.strong(name);
                            muted(ui, "A solid   B dashed");
                        })
                        .response
                        .on_hover_text("All samples. Markers follow the saved 3D frames.");

                        let mut t = crate::chart::Trace::new(name, &a);
                        t.b = Some(&b);
                        t.focus = Some(p.sample[p.frame]);
                        t.height = (col.available_height() - 4.).max(64.);
                        t.show(col);
                    }
                }
            });
        });
        p.draw(renderer, d, &self.selected);
        let s = p.sample[p.frame];
        let extent = if p.full {
            p.views[0][0]
                .iter()
                .map(|x| x.distance(p.center))
                .fold(p.extent, f32::max)
                * 1.35
        } else {
            p.extent
        };
        // Ui::columns uses max_rect, which still contains the lower analysis
        // panel. Limit the camera's parent to the remaining scene before drawing.
        let scene = ui.available_rect_before_wrap();
        ui.scope_builder(egui::UiBuilder::new().max_rect(scene), |ui| {
            ui.set_clip_rect(ui.clip_rect().intersect(scene));
            ui.columns(2, |cols| {
                for (i, col) in cols.iter_mut().enumerate() {
                    let r = &runs[p.ids[i]];
                    col.strong(label(r));
                    let mask = count(&r["fp"][self.selected.as_str()]["bins"][s]);
                    let name = if mask & 8 != 0 {
                        "H geometry"
                    } else if mask > 0 {
                        "Contact"
                    } else {
                        "Outside 4 Å"
                    };
                    let text = if self.selected.is_empty() {
                        String::new()
                    } else {
                        format!("  ·  {}  {name}", self.selected)
                    };
                    muted(
                        col,
                        format!("RMSD {:.3} Å{text}", num(&r["traces"]["rmsd"][s])),
                    );
                    p.cam.interactive(
                        col,
                        renderer,
                        p.draws[i].iter().cloned().collect(),
                        None,
                        None,
                        None,
                        None,
                        Some(false),
                        None,
                        0.,
                        p.center,
                        extent,
                        true,
                    );
                }
            });
        });
    }
}

#[test]
fn view_frames_require_finite_vectors() {
    let raw =
        |v: f32| json!(base64::engine::general_purpose::STANDARD.encode(v.to_le_bytes().repeat(3)));
    assert!(coords(&raw(f32::NAN), 1).is_err());
    assert!(coords(&raw(1.), 2).is_err());
    assert_eq!(coords(&raw(1.), 1).unwrap(), vec![Vec3::ONE]);
}
