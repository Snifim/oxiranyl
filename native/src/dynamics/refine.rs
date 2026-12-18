//! A view onto a separate, checked synthetic graph. The docking study is never mutated.
use super::{session::Session, *};
use egui::{Color32, Pos2};
use glam::Quat;

#[derive(Default)]
pub(crate) struct Workspace {
    pub(crate) handle: Option<(Pos2, f32)>,
    session: Option<Session>,
    doc: J,
    history: Vec<J>,
    completed: usize,
    index: usize,
    pose: usize,
    note: String,
    confirmed: bool,
    product: bool,
    camera: render::Camera,
    selected: usize,
    group: usize,
    region: usize,
    stiffness: i32,
    compare: bool,
    grab: bool,
    target: Vec3,
    origin: Option<(Pos2, Vec3)>,
    draw: Option<render::Draw>,
    dirty: bool,
    pending: &'static str,
    kcal: bool,
    hydrogens: bool,
}

fn xyz(frame: &J) -> Vec<Vec3> {
    list(&frame["xyz"]).iter().map(vec3).collect()
}
fn offset(camera: &render::Camera, scale: f32, delta: egui::Vec2, depth: f32) -> Vec3 {
    camera.rot.inverse() * Vec3::new(delta.x / scale, -delta.y / scale, depth)
}
fn accepted(row: &J, count: usize) -> bool {
    list(&row["xyz"]).len() == count
        && list(&row["xyz"]).iter().all(|p| {
            list(p).len() == 3
                && list(p)
                    .iter()
                    .all(|a| a.as_f64().is_some_and(|n| n.abs() < 100.))
        })
}
fn trace(ui: &mut Ui, data: &J, unit: f64) {
    let vals: Vec<_> = list(data)
        .iter()
        .filter_map(J::as_f64)
        .map(|v| v / unit)
        .collect();
    if vals.len() < 2 {
        return;
    }
    let low = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let high = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let (rect, _) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 64.), egui::Sense::hover());
    let paint = ui.painter();
    paint.rect_filled(rect, 8., ui.visuals().faint_bg_color);
    let r = rect.shrink(7.);
    let pts = vals
        .iter()
        .enumerate()
        .map(|(i, v)| {
            Pos2::new(
                r.left() + r.width() * i as f32 / (vals.len() - 1) as f32,
                r.bottom() - r.height() * ((v - low) / (high - low).max(1e-8)) as f32,
            )
        })
        .collect();
    paint.add(egui::Shape::line(
        pts,
        egui::Stroke::new(1.8_f32, Color32::from_rgb(47, 166, 143)),
    ));
}
impl Workspace {
    fn busy(&self) -> bool {
        self.session.as_ref().is_some_and(Session::busy)
    }
    fn result(&self) -> &J {
        self.index
            .checked_sub(1)
            .and_then(|i| self.history.get(i))
            .unwrap_or(&J::Null)
    }
    fn frame(&self) -> &J {
        if self.index == 0 {
            &self.doc
        } else if self.product {
            &self.result()["poses"][self.pose]
        } else {
            self.result()
        }
    }
    fn restart(&mut self, product: bool, checkpoint: Option<J>) {
        let kind = if product { "disulfide" } else { "thiols" };
        *self = Self {
            product,
            stiffness: 2000,
            region: 1,
            compare: true,
            grab: !product,
            session: Some(Session::new()),
            ..Default::default()
        };
        self.camera.rot = if product {
            Quat::from_rotation_x(0.65)
        } else {
            Quat::from_rotation_y(-0.85)
        };
        let req = if let Some(record) = checkpoint {
            json!({"op":"replay","record":record})
        } else {
            json!({"op":"open","kind":kind})
        };
        self.send("Opening example", req)
    }
    fn send(&mut self, label: &'static str, command: J) {
        self.note.clear();
        self.pending = label;
        self.confirmed = false;
        if let Some(s) = &mut self.session {
            if let Err(e) = s.submit(command) {
                self.stop(e)
            }
        }
    }
    fn stop(&mut self, why: String) {
        self.session = None;
        self.note = why;
        self.confirmed = false;
        self.origin = None;
        self.target = Vec3::ZERO;
        self.dirty = true;
        self.pending = "";
    }
    pub(crate) fn poll(&mut self, ctx: &egui::Context) {
        if !self.busy() {
            return;
        }
        ctx.request_repaint_after(std::time::Duration::from_millis(20));
        let rev = self.doc["revision"].as_str().unwrap_or("");
        if let Some(response) = self.session.as_mut().unwrap().poll(rev) {
            if let Err(e) = response.and_then(|j| self.apply(j)) {
                self.stop(e)
            }
        }
    }
    fn apply(&mut self, mut data: J) -> Result<(), String> {
        if self.doc.is_null() {
            let atoms = list(&data["topology"]["atoms"]);
            let n = atoms.len();
            if !matches!(n,54|56) || !accepted(&data,n) || !list(&data["topology"]["bonds"]).iter().all(
               |b|matches!((b[0].as_u64(),b[1].as_u64()),(Some(a),Some(c)) if a<n as u64 && c<n as u64)){
                return Err("Invalid topology.".into())
            }
            self.selected = atoms
                .iter()
                .position(|a| a["id"] == "B:2:SG")
                .ok_or("No ligand handle.")?;
            self.product = data["topology"]["kind"] == "disulfide";
            let replay = data["replay"].take();
            self.doc = data;
            self.pending = "";
            self.dirty = true;
            if replay.is_null() {
                return Ok(());
            }
            self.stop("Saved result · read only. Reopen an example for a new session.".into());
            self.grab = false;
            if let Some(id) = replay["command"]["ids"][0]
                .as_u64()
                .filter(|&x| x >= n as u64 / 2 && x < n as u64)
            {
                self.selected = id as usize;
            }
            data = replay;
        }
        let n = list(&self.doc["xyz"]).len();
        if self.product {
            let rows = list(&data["poses"]);
            if rows.len() != 10
                || !rows
                    .iter()
                    .all(|r| accepted(r, n) && r["total"].is_number())
            {
                return Err("Incomplete torsion scan.".into());
            }
        } else if !accepted(&data, n)
            || data["total"].as_f64().is_none()
            || (self.session.is_some() && data["command"]["base"] != *self.base())
        {
            return Err("Unrecognized or stale minimization frame.".into());
        }
        if data["revision"] != self.doc["revision"] {
            return Err("Topology revision changed.".into());
        }
        self.history.truncate(self.index);
        self.history.push(data);
        self.completed += 1;
        self.to(self.history.len());
        self.pending = "";
        Ok(())
    }
    fn base(&self) -> &J {
        if self.index == 0 {
            &self.doc["original"]
        } else {
            &self.result()["frame"]
        }
    }
    fn to(&mut self, n: usize) {
        self.index = n;
        self.pose = 0;
        self.target = Vec3::ZERO;
        self.origin = None;
        self.dirty = true;
        self.confirmed = false;
    }
    fn ids(&self) -> Vec<usize> {
        let atoms = list(&self.doc["topology"]["atoms"]);
        let residue = atoms[self.selected]["id"]
            .as_str()
            .unwrap()
            .split(':')
            .nth(1)
            .unwrap();
        (atoms.len() / 2..atoms.len())
            .filter(|&i| match self.group {
                0 => i == self.selected,
                1 => atoms[i]["id"].as_str().unwrap().split(':').nth(1) == Some(residue),
                _ => true,
            })
            .collect()
    }
    fn calculate(&mut self, release: bool) {
        if !self.confirmed || self.busy() || self.session.is_none() || self.completed >= 32 {
            return;
        }
        if self.product {
            self.send(
                "Scanning 72 torsion pairs",
                json!({"op":"scan","confirmed":true,"revision":self.doc["revision"]}),
            );
        } else {
            self.send("Minimizing",json!({"op":"minimize","revision":self.doc["revision"],
                "base":self.base(),"confirmed":true,"mode":(["ligand","side","all"][self.region]),
                "k":if release{0}else{self.stiffness},"ids":self.ids(),"delta":self.target.to_array()}))
        }
    }
    fn edit(&mut self) {
        self.confirmed = false;
        self.dirty = true
    }
    fn renderer(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>) {
        let atoms = list(&self.doc["topology"]["atoms"]);
        let n = atoms.len() / 2;
        let orig = xyz(&self.doc);
        let mut x = xyz(self.frame());
        let center = orig.iter().sum::<Vec3>() / orig.len() as f32;
        let extent = if self.product { 10.0 } else { 7.6 };
        let rect = ui.available_rect_before_wrap();
        let scale = self.camera.zoom * rect.width().min(rect.height()).max(1.) / (2. * extent);
        let moving = self.grab && !self.product && !self.busy() && self.session.is_some();
        let ids = self.ids();
        for i in &ids {
            x[*i] += self.target;
        }
        let hit = |p: Pos2| {
            let shown: Vec<_> = (n..x.len())
                .filter(|&i| self.hydrogens || atoms[i]["element"] != "H")
                .collect();
            let pts: Vec<_> = shown.iter().map(|&i| x[i]).collect();
            crate::view::pick_atom(&self.camera, rect, center, extent, &pts, p).map(|j| shown[j])
        };
        let (down, pressed, pos, shift) = ui.input(|i| {
            (
                i.pointer.primary_down(),
                i.pointer.primary_pressed(),
                i.pointer.interact_pos(),
                i.modifiers.shift,
            )
        });
        if moving && down && !shift {
            if let Some(p) = pos {
                if pressed && rect.contains(p) && ui.rect_contains_pointer(rect) {
                    if let Some(id) = hit(p) {
                        if id != self.selected {
                            self.selected = id;
                            self.target = Vec3::ZERO;
                        }
                        self.origin = Some((p, self.target));
                        self.dirty = true;
                        self.confirmed = false;
                    }
                }
                if let Some((start, base)) = self.origin {
                    let point =
                        (base + offset(&self.camera, scale, p - start, 0.)).clamp_length_max(2.);
                    if self.target != point {
                        self.target = point;
                        self.confirmed = false;
                    }
                    self.dirty = true;
                }
            }
        } else {
            self.origin = None;
        }
        if self.dirty {
            let mut x = xyz(self.frame());
            for i in self.ids() {
                x[i] += self.target;
            }
            let mut model = mesh::Mesh::default();
            let hidden = |i: usize| !self.hydrogens && atoms[i]["element"] == "H";
            let color = |i: usize| {
                mesh::element(
                    atoms[i]["element"].as_str().unwrap(),
                    if i < n {
                        Vec3::new(0.52, 0.60, 0.67)
                    } else {
                        mesh::GOLD
                    },
                )
            };
            for (i, p) in x.iter().enumerate() {
                if hidden(i) {
                    continue;
                }
                let rad = if atoms[i]["element"] == "H" {
                    0.11
                } else if i == self.selected {
                    0.31
                } else {
                    0.225
                };
                model.ball(*p, rad, color(i), 16, 24);
                if self.compare && orig[i].distance(*p) > 0.1 {
                    model.ball(orig[i], 0.09, mesh::VIOLET, 8, 12);
                }
            }
            for b in list(&self.doc["topology"]["bonds"]) {
                let (i, j) = (num(&b[0]) as usize, num(&b[1]) as usize);
                if hidden(i) || hidden(j) {
                    continue;
                }
                let mid = (x[i] + x[j]) * 0.5;
                for (index, end) in [(i, j), (j, i)] {
                    if b[2] == 2 {
                        let axis = (x[end] - x[index]).normalize_or_zero();
                        let off = if axis.length_squared() > 0.5 {
                            axis.any_orthonormal_vector() * 0.072
                        } else {
                            Vec3::ZERO
                        };
                        for d in [-off, off] {
                            model.cylinder(x[index] + d, mid + d, 0.046, color(index));
                        }
                    } else {
                        model.cylinder(
                            x[index],
                            mid,
                            if index < n { 0.078 } else { 0.104 },
                            color(index),
                        );
                    }
                }
                if self.compare && (orig[i].distance(x[i]) > 0.1 || orig[j].distance(x[j]) > 0.1) {
                    model.cylinder(orig[i], orig[j], 0.034, mesh::VIOLET);
                }
            }
            if self.target.length() > 0.05 {
                let end = x[self.selected];
                model.dash_tint(end - self.target, end, mesh::TEAL);
            }
            self.draw = renderer.upload(&model);
            self.dirty = false;
        }
        let (rect, _) = self.camera.interactive(
            ui,
            renderer,
            self.draw.iter().cloned().collect(),
            None,
            None,
            None,
            None,
            None,
            None,
            0.,
            center,
            extent,
            self.origin.is_none(),
        );
        let v =
            self.camera.rot * (vec3(&self.frame()["xyz"][self.selected]) + self.target - center);
        let p = rect.center() + self.camera.pan + egui::vec2(v.x, -v.y) * scale;
        self.handle = Some((p, scale));
        let painter = ui.painter_at(rect);
        painter.circle_stroke(p, 0.32 * scale + 4., (1.5, Color32::from_rgb(66, 192, 172)));
        if self.target.length() > 0.02 {
            let d = self.camera.rot * self.target;
            let vec = egui::vec2(d.x, -d.y) * scale;
            if vec.length() > 4. {
                painter.arrow(p - vec, vec, (1.6, Color32::from_rgb(66, 192, 172)));
            }
        }
    }
    fn checkpoint(&self) -> J {
        json!({"schema":"oxiranyl-refinement/1","kind":self.doc["topology"]["kind"],
            "revision":self.doc["revision"],"original":self.doc["original"],"result":self.result(),
            "exportedBy":crate::provenance::record()})
    }
    fn metrics(&mut self, ui: &mut Ui) {
        ui.separator();
        let preview = self.target.length() > 0.;
        if preview {
            ui.strong("Geometry preview · no energies");
        } else if self.index > 0 {
            ui.horizontal_wrapped(|ui| {
                ui.selectable_value(&mut self.kcal, false, "kJ/mol");
                ui.selectable_value(&mut self.kcal, true, "kcal/mol");
            });
            let unit = if self.kcal { 4.184 } else { 1. };
            if self.product {
                ui.label("72 candidates · 10 lowest potentials");
                let mut rank = self.pose + 1;
                if ui
                    .add(egui::Slider::new(&mut rank, 1..=10).text("Rank"))
                    .changed()
                {
                    self.pose = rank - 1;
                    self.dirty = true;
                }
                let f = self.frame();
                ui.label(format!(
                    "Potential   {:.2}    Δ from first   {:.2}",
                    num(&f["total"]) / unit,
                    (num(&f["total"]) - num(&self.result()["poses"][0]["total"])) / unit
                ));
                small(
                    ui,
                    &format!("S–S shift {}°   ·   S–Cβ shift {}°", f["phi"], f["chi"]),
                );
                small(
                    ui,
                    "Fixed product · no experimental reference or affinity estimate.",
                );
            } else {
                let r = self.result();
                ui.label(format!(
                    "{}  ·  {} iterations",
                    if r["converged"] == true {
                        "Converged"
                    } else {
                        "Tolerance unmet"
                    },
                    r["iterations"]
                ));
                ui.label(format!("RMS force   {:.2} kJ/mol/nm", num(&r["rms"])));
                trace(ui, &r["trace"], unit);
                small(ui, "Potential vs. iteration · no elapsed simulation time");
                for (label, key) in [
                    ("Initial", "initial"),
                    ("Molecular", "physical"),
                    ("Boundary", "boundary"),
                    ("Cursor", "tug"),
                    ("Final total", "total"),
                ] {
                    ui.horizontal(|ui| {
                        ui.label(label);
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.monospace(format!("{:.3}", num(&r[key]) / unit));
                        });
                    });
                }
                small(
                    ui,
                    &format!(
                        "Applied k {} · {} region · potential energy cannot establish affinity.",
                        r["command"]["k"],
                        r["command"]["mode"].as_str().unwrap_or("saved")
                    ),
                );
            }
        }
        let a = list(&self.doc["topology"]["atoms"]);
        let n = a.len() / 2;
        let orig = xyz(&self.doc);
        let mut x = xyz(self.frame());
        for i in self.ids() {
            x[i] += self.target;
        }
        let mut d = f32::INFINITY;
        let mut name = "";
        let mut largest = 0.0_f32;
        let mut sum = 0.;
        let mut count = 0;
        for i in 0..x.len() {
            if a[i]["element"] == "H" {
                continue;
            }
            if i < n {
                largest = largest.max(orig[i].distance(x[i]));
                let v = x[i].distance(x[self.selected]);
                if v < d {
                    d = v;
                    name = a[i]["id"].as_str().unwrap();
                }
            } else {
                if self.product && matches!(a[i]["id"].as_str(), Some("B:2:SG" | "B:2:CB")) {
                    continue;
                }
                sum += x[i].distance_squared(orig[i]);
                count += 1;
            }
        }
        ui.separator();
        ui.strong("Geometry   ·   original frame");
        small(ui,&format!("Nearest A atom to handle   {name}  {d:.2} Å\nB RMSD · {count} heavy atoms   {:.2} Å\nLargest A heavy-atom shift   {largest:.2} Å",(sum/count as f32).sqrt()));
        small(
            ui,
            if self.product {
                "B RMSD excludes the S and Cβ linkage atoms. This is displacement from the starting model."
            } else {
                "Proximity alone cannot identify a hydrogen bond."
            },
        );
    }
    fn inspector(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        ui.set_max_width(ui.available_width());
        ui.heading(if self.product {
            "Disulfide scan"
        } else {
            "Local refinement"
        });
        small(
            ui,
            "Synthetic Gly–Cys–Gly pair   ·   ff14SB\nOpenMM CPU   ·   vacuum   ·   explicit H",
        );
        if self.product {
            ui.label("Preformed S–S link · A and B Cys 2");
            small(ui,"Rotate B around S–S and S–Cβ. Chain A and the linkage stay fixed. No reaction or CP-17 simulation.");
        } else {
            ui.strong(format!(
                "Ligand   {}",
                self.doc["topology"]["atoms"][self.selected]["id"]
                    .as_str()
                    .unwrap()
            ));
            ui.add_enabled_ui(!self.busy() && self.session.is_some(), |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (i, s) in ["Atom", "Residue", "Ligand"].iter().enumerate() {
                        if ui.selectable_value(&mut self.group, i, *s).changed() {
                            self.edit()
                        }
                    }
                });
                let mut depth = 0.;
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("Target   {:.2} Å", self.target.length()));
                    if ui.button("− depth").clicked() {
                        depth = -0.1
                    }
                    if ui.button("+ depth").clicked() {
                        depth = 0.1
                    }
                    if ui.button("Clear").clicked() {
                        self.target = Vec3::ZERO;
                        self.edit()
                    }
                });
                if depth != 0. {
                    self.target = (self.target + offset(&self.camera, 1., egui::Vec2::ZERO, depth))
                        .clamp_length_max(2.);
                    self.edit();
                }
                if ui
                    .add(egui::Slider::new(&mut self.stiffness, 100..=4000).text("Stiffness"))
                    .changed()
                {
                    self.confirmed = false;
                }
                small(ui, "kJ/mol/nm² · per-atom pull capped at 400 kJ/mol/nm");
                ui.label("Response of chain A");
                ui.horizontal_wrapped(|ui| {
                    for (i, name) in ["Restrained", "Cys side chain", "All"].iter().enumerate() {
                        if ui.selectable_value(&mut self.region, i, *name).changed() {
                            self.confirmed = false;
                        }
                    }
                });
                small(
                    ui,
                    "Weaker tethers on mobile atoms. All neighbors remain present.",
                );
            });
        }
        if self.busy() {
            ui.horizontal_wrapped(|ui| {
                ui.spinner();
                ui.label(self.pending);
                if ui.button("Cancel").clicked() {
                    self.stop("Cancelled · last accepted frame retained.".into());
                }
            });
        } else if self.session.is_some() {
            if self.completed >= 32 {
                ui.label("Session limit reached. Save a checkpoint and restart.");
            } else {
                ui.add_enabled_ui(!jobs.busy(),|ui|{
                    ui.checkbox(&mut self.confirmed,"Authorize this synthetic calculation");
                    ui.horizontal_wrapped(|ui|{
                        let lab=if self.product{"Scan torsions"}else{"Minimize to target"};
                        if ui.add_enabled(self.confirmed,egui::Button::new(lab)).clicked(){self.calculate(false)}
                        if !self.product && ui.add_enabled(self.confirmed && self.index>0,egui::Button::new("Release & relax"))
                            .on_hover_text("Remove the cursor force and minimize again. Boundary restraints stay active.").clicked(){self.calculate(true)}
                    });
                });
            }
        }
        if self.completed >= 32
            && self.session.is_some()
            && ui.button("Start fresh session").clicked()
        {
            self.restart(self.product, None);
            return;
        }
        if self.index > 0
            && self.doc["exportedBy"].is_null()
            && !self.busy()
            && self.target.length() == 0.
            && ui.button("Save checkpoint…").clicked()
        {
            jobs.status = save(
                "refinement.json",
                &serde_json::to_vec(&self.checkpoint()).unwrap(),
            );
        }
        self.metrics(ui);
        if !self.product && self.index > 0 && self.target.length() == 0. {
            let r = self.result();
            ui.collapsing("Hydrogen bond geometry",|ui|{
                let hits=list(&r["hydrogen"]);
                ui.label(format!("{} interchain candidates",hits.len()));
                for h in hits{
                    ui.label(h["pair"].as_str().unwrap_or("Unknown pair"));
                    small(ui,&format!("H–A {:.2} Å    D–H–A {:.1}°",num(&h["distance"]),num(&h["angle"])));
                }
                small(ui,"Explicit N/O donor, terminal oxygen acceptor, D–A 2–3.5 Å, H–A ≤2.5 Å, angle ≥120°. One minimized frame.");
            });
        }
    }
    pub fn ui(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>, jobs: &mut Jobs) {
        ui.horizontal_wrapped(|ui| {
            ui.add_enabled_ui(!self.busy(), |ui| {
                for (s, p) in [("Unlinked peptides", false), ("Fixed product", true)] {
                    if ui
                        .selectable_label(self.product == p && self.session.is_some(), s)
                        .on_hover_text("Open a fresh synthetic session. Save results first.")
                        .clicked()
                        && (self.session.is_none() || self.product != p)
                    {
                        self.restart(p, None);
                    }
                }
                if ui.button("Open checkpoint…").clicked() {
                    pick(&["json"], 180000, |app, file| {
                        let w = &mut app.motion.refine;
                        match file.and_then(|(_, s)| {
                            serde_json::from_str::<J>(&s)
                                .map_err(|_| "Invalid checkpoint.".to_string())
                        }) {
                            Ok(j) if j["schema"] == "oxiranyl-refinement/1" => {
                                w.restart(j["kind"] == "disulfide", Some(j))
                            }
                            _ => w.note = "Choose an Oxiranyl refinement checkpoint.".into(),
                        }
                    });
                }
            });
        });
        if !self.history.is_empty() && self.session.is_some() {
            small(
                ui,
                "Save a checkpoint before opening another example. Switching resets the session.",
            );
        }
        if !self.note.is_empty() {
            ui.label(&self.note);
        }
        if self.doc.is_null() {
            if self.busy() {
                ui.spinner();
                ui.label(self.pending);
                if ui.button("Cancel").clicked() {
                    self.stop("Stopped.".into())
                }
            } else {
                ui.add_space(18.);
                ui.heading("Explore a synthetic binding site");
                ui.label("Choose Unlinked peptides to drag a ligand or Fixed product to explore two torsions of a disulfide.");
                small(ui,"Each example has its own graph. Save a checkpoint before switching. No calculation starts on open.");
            }
            return;
        }
        ui.horizontal_wrapped(|ui| {
            if !self.product && self.session.is_some() {
                ui.toggle_value(&mut self.grab, "Grab B");
            }
            if ui
                .toggle_value(&mut self.compare, "Original overlay")
                .changed()
            {
                self.dirty = true;
            }
            if ui.toggle_value(&mut self.hydrogens, "Hydrogens").changed() {
                if !self.hydrogens && self.doc["topology"]["atoms"][self.selected]["element"] == "H"
                {
                    self.selected = list(&self.doc["topology"]["atoms"])
                        .iter()
                        .position(|a| a["id"] == "B:2:SG")
                        .unwrap();
                    self.target = Vec3::ZERO;
                    self.confirmed = false;
                }
                self.dirty = true;
            }
            if ui.button("Reset view").clicked() {
                self.camera.reset_view();
            }
            if ui
                .add_enabled(!self.busy() && self.index > 0, egui::Button::new("Undo"))
                .clicked()
            {
                self.to(self.index - 1)
            }
            if ui
                .add_enabled(
                    !self.busy() && self.index < self.history.len(),
                    egui::Button::new("Redo"),
                )
                .clicked()
            {
                self.to(self.index + 1)
            }
            if ui
                .add_enabled(!self.busy(), egui::Button::new("Restore original"))
                .clicked()
            {
                self.to(0)
            }
        });
        small(
            ui,
            if self.product {
                "Synthetic covalent product   ·   drag to orbit   ·   scroll to zoom"
            } else if self.target.length() > 0. {
                "Geometric preview   ·   bonds may stretch   ·   minimize starts from the last accepted geometry"
            } else if self.grab && self.session.is_some() {
                "Drag a gold-chain atom to set a target   ·   drag empty space to orbit   ·   scroll to zoom"
            } else {
                "Drag to orbit   ·   scroll to zoom   ·   violet shows original coordinates"
            },
        );
        let size = ui.available_size();
        let side = size.x >= 635.;
        let canvas = if side {
            egui::vec2(size.x - 334., size.y)
        } else {
            egui::vec2(size.x, size.y * 0.43)
        };
        let body = |ui: &mut Ui| {
            ui.allocate_ui_with_layout(canvas, egui::Layout::top_down(egui::Align::Min), |ui| {
                ui.set_max_size(canvas);
                self.renderer(ui, renderer);
            });
            let panel = if side {
                egui::vec2(320., size.y)
            } else {
                ui.available_size()
            };
            ui.allocate_ui_with_layout(panel, egui::Layout::top_down(egui::Align::Min), |ui| {
                ui.set_max_size(panel);
                egui::ScrollArea::vertical()
                    .id_salt("refinement")
                    .auto_shrink([false, false])
                    .show(ui, |ui| self.inspector(ui, jobs));
            });
        };
        if side {
            ui.horizontal_top(body);
        } else {
            ui.vertical(body);
        }
    }
}

#[test]
fn screen_target_uses_camera_frame() {
    let mut cam = render::Camera::default();
    cam.rot = Quat::from_rotation_y(0.9);
    let p = offset(&cam, 20., egui::vec2(20., -10.), 0.25);
    assert!((cam.rot * p - Vec3::new(1., 0.5, 0.25)).length() < 1e-5);
}

// The explicit app check exercises the same process and history as the inspector.
impl Workspace {
    pub(crate) fn capture_step(&mut self, step: usize, first: bool) -> bool {
        if first {
            match step {
                0 => self.restart(false, None),
                1 => {}
                2 => {
                    assert!(self.target.length() > 0.5 && self.origin.is_none());
                    assert_eq!(self.selected, 42);
                    self.confirmed = true;
                    self.calculate(false);
                }
                3 => {
                    self.confirmed = true;
                    self.calculate(true);
                }
                4 => {
                    let cp = self.checkpoint();
                    self.restart(
                        false,
                        Some(serde_json::from_slice(&serde_json::to_vec(&cp).unwrap()).unwrap()),
                    );
                }
                5 => self.restart(true, None),
                6 => {
                    self.confirmed = true;
                    self.calculate(false);
                }
                _ => {
                    self.to(0);
                    self.to(1);
                    assert_eq!(self.result()["evaluated"], 72);
                    self.to(0);
                    self.confirmed = true;
                    self.calculate(false);
                    self.stop("Cancelled · last accepted frame retained.".into());
                    assert!(self.session.is_none());
                }
            }
        }
        if self.busy() {
            return false;
        }
        assert!(!self.doc.is_null(), "{}", self.note);
        match step {
            1 => {}
            2 | 3 => {
                assert_eq!(self.index, step - 1, "{}", self.note);
                assert_eq!(
                    self.result()["command"]["k"],
                    if step == 2 { 2000 } else { 0 }
                );
            }
            4 => assert!(self.index == 1 && self.session.is_none(), "{}", self.note),
            6 => assert_eq!(self.result()["evaluated"], 72, "{}", self.note),
            7 => assert_eq!(self.frame()["xyz"], self.doc["xyz"]),
            _ => (),
        }
        true
    }
}
