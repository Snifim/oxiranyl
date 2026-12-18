//! Bound study view with immutable source and accepted endpoints, plus a transient playback cursor.
mod audit;
mod complex;
mod timeline;
mod tracking;
use super::{session::Session, *};
use complex::split;
use egui::{Color32, Pos2};
use glam::Quat;

#[derive(Default)]
pub(crate) struct Workspace {
    pub(crate) handle: Option<(Pos2, f32)>,
    session: Option<Session>,
    doc: J,
    history: Vec<J>,
    parents: Vec<usize>,
    model: complex::Model,
    tracking: tracking::Tracker,
    pending_pair: J,
    player: timeline::Player,
    temperature: i32,
    steps: i32,
    seed: i32,
    pub(crate) back: bool,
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
    turn: Option<Quat>,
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
                    .all(|a| a.as_f64().is_some_and(|n| n.abs() < 10000.))
        })
}
fn trace(ui: &mut Ui, data: &J, unit: f64, focus: usize) {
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
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 43.), egui::Sense::hover());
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
    let xpos = r.left() + r.width() * focus.min(vals.len() - 1) as f32 / (vals.len() - 1) as f32;
    paint.vline(
        xpos,
        r.y_range(),
        egui::Stroke::new(1.0_f32, ui.visuals().text_color()),
    );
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
        self.begin(if product { "disulfide" } else { "thiols" }, checkpoint)
    }
    fn begin(&mut self, kind: &str, checkpoint: Option<J>) {
        let product = kind == "disulfide";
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
            self.pending_pair = record["viewPair"].clone();
            json!({"op":"replay","record":record})
        } else {
            json!({"op":"open","kind":kind})
        };
        self.send("Opening example", req)
    }
    fn send(&mut self, label: &'static str, command: J) {
        self.player.live = None;
        self.player.playing = false;
        self.note.clear();
        self.pending = label;
        self.model.armed = false;
        self.confirmed = false;
        if let Some(s) = &mut self.session {
            if let Err(e) = s.submit(command) {
                self.stop(e)
            }
        }
    }
    fn stop(&mut self, why: String) {
        self.session = None;
        self.player.live = None;
        if !self.model.snapshot.is_null() && self.doc.is_null() {
            let cam = self.camera.clone();
            self.dock(self.model.snapshot.clone(), &cam);
        }
        self.note = why;
        self.confirmed = false;
        self.origin = None;
        self.target = Vec3::ZERO;
        self.turn = None;
        self.dirty = true;
        self.pending = "";
    }
    pub(crate) fn poll(&mut self, ctx: &egui::Context) {
        if !self.busy() {
            return;
        }
        ctx.request_repaint_after(std::time::Duration::from_millis(20));
        let rev = self.doc["revision"].as_str().unwrap_or("");
        let rev = rev.to_owned();
        for _ in 0..12 {
            let Some(response) = self.session.as_mut().unwrap().poll(&rev) else {
                break;
            };
            if let Err(e) = response.and_then(|j| self.apply(j)) {
                self.stop(e);
                break;
            }
            if !self.busy() {
                break;
            }
        }
    }
    fn apply(&mut self, mut data: J) -> Result<(), String> {
        if self.doc.is_null() {
            let atoms = list(&data["topology"]["atoms"]);
            let n = atoms.len();
            if !complex::read_model(&data) {
                return Err("Invalid topology.".into());
            }
            self.selected = atoms
                .iter()
                .position(|a| a["id"] == "B:2:SG")
                .unwrap_or_else(|| split(&data));
            if self.selected < split(&data) {
                return Err("Invalid ligand selection.".into());
            }
            self.temperature = 298;
            self.steps = 100;
            self.seed = 17001;
            self.model.lines = true;
            self.model.snapshot = J::Null;
            self.model.full = data["topology"]["kind"] == "helix";
            if data["topology"]["example"] == "1IEP" {
                self.group = 2;
                self.region = 3;
                self.model.full = false;
                self.model.hide_ribbon = true;
                self.compare = false;
                self.model.pin = Some("A:318".into());
            }
            if self.model.full {
                self.camera.rot = Quat::from_rotation_x(-0.62);
                self.camera.zoom = 1.28;
            }
            self.product = data["topology"]["kind"] == "disulfide";
            let branches = data
                .as_object_mut()
                .and_then(|obj| obj.remove("branches"))
                .unwrap_or_default();
            let selected = data["selected"].as_u64().unwrap_or_default() as usize;
            let replay = data
                .as_object_mut()
                .and_then(|obj| obj.remove("replay"))
                .unwrap_or_default();
            self.doc = data;
            self.restore_view_pair();
            self.pending = "";
            self.dirty = true;
            if branches.is_array() {
                self.stop("Branch archive · read only. Select a result to replay.".into());
                self.grab = false;
                for branch in list(&branches) {
                    let parent = branch["parent"].as_u64().unwrap_or(u64::MAX) as usize;
                    if parent > self.history.len() {
                        return Err("Invalid branch parent.".into());
                    }
                    self.index = parent;
                    self.apply(branch["result"].clone())?;
                }
                if selected == 0 || selected > self.history.len() {
                    return Err("Invalid result selection.".into());
                }
                self.to(selected);
                return Ok(());
            }
            if replay.is_null() {
                return Ok(());
            }
            self.stop("Saved result · read only. Reopen an example for a new session.".into());
            self.grab = false;
            if let Some(id) = replay["command"]["ids"][0]
                .as_u64()
                .filter(|&x| x >= split(&self.doc) as u64 && x < n as u64)
            {
                self.selected = id as usize;
            }
            data = replay;
        }
        let n = list(&self.doc["xyz"]).len();
        if data["preview"].is_object() {
            if data["base"] != *self.base() {
                return Err("Stale preview.".into());
            }
            let row = data["preview"].take();
            let points = timeline::decode(&row, n)?;
            self.player.live = Some((row, points));
            self.target = Vec3::ZERO;
            self.turn = None;
            self.dirty = true;
            return Ok(());
        }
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
        if !self.product {
            timeline::validate(&data, n)?;
        }
        self.parents.push(self.index);
        self.history.push(data);
        self.completed += 1;
        self.to(self.history.len());
        if !self.product && list(&self.result()["samples"]).len() > 1 {
            self.player.cursor = 0;
            self.player.playing = true;
        }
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
        self.player.live = None;
        self.player.playing = false;
        self.model.armed = false;
        self.player.cursor = list(&self.result()["samples"]).len().saturating_sub(1);
        self.pose = 0;
        self.target = Vec3::ZERO;
        self.turn = None;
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
        (split(&self.doc)..atoms.len())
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
        let target = self.target;
        let turn = self.turn;
        self.to(self.index);
        self.target = target;
        self.turn = turn;
        if self.product {
            self.send(
                "Scanning 72 torsion pairs",
                json!({"op":"scan","confirmed":true,"revision":self.doc["revision"]}),
            );
        } else {
            let original = self.points();
            let moved = self.moved();
            let shifts = self
                .ids()
                .iter()
                .map(|&i| (moved[i] - original[i]).to_array())
                .collect::<Vec<_>>();
            if shifts
                .iter()
                .any(|d| Vec3::from_array(*d).length() > 2.0001)
            {
                self.note =
                    "Each target can move up to 2 Å. Reduce rotation or translation.".to_owned();
                self.model.armed = false;
                return;
            }
            self.send("Minimizing",json!({"op":"minimize","revision":self.doc["revision"],
                "base":self.base(),"confirmed":true,"mode":self.mode(),"stream":true,"mobile":self.mobile(),
                "k":if release{0}else{self.stiffness},"ids":self.ids(),"delta":self.target.to_array(),"shifts":shifts}))
        }
    }
    fn changed(&self) -> bool {
        self.turn.is_some() || self.target != Vec3::ZERO
    }
    fn moved(&self) -> Vec<Vec3> {
        let mut x = self.points();
        if self.changed() {
            let ids = self.ids();
            let center = ids.iter().map(|&i| x[i]).sum::<Vec3>() / (ids.len().max(1) as f32);
            for i in ids {
                x[i] = center + self.turn.unwrap_or(Quat::IDENTITY) * (x[i] - center) + self.target;
            }
        }
        x
    }
    fn mode(&self) -> &'static str {
        ["ligand", "side", "all", "pocket", "free", "rigid"][self.region]
    }
    fn mobile(&self) -> Vec<String> {
        if matches!(self.region, 1 | 3) {
            self.model.mobile.iter().cloned().collect()
        } else {
            vec![]
        }
    }
    fn md_ready(&self) -> bool {
        let r = self.result();
        r["converged"] == true
            && r["command"]["k"] == 0
            && r["command"]["mode"] == self.mode()
            && r["command"]["mobile"] == json!(self.mobile())
            && !self.changed()
            && self.final_frame()
    }
    fn run_md(&mut self) {
        if !self.confirmed || !self.md_ready() || self.busy() || self.completed >= 32 {
            return;
        }
        self.send("Dynamics",json!({"op":"md","stream":true,"base":self.base(),"revision":self.doc["revision"],
            "confirmed":true,"mode":self.mode(),"mobile":self.mobile(),"k":0,"ids":self.ids(),"delta":[0.,0.,0.],
            "steps":self.steps,"temperature":self.temperature,"seed":self.seed}));
    }
    fn edit(&mut self) {
        self.confirmed = false;
        self.dirty = true
    }
    fn renderer(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>) {
        let atoms = list(&self.doc["topology"]["atoms"]);
        let n = split(&self.doc);
        let orig = xyz(&self.doc);
        let x = self.moved();
        let (center, extent) = self.framing(&orig);
        let rect = ui.available_rect_before_wrap();
        let scale = self.camera.zoom * rect.width().min(rect.height()).max(1.) / (2. * extent);
        let moving = self.grab
            && !self.product
            && !self.busy()
            && self.final_frame()
            && (self.session.is_some() || self.pose());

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
                            self.turn = None;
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
            let launch = self.origin.is_some()
                && moving
                && self.model.armed
                && self.target.length() > 0.01
                && ui.input(|i| i.pointer.primary_released());
            self.origin = None;
            if launch {
                self.confirmed = true;
                self.calculate(false);
            }
        }
        self.surface(ui, renderer, &x, center);
        let atoms = list(&self.doc["topology"]["atoms"]);
        if self.dirty {
            let x = self.moved();
            let mut model = mesh::Mesh::default();
            let large = self.doc["topology"]["split"].is_number();
            let focal = orig[n..].iter().sum::<Vec3>() / (orig.len() - n) as f32;
            let pocket_radius = orig[n..]
                .iter()
                .map(|p| p.distance(focal))
                .fold(0.0_f32, f32::max)
                + 6.1;
            // Select once in the original frame. Show every atom of each selected residue.
            let shell = (large && !self.model.wire)
                .then(|| complex::residue_shell(&atoms[..n], &orig[..n], focal, pocket_radius));
            let hidden = |i: usize| {
                (!self.hydrogens && atoms[i]["element"] == "H")
                    || (i < n && shell.as_ref().is_some_and(|mask| !mask[i]))
            };
            let detail = if large { (7, 10) } else { (16, 24) };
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
                model.ball(
                    *p,
                    if large && i < n { 0.102 } else { rad },
                    color(i),
                    detail.0,
                    detail.1,
                );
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
                    if b[2] == 2 || b[2] == 3 {
                        let axis = (x[end] - x[index]).normalize_or_zero();
                        let off = if axis.length_squared() > 0.5 {
                            axis.any_orthonormal_vector() * 0.072
                        } else {
                            Vec3::ZERO
                        };
                        if b[2] == 3 {
                            model.cylinder(x[index], mid, 0.036, color(index));
                        }
                        for d in [-off, off] {
                            model.cylinder(x[index] + d, mid + d, 0.046, color(index));
                        }
                    } else {
                        model.cylinder(
                            x[index],
                            mid,
                            if index < n {
                                if large {
                                    0.04
                                } else {
                                    0.078
                                }
                            } else {
                                0.104
                            },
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
            if !self.product && self.model.lines {
                if let Some((i, j)) = self.tracking.locked {
                    if i < x.len() && j < x.len() {
                        model.dash_tint(x[i], x[j], mesh::GOLD);
                    }
                }
                for (name, h) in complex::contacts(&self.doc, &x, 4.) {
                    if self.tracking.locked == Some((h.i, h.j)) {
                        continue;
                    }
                    if self.model.pin.as_ref().is_some_and(|k| k != &name) {
                        continue;
                    }
                    model.dash_tint(
                        x[h.i],
                        x[h.j],
                        if h.dist < 2. {
                            Vec3::new(0.92, 0.32, 0.26)
                        } else {
                            mesh::TEAL
                        },
                    );
                }
            }
            self.context(renderer, &x, center);
            renderer.update_dynamic(&mut self.draw, &model);
            self.dirty = false;
        }
        let (rect, _) = self.camera.interactive(
            ui,
            renderer,
            self.draw.iter().cloned().collect(),
            None,
            self.model.ribbon.clone(),
            self.model.surface.clone(),
            None,
            Some(self.model.full),
            None,
            0.,
            center,
            extent,
            self.origin.is_none(),
        );
        let v = self.camera.rot * (self.moved()[self.selected] - center);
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
        let mut cp = json!({"schema":"oxiranyl-refinement/1","kind":self.doc["topology"]["kind"],
            "revision":self.doc["revision"],"original":self.doc["original"],"result":self.result(),
            "exportedBy":crate::provenance::record()});
        cp["viewPair"] = self.view_pair();
        if self.prepared() {
            cp["document"] = self.doc.clone();
        }
        cp
    }
    fn metrics(&mut self, ui: &mut Ui) {
        ui.separator();
        let preview = self.changed() || self.busy();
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
                let md = r["method"] == "LangevinMiddle";
                if md {
                    ui.label(format!(
                        "{} K · {} steps · seed {}",
                        r["temperature"], r["steps"], r["seed"]
                    ));
                } else {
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
                }

                ui.strong("Accepted endpoint");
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
        let n = split(&self.doc);
        let orig = xyz(&self.doc);
        let x = self.moved();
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
        let pose = self.pose();
        if pose {
            ui.label(self.doc["topology"]["assembly"].as_str().unwrap_or(""));
            if self.doc["topology"]["poseEvidence"]["abl"].is_array() {
                small(
                    ui,
                    "Geometry preview · choose 1IEP dynamics… above to prepare the saved pose.",
                );
            } else {
                small(ui,"Geometry only · original pose preserved. Attach a verified AMBER pair for physical calculations.");
            }
        } else if self.prepared() {
            if self.doc["topology"]["example"] == "1IEP" {
                ui.strong(self.doc["topology"]["assembly"].as_str().unwrap_or("1IEP"));
                small(ui, "ff14SB · GAFF2 · AM1-BCC · vacuum");
                if self.index == 0 {
                    small(ui,"Start with Release & relax, or authorize one drag. Choose End after playback.");
                }
            } else {
                small(ui, "Reviewed AMBER pair · OpenMM CPU · vacuum");
            }
        } else if self.doc["topology"]["kind"] == "helix" {
            small(ui, "Synthetic 24-residue helix + peptide · ff14SB · vacuum");
        } else {
            small(ui, "Synthetic Gly–Cys–Gly pair · ff14SB · vacuum");
        }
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
            ui.add_enabled_ui(!self.busy() && self.final_frame() && (self.session.is_some()||pose), |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (i, s) in ["Atom", "Residue", "Ligand"].iter().enumerate() {
                        if ui.selectable_value(&mut self.group, i, *s).changed() {
                            self.turn=None;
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
                        self.target = Vec3::ZERO;self.turn=None;
                        self.edit()
                    }
                });
                if depth != 0. {
                    self.target = (self.target + offset(&self.camera, 1., egui::Vec2::ZERO, depth))
                        .clamp_length_max(2.);
                    self.edit();
                }
                if self.group>0{
                    ui.horizontal_wrapped(|ui|{
                        ui.label("Turn group");
                        for (lab,deg) in [("−2°",-2.0_f32),("+2°",2.0_f32)]{
                            if ui.button(lab).on_hover_text("Rotate around the group center along the current view axis").clicked(){
                                let axis=self.camera.rot.inverse()*Vec3::Z;
                                self.turn=Some((Quat::from_axis_angle(axis,deg.to_radians())*self.turn.unwrap_or(Quat::IDENTITY)).normalize());
                                self.edit();
                            }
                        }
                    });
                }
                if pose{
                    if self.changed()&&ui.button("Export moved geometry…").clicked(){
                        let positions=self.moved();
                        let rec=json!({"schema":"oxiranyl-geometry/1","source":self.doc,"xyz":positions,"group":self.group,"ids":self.ids(),"delta":self.target,"scope":"Geometric target only. No score or energy.","exportedBy":crate::provenance::record()});
                        jobs.status=save("target-geometry.json",&serde_json::to_vec(&rec).unwrap());
                    }
                    return
                }
                if ui
                    .add(egui::Slider::new(&mut self.stiffness, 100..=4000).text("Stiffness"))
                    .changed()
                {
                    self.confirmed = false;
                }
                small(ui, "kJ/mol/nm² · per-atom pull capped at 400 kJ/mol/nm");
                ui.label("Receptor flexibility");
                ui.horizontal_wrapped(|ui| {
                    for (i, name) in ["Restrained", "Side chains", "All tethered", "Pocket", "Free", "Rigid"].iter().enumerate() {
                        if ui.selectable_value(&mut self.region, i, *name).changed() {
                            self.confirmed = false;
                        }
                    }
                });
                small(
                    ui,
                    match self.region{5=>"Receptor positions fixed at the chosen parent frame.",0=>"Strong receptor tethers. Atoms may still move.",4=>"No receptor tethers. Vacuum may distort exposed groups.",_=>"Weak tethers on mobile atoms. Other receptor atoms remain strongly tethered."},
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
                    if !self.final_frame(){small(ui,"Playback · choose End to edit the accepted result.");return}
                    if !self.product{
                        ui.collapsing("Short MD · after release",|ui|{
                            let n=list(&self.doc["xyz"]).len().max(1);
                            let cap=(8_000_000_000usize/n/n).min(2000) as i32;
                            self.steps=self.steps.clamp(20,cap);
                            let t = ui.add(egui::Slider::new(&mut self.temperature,50..=400).text("K"));
                            let steps = ui.add(egui::Slider::new(&mut self.steps,20..=cap).text("Steps"));
                            if t.changed() || steps.changed(){self.confirmed=false}
                            small(ui,&format!("{:.4} ps · up to {cap} steps for this system",self.steps as f64*0.0005));
                            ui.horizontal(|ui|{ui.label("Seed");if ui.add(egui::DragValue::new(&mut self.seed).range(1..=2147483645)).changed(){self.confirmed=false;}});
                            small(ui,"Langevin · 0.5 fs · independent velocities · vacuum. Use a converged, released endpoint and the same flexibility.");
                        });
                    }
                    if !self.product && self.grab{
                        if ui.checkbox(&mut self.model.armed,"Authorize next drag to minimize on release").changed(){self.confirmed=false;}
                    }
                    if ui.checkbox(&mut self.confirmed,"Authorize one calculation").changed(){self.model.armed=false;}
                    ui.horizontal_wrapped(|ui|{
                        let lab=if self.product{"Scan torsions"}else{"Minimize to target"};
                        if ui.add_enabled(self.confirmed,egui::Button::new(lab)).clicked(){self.calculate(false)}
                        if !self.product && ui.add_enabled(self.confirmed && !self.product,egui::Button::new("Release & relax"))
                            .on_hover_text("Remove the cursor force and minimize again. Boundary restraints stay active.").clicked(){self.calculate(true)}
                        if !self.product && ui.add_enabled(self.confirmed&&self.md_ready(),egui::Button::new(format!("Run MD · {} K · {} steps",self.temperature,self.steps))).clicked(){self.run_md()}
                    });
                });
            }
        }
        if self.completed >= 32 && self.session.is_some() && ui.button("End session").clicked() {
            self.stop("Session complete. Reopen a system to continue.".into());
            return;
        }
        if self.index > 0
            && self.doc["exportedBy"].is_null()
            && !self.busy()
            && !self.changed()
            && ui.button("Save checkpoint…").clicked()
        {
            let raw = serde_json::to_vec(&self.checkpoint()).unwrap();
            jobs.status = if raw.len() <= 15_500_000 {
                save("refinement.json", &raw)
            } else {
                "Checkpoint exceeds the 15.5 MB limit.".into()
            };
        }
        if self.index > 0
            && self.history.len() > 1
            && !self.product
            && !self.busy()
            && self.doc["exportedBy"].is_null()
            && ui.button("Save all branches…").clicked()
        {
            let mut record = self.checkpoint();
            record["schema"] = "oxiranyl-branches/1".into();
            record.as_object_mut().unwrap().remove("result");
            record["nodes"] = self
                .history
                .iter()
                .zip(&self.parents)
                .map(|(r, p)| json!({"parent":p,"result":r}))
                .collect::<Vec<J>>()
                .into();
            record["selected"] = self.index.into();
            let raw = serde_json::to_vec(&record).unwrap();
            jobs.status = if raw.len() <= 15_500_000 {
                save("branches.json", &raw)
            } else {
                "Archive too large. Save individual checkpoints.".into()
            };
        }
        self.contact_panel(ui);
        self.metrics(ui);
        if !self.busy()
            && !self.product
            && self.index > 0
            && !self.changed()
            && self.final_frame()
            && self.result()["hydrogen"].is_array()
        {
            let r = self.result();
            ui.collapsing("Hydrogen bond geometry",|ui|{
                let hits=list(&r["hydrogen"]);
                ui.label(format!("{} interchain candidates",hits.len()));
                for h in hits{
                    ui.label(h["pair"].as_str().unwrap_or("Unknown pair"));
                    small(ui,&format!("H–A {:.2} Å    D–H–A {:.1}°",num(&h["distance"]),num(&h["angle"])));
                }
                small(ui,"Explicit N/O donor, terminal O or supported STI N acceptor, D–A 2–3.5 Å, H–A ≤2.5 Å, angle ≥120°. One minimized frame.");
            });
        }
    }
    pub fn ui(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>, jobs: &mut Jobs) {
        ui.horizontal_wrapped(|ui| {
            ui.add_enabled_ui(!self.busy(), |ui| {
                for (s, p) in [("Unlinked peptides", false), ("Fixed product", true)] {
                    if ui
                        .selectable_label(
                            self.doc["topology"]["kind"] == if p { "disulfide" } else { "thiols" }
                                && self.session.is_some(),
                            s,
                        )
                        .on_hover_text("Open a fresh synthetic session. Save results first.")
                        .clicked()
                        && (self.session.is_none()
                            || self.doc["topology"]["kind"]
                                != if p { "disulfide" } else { "thiols" })
                    {
                        self.restart(p, None);
                    }
                }
                if ui
                    .selectable_label(self.doc["topology"]["kind"] == "helix", "Helix + ligand")
                    .clicked()
                {
                    self.begin("helix", None);
                }
                let pose_input = self.pose();
                if !pose_input || self.doc["topology"]["poseEvidence"]["abl"].is_array() {
                    if ui
                        .toggle_value(&mut self.model.show_abl, "1IEP dynamics…")
                        .changed()
                    {
                        self.model.show_input = false;
                    }
                }
                ui.toggle_value(
                    &mut self.model.show_input,
                    if pose_input {
                        "Match AMBER…"
                    } else {
                        "AMBER pair…"
                    },
                );
                if self.model.from_pose && ui.button("Back to docking").clicked() {
                    self.back = true;
                }
                if ui.button("Open checkpoint…").clicked() {
                    pick(&["json"], 16000000, |app, file| {
                        let w = &mut app.motion.refine;
                        match file.and_then(|(_, s)| {
                            serde_json::from_str::<J>(&s)
                                .map_err(|_| "Invalid checkpoint.".to_string())
                        }) {
                            Ok(j)
                                if j["schema"] == "oxiranyl-refinement/1"
                                    || j["schema"] == "oxiranyl-branches/1" =>
                            {
                                w.restart(j["kind"] == "disulfide", Some(j))
                            }
                            _ => w.note = "Choose an Oxiranyl refinement checkpoint.".into(),
                        }
                    });
                }
            });
        });
        if !self.busy() {
            if self.model.show_input {
                self.model.show_abl = false;
            }
            self.abl_setup(ui);
            self.inputs(ui);
        }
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
                ui.heading("Explore a complete complex");
                ui.label(
                    "Choose 1IEP dynamics… for imatinib, Helix + ligand for the synthetic control, or Refine pose in Docking.",
                );
                ui.label("Choose Unlinked peptides to drag a ligand or Fixed product to explore two torsions of a disulfide.");
                small(ui,"Each example has its own graph. Save a checkpoint before switching. No calculation starts on open.");
            }
            return;
        }
        ui.horizontal_wrapped(|ui| {
            if self.pose() || self.prepared() || self.doc["topology"]["kind"] == "helix" {
                if ui
                    .toggle_value(&mut self.model.full, "Fit assembly")
                    .changed()
                {
                    self.camera.zoom = 1.;
                    self.camera.pan = egui::Vec2::ZERO;
                    self.dirty = true;
                    self.model.surface = None;
                }
                if ui
                    .add_enabled(
                        !self.busy() && !self.player.playing && self.model.waiting.is_none(),
                        egui::Button::new(if self.model.waiting.is_some() {
                            "Building…"
                        } else if self.model.surface.is_some() {
                            "Hide surface"
                        } else {
                            "Surface"
                        }),
                    )
                    .on_hover_text("Surface of this receptor frame. Clears on protein movement.")
                    .clicked()
                {
                    if self.model.surface.take().is_none() {
                        self.model.surface_request = true;
                    }
                }
                if self.model.surface.is_some() {
                    ui.add(egui::Slider::new(&mut self.camera.surface, 0.0..=1.0).text("Opacity"));
                }
                if ui
                    .toggle_value(&mut self.model.hide_ribbon, "Hide backbone")
                    .changed()
                {
                    self.dirty = true;
                }
                if ui
                    .add_enabled(
                        split(&self.doc) <= 8000,
                        egui::SelectableLabel::new(self.model.wire, "All atoms"),
                    )
                    .clicked()
                {
                    self.model.wire = !self.model.wire;
                    self.dirty = true;
                }
            }
            if !self.product && ui.toggle_value(&mut self.model.lines, "Contacts").changed() {
                self.dirty = true;
            }
            if !self.product && (self.session.is_some() || self.pose()) {
                if ui
                    .toggle_value(
                        &mut self.grab,
                        if self.doc["topology"]["split"].is_number() {
                            "Grab ligand"
                        } else {
                            "Grab B"
                        },
                    )
                    .changed()
                {
                    self.model.armed = false;
                }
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
                        .unwrap_or_else(|| split(&self.doc));
                    self.target = Vec3::ZERO;
                    self.turn = None;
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
                self.to(self.parents[self.index - 1])
            }
            if ui
                .add_enabled(
                    !self.busy() && self.parents.contains(&self.index),
                    egui::Button::new("Redo"),
                )
                .clicked()
            {
                self.to(self.parents.iter().rposition(|&p| p == self.index).unwrap() + 1)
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
            } else if self.busy() {
                "Calculating · provisional coordinates · accepted state preserved until completion"
            } else if !self.final_frame() {
                "Recorded coordinates · End returns to the accepted state"
            } else if self.pose() {
                "Geometry preview · drag the ligand to compare contacts · no force field active"
            } else if self.changed() {
                "Geometric preview   ·   bonds may stretch   ·   minimize starts from the last accepted geometry"
            } else if self.grab && self.session.is_some() {
                "Drag an orange ligand atom to set a target   ·   drag empty space to orbit   ·   scroll to zoom"
            } else {
                "Drag to orbit   ·   scroll to zoom   ·   violet shows original coordinates"
            },
        );
        if self.history.len() > 1 {
            ui.horizontal_wrapped(|ui| {
                let mut select = self.index;
                ui.add_enabled_ui(!self.busy(), |ui| {
                    egui::ComboBox::from_id_salt("refine-branches")
                        .selected_text(if select == 0 {
                            "Original".to_owned()
                        } else {
                            format!("Result {select}")
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut select, 0, "Original");
                            for (i, r) in self.history.iter().enumerate() {
                                let kind = if r["method"] == "LangevinMiddle" {
                                    "MD"
                                } else if self.product {
                                    "Scan"
                                } else if r["command"]["k"] == 0 {
                                    "Released"
                                } else {
                                    "Pulled"
                                };
                                ui.selectable_value(
                                    &mut select,
                                    i + 1,
                                    format!("{}  ·  {kind}  ·  from {}", i + 1, self.parents[i]),
                                );
                            }
                        });
                });
                if select != self.index {
                    self.to(select);
                }
            });
        }
        self.playback(ui);
        if let Some((i, j)) = self.tracking.locked {
            let atoms = list(&self.doc["topology"]["atoms"]);
            let coords = self.moved();
            if i < coords.len() && j < coords.len() {
                small(
                    ui,
                    &format!(
                        "Fixed pair   {} {} ↔ {}    {:.2} Å",
                        atoms[i]["residue"].as_str().unwrap_or(""),
                        atoms[i]["id"].as_str().unwrap_or(""),
                        complex::atom_name(&atoms[j]),
                        coords[i].distance(coords[j])
                    ),
                );
            }
        }
        if self.index > 0 && !self.product && !self.busy() && !self.changed() {
            let r = self.result();
            let md = r["method"] == "LangevinMiddle";
            let cursor = if md {
                self.player.cursor
            } else {
                num(&self.instant()["step"]) as usize
            };
            ui.horizontal(|ui| {
                ui.label(if md {
                    "Potential · MD"
                } else {
                    "Potential · iteration"
                });
                trace(ui, &r["trace"], 1., cursor);
            });
        }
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

impl Workspace {
    pub(crate) fn check_complex(&mut self, step: usize, first: bool) -> bool {
        if first {
            match step {
                10 => self.begin("helix", None),
                11 => {
                    self.target = Vec3::new(0.6, -0.3, 0.);
                    self.confirmed = true;
                    self.calculate(false);
                }
                12 => {
                    self.confirmed = true;
                    self.calculate(true);
                }
                13 => {
                    self.to(2);
                    assert!(self.md_ready(), "{}", self.note);
                    self.confirmed = true;
                    self.run_md();
                }
                14 => {
                    self.to(3);
                    self.model.full = false;
                    self.dirty = true;
                }
                15 => {
                    let checkpoint = self.checkpoint();
                    self.restart(false, Some(checkpoint));
                }
                _ => {}
            }
        }
        if self.busy() {
            return false;
        }
        assert!(!self.doc.is_null(), "{}", self.note);
        match step {
            11..=13 => {
                assert_eq!(self.index, step - 10, "{}", self.note);
                assert!(list(&self.result()["samples"]).len() > 1);
                if step == 13 {
                    assert_eq!(self.result()["method"], "LangevinMiddle");
                }
            }
            15 => assert!(self.session.is_none() && self.index == 1, "{}", self.note),
            _ => (),
        }
        true
    }
}

impl Workspace {
    // --check-abl is an explicit scientific check with the packaged public system.
    pub(crate) fn check_abl(&mut self, step: usize, first: bool) -> bool {
        if first {
            match step {
                1 => self.model.pin = Some("A:318".to_owned()),
                2 => {
                    assert!(self.changed());
                    self.model.show_abl = true;
                }
                3 => self.load_abl(),
                4 => {
                    self.target = Vec3::new(0.15, 0., 0.);
                    self.confirmed = true;
                    self.calculate(false);
                }
                5 => {
                    self.to(1);
                    self.confirmed = true;
                    self.calculate(true);
                }
                6 => {
                    self.to(2);
                    assert!(self.md_ready(), "{}", self.note);
                    self.confirmed = true;
                    self.run_md();
                }
                7 => {
                    self.to(3);
                    self.model.wire = true;
                    self.dirty = true;
                }
                8 => {
                    let cp = self.checkpoint();
                    self.restart(false, Some(cp));
                }
                _ => (),
            }
        }
        if self.busy() {
            return false;
        }
        if step >= 3 {
            assert_eq!(self.doc["topology"]["example"], "1IEP", "{}", self.note);
            assert_eq!(list(&self.doc["xyz"]).len(), 4480);
        }
        if (4..=6).contains(&step) {
            assert_eq!(self.index, step - 3, "{}", self.note);
        }
        if step >= 6 {
            assert!(
                self.result()["statistics"]["potential"]["mean"].is_number(),
                "{}",
                self.note
            );
            assert!(list(&self.result()["samples"]).len() > 2);
        }
        if step == 8 {
            assert!(self.session.is_none());
            assert_eq!(self.view_pair(), json!(["A:318:N", "Lig:1:N35"]));
        }
        true
    }
}
