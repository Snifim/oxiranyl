use super::*;
use egui::{Color32, Stroke};

pub struct Movie {
    pub doc: J,
    frames: Vec<Vec<Vec3>>,
    topology: crate::chemistry::Topology,
    guide: hydrogen::Guide,
    groups: Vec<String>,
    group: usize,
    color: usize,
    pub frame: usize,
    baseline: usize,
    overlay: bool,
    playing: bool,
    rate: f64,
    last: f64,
    camera: render::Camera,
    center: Vec3,
    extent: f32,
    draw: Option<render::Draw>,
    cache: Option<(usize, usize, usize, bool, bool)>,
    context: bool,
    reference: bool,
    picked: Vec<usize>,
    manual: bool,
    focus: String,
}

fn raw(v: &J) -> &str {
    v.as_str().unwrap_or("")
}
fn ids(v: &J) -> Vec<usize> {
    list(v).iter().map(|n| num(n) as usize).collect()
}

fn measure(x: &[Vec3], selected: &[usize]) -> Option<f64> {
    match *selected {
        [i, j] => Some(x[i].distance(x[j]) as f64),
        [i, j, k] => {
            let a = (x[i] - x[j]).try_normalize()?;
            let b = (x[k] - x[j]).try_normalize()?;
            Some(a.dot(b).clamp(-1., 1.).acos().to_degrees() as f64)
        }
        _ => None,
    }
}

fn rms(x: &[Vec3], y: &[Vec3], atoms: &[usize]) -> f64 {
    (atoms
        .iter()
        .map(|&i| x[i].distance_squared(y[i]) as f64)
        .sum::<f64>()
        / atoms.len() as f64)
        .sqrt()
}

fn ramp(q: f32) -> Vec3 {
    let middle = Vec3::new(1., 0.75, 0.17);
    if q < 0.5 {
        mesh::TEAL.lerp(middle, 2. * q)
    } else {
        middle.lerp(Vec3::new(0.98, 0.21, 0.18), 2. * q - 1.)
    }
}

fn plot(ui: &mut Ui, label: &str, values: &[f64], frame: &mut usize, discrete: bool) {
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    ui.label(format!("{label}    {:.3}", values[*frame]));
    let (rect, response) = ui.allocate_exact_size(
        egui::vec2(ui.available_width(), 58.),
        egui::Sense::click_and_drag(),
    );
    let rect = rect.shrink(5.);
    if (response.clicked() || response.dragged()) && rect.width() > 0. {
        if let Some(p) = response.interact_pointer_pos() {
            *frame = (((p.x - rect.left()) / rect.width()).clamp(0., 1.)
                * (values.len() - 1) as f32)
                .round() as usize;
        }
    }
    let paint = ui.painter();
    let accent = if ui.visuals().dark_mode {
        Color32::from_rgb(92, 204, 180)
    } else {
        Color32::from_rgb(12, 116, 100)
    };
    let points: Vec<_> = values
        .iter()
        .enumerate()
        .map(|(i, &val)| {
            egui::pos2(
                rect.left() + i as f32 * rect.width() / (values.len() - 1) as f32,
                rect.bottom()
                    - if (max - min).abs() < 1.0e-10 {
                        rect.height() / 2.
                    } else {
                        ((val - min) / (max - min)) as f32 * rect.height()
                    },
            )
        })
        .collect();
    let here = points[*frame];
    if !discrete {
        paint.add(egui::Shape::line(points, Stroke::new(1.5_f32, accent)));
    } else {
        for p in points {
            paint.circle_filled(p, 3., accent);
        }
    }
    paint.vline(
        here.x,
        rect.y_range(),
        Stroke::new(1_f32, ui.visuals().weak_text_color()),
    );
    paint.circle_filled(here, 4., ui.visuals().text_color());
    small(ui, &format!("Range {min:.3} – {max:.3}"));
}

fn default_camera(example: bool) -> render::Camera {
    let mut camera = render::Camera::default();
    if example {
        camera.rot =
            glam::Quat::from_xyzw(0.28898378, 0.89905565, 0.31473974, 0.09553121).normalize();
    }
    camera
}

impl Movie {
    pub fn guided(&self) -> bool {
        self.guide.active
    }
    pub fn close_guide(&mut self) {
        self.guide.active = false;
        self.cache = None;
    }
    pub fn hydrogen_panel(&mut self, ui: &mut Ui, status: &mut String) {
        if ui.button("Back to analysis").clicked() {
            self.close_guide();
            return;
        }
        if self.guide.panel(ui, &self.doc, self.frame, status) {
            self.cache = None;
            self.playing = false;
            ui.ctx().request_repaint();
        }
    }
    pub fn new(doc: J) -> Self {
        let a = &doc["analysis"];
        let r = &doc["record"];
        let frames: Vec<Vec<Vec3>> = list(if a["aligned"].is_array() {
            &a["aligned"]
        } else {
            &r["frames"]
        })
        .iter()
        .map(|f| list(f).iter().map(vec3).collect())
        .collect();
        let groups: Vec<String> = r["groups"].as_object().unwrap().keys().cloned().collect();
        let group = groups
            .iter()
            .position(|s| s == "Mapped scaffold")
            .or_else(|| {
                groups
                    .iter()
                    .position(|s| matches!(s.as_str(), "Whole ligand" | "All Cα" | "All atoms"))
            })
            .unwrap_or(0);
        let pts = &frames[0];
        let ligand = ids(&r["ligand"]);
        let center = if r["kind"] == "poses" && !ligand.is_empty() {
            ligand.iter().map(|&i| pts[i]).sum::<Vec3>() / ligand.len() as f32
        } else {
            pts.iter().sum::<Vec3>() / pts.len() as f32
        };
        let extent = if r["kind"] == "poses" {
            frames
                .iter()
                .flat_map(|f| &f[..ligand.len()])
                .map(|p| p.distance(center))
                .fold(2., f32::max)
                * 1.2
        } else {
            frames
                .iter()
                .flatten()
                .map(|p| p.distance(center))
                .fold(1., f32::max)
                * 1.08
        };
        let guide = hydrogen::Guide::new(&doc);
        let rate = if guide.example {
            4.
        } else if r["kind"] == "poses" {
            1.
        } else {
            12.
        };
        let frame = if guide.example {
            guide.changed_at(frames.len()).unwrap_or(0)
        } else {
            0
        };
        let camera = default_camera(guide.example);
        let topology = if r["kind"] == "poses" && r["ligandDisplay"].is_object() {
            let n = ligand.len();
            let elements:Vec<_>=list(&r["atoms"])[..n].iter().map(|a|raw(&a[1]).to_owned()).collect();
            let edges:Vec<_>=list(&r["bonds"]).iter().map(|e|[num(&e[0]) as usize,num(&e[1]) as usize])
                .take_while(|&[a,b]|a<n && b<n).collect();
            crate::chemistry::Topology::read(&r["ligandDisplay"],&elements,&edges)
        }else{Default::default()};
        Self {
            topology,
            doc,
            frames,
            groups,
            group,
            color: 0,
            guide,
            frame,
            baseline: 0,
            overlay: false,
            playing: false,
            rate,
            last: 0.,
            camera,
            center,
            extent,
            draw: None,
            cache: None,
            context: true,
            reference: false,
            picked: vec![],
            manual: false,
            focus: String::new(),
        }
    }
    fn selection(&self) -> Vec<usize> {
        if self.manual && !self.picked.is_empty() {
            return self.picked.clone();
        }
        ids(&self.doc["record"]["groups"][&self.groups[self.group]])
    }
    fn pick(&mut self, i: usize) {
        if let Some(slot) = self.picked.iter().position(|id| *id == i) {
            self.picked.remove(slot);
        } else {
            if !self.manual && self.picked.len() == 3 {
                self.picked.clear();
            }
            self.picked.push(i);
        }
        self.cache = None;
    }
    fn values(&self) -> (Vec<f64>, Vec<f64>) {
        let sel = self.selection();
        let refs = list(&self.doc["record"]["reference"]);
        let mut experimental = Vec::new();
        if !refs.is_empty() && sel.iter().all(|&i| i < list(&refs[0]).len()) {
            for (x, r) in self.frames.iter().zip(refs) {
                let y: Vec<_> = list(r).iter().map(vec3).collect();
                experimental.push(rms(x, &y, &sel));
            }
        }
        (
            self.frames
                .iter()
                .map(|x| rms(x, &self.frames[self.baseline], &sel))
                .collect(),
            experimental,
        )
    }
    pub fn csv(&self) -> String {
        use std::fmt::Write;
        let r = &self.doc["record"];
        let (delta, reference) = self.values();
        let mut out=String::from("record_sha256,kind,frame,time_ps,group_atom_ids_1based,baseline_frame_1based,rmsd_baseline_A,reference_A,measurement_atom_ids_1based,distance_A,angle_deg,potential_kJ_mol\n");
        let pack = |v: &[usize]| {
            v.iter()
                .map(|i| (i + 1).to_string())
                .collect::<Vec<_>>()
                .join(" ")
        };
        let sel = pack(&self.selection());
        let picked = pack(&self.picked);
        let number = |v: Option<f64>| v.map(|x| format!("{x:.6}")).unwrap_or_default();
        for (i, x) in self.frames.iter().enumerate() {
            let m = measure(x, &self.picked);
            writeln!(
                out,
                "{},{},{},{},\"{}\",{},{:.6},{},\"{}\",{},{},{}",
                raw(&self.doc["recordSHA256"]),
                raw(&r["kind"]),
                i + 1,
                number(r["timePs"][i].as_f64()),
                sel,
                self.baseline + 1,
                delta[i],
                number(reference.get(i).copied()),
                picked,
                number(m.filter(|_| self.picked.len() == 2)),
                number(m.filter(|_| self.picked.len() == 3)),
                number(r["energy"][i].as_f64())
            )
            .unwrap();
        }
        out
    }
    fn redraw(&mut self, renderer: &Arc<render::Renderer>) {
        let key = (
            self.frame,
            self.color,
            self.group,
            self.context,
            self.reference,
        );
        if self.cache == Some(key) {
            return;
        }
        let r = &self.doc["record"];
        let a = &self.doc["analysis"];
        let x = &self.frames[self.frame];
        let mut chosen = vec![false; x.len()];
        for i in self.selection() {
            chosen[i] = true;
        }
        let mut lig = vec![false; x.len()];
        for i in ids(&r["ligand"]) {
            lig[i] = true;
        }
        let mode = r["kind"] == "mode";
        let guided = self.guide.active;
        let (rings, sides) = match x.len() {
            0..=64 => (36, 48),
            65..=512 => (16, 24),
            513..=1024 => (12, 18),
            _ => (8, 12),
        };
        let mut model = mesh::Mesh::default();
        let mut colors = Vec::new();
        let mut radii = Vec::new();
        let atoms = list(&r["atoms"]);
        let mut values: Vec<_> = atoms
            .iter()
            .enumerate()
            .map(|(i, item)| match self.color {
                2 => num(&a["residueRMSF"][raw(&item[2])]),
                3 => num(&r["gnm"][i]),
                _ => num(&a["atomRMSF"][i]),
            })
            .collect();
        let peak = values.iter().copied().fold(1.0e-10, f64::max);
        for v in &mut values {
            *v /= peak;
        }
        for (i, p) in x.iter().enumerate() {
            let atom = &atoms[i];
            let element = mesh::symbol(raw(&atom[1]));
            let selected = !guided && self.picked.contains(&i);
            let focus = !guided && raw(&atom[2]) == self.focus;
            let mut c = if guided {
                self.guide
                    .tint(i)
                    .unwrap_or_else(|| mesh::atom_color(element))
            } else if self.color != 0 {
                ramp(values[i] as f32)
            } else if element == "C" && lig[i] {
                mesh::GOLD
            } else {
                mesh::atom_color(element)
            };
            if !guided && !chosen[i] && !selected && !focus {
                c *= 0.54;
            }
            colors.push(c);
            let radius = if mode {
                0.58
            } else if selected || focus {
                0.30
            } else if element == "H" {
                0.13
            } else if guided || chosen[i] || lig[i] {
                0.22
            } else {
                0.11
            };
            radii.push(radius);
            if self.context || lig[i] || r["kind"] != "poses" {
                model.ball(
                    *p,
                    if selected { radius * 1.32 } else { radius },
                    c,
                    rings,
                    sides,
                );
            }
        }
        let refs = list(&r["reference"][self.frame]);
        let bonds:Vec<_>=list(&r["bonds"]).iter().map(|e|[num(&e[0]) as usize,num(&e[1]) as usize]).collect();
        let neighbors=crate::chemistry::adjacency(x.len(),&bonds);
        for (id,&[i,j]) in bonds.iter().enumerate() {
            if !self.context && r["kind"] == "poses" && !(lig[i] && lig[j]) {
                continue;
            }
            let order=self.topology.order(id);
            let draw=|model:&mut mesh::Mesh,ends:[Vec3;2],points:&[Vec3],ink:[Vec3;2],width| {
                if order==crate::chemistry::Order::Unknown {
                    let mid=(ends[0]+ends[1])*0.5;
                    for side in 0..2 {model.tube(ends[side],mid,width,ink[side],sides.max(16));}
                } else {
                    let perp=crate::chemistry::perpendicular(points,[i,j],&neighbors);
                    crate::chemistry::bond(model,ends,ink,width,order,perp,sides.max(16));
                }
            };
            draw(&mut model,[x[i],x[j]],x,[colors[i],colors[j]],radii[i].min(radii[j])*0.52);
            if self.overlay && self.frame != self.baseline && lig[i] && lig[j] {
                let base = &self.frames[self.baseline];
                draw(&mut model,[base[i],base[j]],base,[mesh::VIOLET;2],0.065);
            }
            if self.reference && i < refs.len() && j < refs.len() {
                draw(&mut model,[vec3(&refs[i]),vec3(&refs[j])],x,[mesh::TEAL;2],0.065);
            }
        }
        if guided {
            self.guide.draw(&mut model, x, self.frame);
        } else if !self.manual {
            for pair in self.picked.windows(2) {
                let (u, v) = (x[pair[0]], x[pair[1]]);
                if u.distance(v) < 100. {
                    if self.guide.available() {
                        model.dash_tint(u, v, Vec3::splat(0.62));
                    } else {
                        model.dash(u, v);
                    }
                }
            }
        }
        self.draw = renderer.upload(&model);
        self.cache = Some(key);
    }
    pub fn stage(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>) {
        let r = &self.doc["record"];
        let poses = r["kind"] == "poses";
        let kind = match raw(&r["kind"]) {
            "poses" => "Discrete poses · no time axis",
            "mode" => "Illustrative cycle · no physical time",
            "md" => "Exploratory MD",
            "trajectory" => "Imported models",
            _ => "Frames",
        };
        ui.horizontal_wrapped(|ui| {
            ui.strong(raw(&r["title"]));
            small(ui, kind);
            if let Some(temp) = r["settings"]["kelvin"].as_i64() {
                ui.label(format!("{temp} K"));
            }
            if self.guide.available()
                && ui.toggle_value(&mut self.guide.active, "H bonds").changed()
            {
                self.cache = None;
                self.playing = false;
            }
        });
        if !ui.ctx().wants_keyboard_input() && !ui.memory(|m| m.any_popup_open()) {
            let prev = ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowLeft));
            let next =
                ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowRight));
            if prev || next {
                self.playing = false;
                self.frame = if prev {
                    self.frame.saturating_sub(1)
                } else {
                    (self.frame + 1).min(self.frames.len() - 1)
                };
            }
        }
        let now = ui.input(|i| i.time);
        if self.playing {
            if now - self.last >= 1. / self.rate {
                self.frame = (self.frame + 1) % self.frames.len();
                self.last = now;
            }
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_secs_f64(
                    (1. / self.rate - (now - self.last)).max(0.),
                ));
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Rewind").clicked() {
                self.frame = 0;
                self.playing = false;
            }
            if ui
                .button(if self.playing { "Pause" } else { "Play" })
                .clicked()
            {
                self.playing = !self.playing;
                self.last = now;
            }
            let mut index = self.frame + 1;
            if ui
                .add(egui::Slider::new(&mut index, 1..=self.frames.len()))
                .changed()
            {
                self.frame = index - 1;
                self.playing = false;
            }
            ui.label(format!("of {}", self.frames.len()));
            ui.add(
                egui::DragValue::new(&mut self.rate)
                    .range(0.5..=30.)
                    .suffix(" fps"),
            );
            if ui.button("Reset view").clicked() {
                self.camera = default_camera(self.guide.example);
            }
        });
        if self.guide.active {
            if let Some(index) = self.guide.timeline(ui, r, self.frame) {
                self.frame = index;
                self.playing = false;
                ui.ctx().request_repaint();
            }
        } else {
            ui.horizontal_wrapped(|ui| {
                if poses {
                    ui.label(raw(&r["frameNames"][self.frame]));
                    if ui.checkbox(&mut self.context, "Pocket").changed() && !self.context {
                        self.picked.clear();
                        self.focus.clear();
                        self.cache = None;
                    }
                }
                if let Some(ps) = r["timePs"][self.frame].as_f64() {
                    ui.label(format!("{ps:.3} ps"));
                }
                if r["reference"].is_array() {
                    ui.checkbox(&mut self.reference, "Reference · teal");
                }
                small(
                    ui,
                    if self.guide.available() {
                        "Pick atoms to measure · gray dashes mark measurements"
                    } else {
                        "Drag to rotate · scroll to zoom · click atoms to measure"
                    },
                );
            });
        }
        self.redraw(renderer);
        let (rect, clicked) = self.camera.show(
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
            self.center,
            self.extent,
        );
        if self.guide.active {
            self.guide.labels(
                ui,
                rect,
                &self.camera,
                self.center,
                self.extent,
                &self.frames[self.frame],
                &self.doc["record"],
            );
        } else if clicked {
            if let Some(cursor) = ui.input(|i| i.pointer.interact_pos()) {
                let x = &self.frames[self.frame];
                let n = if poses && !self.context {
                    list(&self.doc["record"]["ligand"]).len()
                } else {
                    x.len()
                };
                if let Some(i) = crate::view::pick_atom(
                    &self.camera,
                    rect,
                    self.center,
                    self.extent,
                    &x[..n],
                    cursor,
                ) {
                    self.pick(i);
                    self.playing = false;
                }
            }
        }
    }
}

impl Movie {
    pub fn inspector(&mut self, ui: &mut Ui) {
        let r = &self.doc["record"];
        let a = &self.doc["analysis"];
        let poses = r["kind"] == "poses";
        ui.strong(raw(&r["title"]));
        small(
            ui,
            &format!("{} frames · {}", self.frames.len(), raw(&a["alignment"])),
        );
        small(ui, raw(&r["basis"]));
        if self.doc["replayed"] == true {
            small(ui, "Reopened data · hashes check integrity only.");
        }
        if let Some(d) = r["minimumCA"].as_f64() {
            if d < 3. {
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    format!("Cα approach to {d:.2} Å. Reduce amplitude."),
                );
            } else {
                small(
                    ui,
                    &format!("Minimum Cα separation {d:.2} Å over this cycle."),
                );
            }
        }
        if r["kind"]=="poses" {
            small(ui,if self.topology.orders.is_empty() {"Connectivity only · ligand orders unavailable"} else {"Mapped ligand orders · receptor links are illustrative"});
        }
        egui::ComboBox::from_id_salt("motion_frag")
            .width(ui.available_width())
            .selected_text(&self.groups[self.group])
            .show_ui(ui, |ui| {
                for (i, g) in self.groups.iter().enumerate() {
                    if ui.selectable_value(&mut self.group, i, g).clicked() {
                        self.manual = false;
                        self.cache = None;
                        self.focus.clear();
                    }
                }
            });
        if ui
            .checkbox(&mut self.manual, "Define fragment by clicking atoms")
            .changed()
        {
            self.picked.clear();
            self.cache = None;
        }
        let selected = self.selection();
        let values = list(&a["atomRMSF"]);
        let spread = (selected
            .iter()
            .map(|&i| num(&values[i]).powi(2))
            .sum::<f64>()
            / selected.len() as f64)
            .sqrt();
        ui.label(format!(
            "{} atoms · RMS spread {spread:.2} Å",
            selected.len()
        ));
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.color, 0, "Element");
            ui.selectable_value(&mut self.color, 1, "Atom RMSF");
            ui.selectable_value(&mut self.color, 2, "Residue RMSF");
            if r["gnm"].is_array() {
                ui.selectable_value(&mut self.color, 3, "GNM");
            }
        });
        if self.color > 0 {
            let max = match self.color {
                2 => a["residueRMSF"]
                    .as_object()
                    .unwrap()
                    .values()
                    .map(num)
                    .fold(0., f64::max),
                3 => list(&r["gnm"]).iter().map(num).fold(0., f64::max),
                _ => values.iter().map(num).fold(0., f64::max),
            };
            small(
                ui,
                &format!(
                    "Teal 0 → gold → red {max:.2} {} · selected group brighter",
                    if self.color == 3 { "relative" } else { "Å" }
                ),
            );
        }
        if self.manual && self.picked.is_empty() {
            small(ui, "Showing the named group until the first pick.");
        }
        if !self.picked.is_empty() {
            for &i in self.picked.iter().take(10) {
                let text = if self.color == 3 {
                    format!("GNM {:.2}", num(&r["gnm"][i]))
                } else {
                    format!("{:.2} Å RMSF", num(&values[i]))
                };
                ui.label(format!("{} · {text}", raw(&r["atoms"][i][0])));
            }
            if ui.button("Clear picks").clicked() {
                self.picked.clear();
                self.cache = None;
            }
        }
        if !self.manual {
            small(
                ui,
                "Pick two atoms for distance or three for angle. The middle atom is the vertex.",
            );
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Use current as baseline").clicked() {
                self.baseline = self.frame;
                self.playing = false;
                self.cache = None;
            }
            if poses && ui.checkbox(&mut self.overlay, "Overlay · violet").changed() {
                self.cache = None;
            }
        });
        let (first, reference) = self.values();
        let previous = self.frame;
        if matches!(self.picked.len(), 2 | 3) {
            let trace: Option<Vec<f64>> = self
                .frames
                .iter()
                .map(|x| measure(x, &self.picked))
                .collect();
            if let Some(v) = trace {
                plot(
                    ui,
                    if self.picked.len() == 2 {
                        "Distance · Å"
                    } else {
                        "Angle · °"
                    },
                    &v,
                    &mut self.frame,
                    poses,
                );
            } else {
                ui.label("Undefined angle in this series.");
            }
        }
        plot(
            ui,
            &format!("RMSD to frame {} · Å", self.baseline + 1),
            &first,
            &mut self.frame,
            poses,
        );
        if !reference.is_empty() {
            plot(
                ui,
                "RMSD to reference · Å",
                &reference,
                &mut self.frame,
                poses,
            );
        } else if r["reference"].is_array() {
            small(
                ui,
                "Incomplete reference for this selection. Choose a mapped fragment.",
            );
        }
        if r["energy"].is_array() {
            let energy: Vec<_> = list(&r["energy"]).iter().map(num).collect();
            plot(ui, "Potential · kJ/mol", &energy, &mut self.frame, false);
        }
        if previous != self.frame {
            self.playing = false;
        }
        if r["kind"] != "mode" {
            if r["ligand"].is_array() {
                ui.collapsing("Ligand contacts · 4 Å",|ui|{
                    let local=&a["fragmentContacts"][&self.groups[self.group]];
                    let (scope,hits)=if !self.manual && local.is_array(){(self.groups[self.group].as_str(),list(local))}
                        else{("Whole ligand",list(&a["contacts"]))};
                    small(ui,&format!("{scope} · heavy atoms · once per residue per frame. Frequency alone cannot establish binding."));
                    if hits.is_empty(){ui.label("No residue within cutoff.");}
                    for row in hits{
                        let res=raw(&row["residue"]);
                        let label=format!("{}   {}/{}   {:.0}%",res,row["count"],self.frames.len(),100.*num(&row["count"])/self.frames.len() as f64);
                        if ui.selectable_label(self.focus==res,label).clicked(){
                            self.focus=if self.focus==res{String::new()}else{res.into()};
                            self.context=true;
                            self.cache=None;
                        }
                    }
                });
            }
            ui.collapsing("Hydrogen bond candidates",|ui|{
                if !a["hydrogenSupported"].as_bool().unwrap_or(false){
                    small(ui,"Unavailable without explicit donor–H bonds and supported acceptors.");
                }else{
                    small(ui,"Geometric screen only · ≥120° · H…O ≤2.5 Å · D…O 2–3.5 Å. Fraction of recorded frames.");
                    let hits=list(&a["hydrogen"]);
                    if hits.is_empty(){ui.label("No matching geometry.");}
                    for row in hits{
                        let indices=ids(&row["atoms"]);
                        let names=indices.iter().map(|&i|raw(&r["atoms"][i][0])).collect::<Vec<_>>().join(" → ");
                        if ui.selectable_label(self.picked==indices,format!("{names} · {}/{}",row["count"],self.frames.len())).clicked(){
                            self.guide.select(indices[0],indices[2]);
                            self.picked=indices;self.manual=false;self.context=true;self.cache=None;self.playing=false;ui.ctx().request_repaint();
                        }
                    }
                }
            });
        }
        if !poses {
            ui.collapsing("Residue fluctuations · Å", |ui| {
                let mut residues: Vec<_> = a["residueRMSF"].as_object().unwrap().iter().collect();
                residues.sort_by(|a, b| num(b.1).total_cmp(&num(a.1)));
                for (name, value) in residues {
                    if ui
                        .selectable_label(
                            &self.focus == name,
                            format!("{name}    {:.3}", num(value)),
                        )
                        .clicked()
                    {
                        self.focus = if &self.focus == name {
                            String::new()
                        } else {
                            name.clone()
                        };
                        self.cache = None;
                    }
                }
            });
        }
        ui.collapsing("Record & method",|ui|{
            small(ui,"SHA-256 · input record");
            ui.add(egui::Label::new(raw(&self.doc["recordSHA256"])).wrap());
            if !r["settings"].is_null(){ui.add(egui::Label::new(serde_json::to_string_pretty(&r["settings"]).unwrap()).wrap());}
            small(ui,"JSON contains the full record and recomputed metrics. CSV uses the current selection and one-based atom IDs.");
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn selected_baseline_and_fragment_follow_the_export() {
        let mut movie = Movie::new(json!({"record":{"kind":"poses","ligand":[0,1],
            "groups":{"Whole ligand":[0,1]},"frames":[[[0,0,0],[1,0,0]],[[3,0,0],[1,0,0]]],
            "reference":[[[0,0,0]],[[0,0,0]]]},"analysis":{},"recordSHA256":"test"}));
        assert!(movie.values().1.is_empty());
        movie.manual = true;
        movie.pick(0);
        movie.baseline = 1;
        assert_eq!(movie.values(), (vec![3., 0.], vec![0., 3.]));
        assert!(movie
            .csv()
            .contains("test,poses,1,,\"1\",2,3.000000,0.000000"));
        movie.pick(1);
        assert!(movie.values().1.is_empty());
        movie.pick(0);
        assert_eq!(movie.selection(), vec![1]);
    }

    #[test]
    fn rigid_shift_is_visible_and_angles_use_middle_atom() {
        let x = [Vec3::X, Vec3::ZERO, Vec3::Y];
        assert_eq!(measure(&x, &[0, 1]), Some(1.));
        assert!((measure(&x, &[0, 1, 2]).unwrap() - 90.).abs() < 1.0e-4);
        assert!(measure(&x, &[1, 1, 2]).is_none());
        assert_eq!(rms(&x, &x.map(|p| p + 3. * Vec3::Y), &[0, 1]), 3.);
    }
}
