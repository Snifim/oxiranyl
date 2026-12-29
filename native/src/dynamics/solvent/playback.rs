use super::*;
use base64::Engine;
use std::collections::HashSet;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Framing {
    #[default]
    Protein,
    Input,
    Follow,
    Atoms,
}

#[derive(Default)]
pub(super) struct Playback {
    pub cam: render::Camera,
    pub(super) other_cam: render::Camera,
    pub(super) separate: bool,
    pub(super) framing: Framing,
    pub(super) overlay: bool,
    pub(super) trail: bool,
    pub(super) reference: bool,
    peer: Option<Arc<render::Renderer>>,
    origin: Vec3,
    input: Vec<Vec3>,
    shown: [Vec<usize>; 2],
    pub frame: usize,
    pub play: bool,
    pub(super) rate: f64,
    last: f64,
    views: Vec<Vec<Vec<Vec3>>>,
    pub(super) ids: [usize; 2],
    pub(super) choice: [usize; 2],
    pub(super) sample: Vec<usize>,
    center: Vec3,
    pub(super) focus: Option<Vec3>,
    extent: f32,
    ghosts: [Option<Vec<Vec3>>; 2],
    shifts: [Vec<(usize,f32)>; 2],
    drawn: Option<(
        usize,
        String,
        bool,
        bool,
        String,
        bool,
        bool,
        Option<[usize; 2]>,
        String,
        [bool; 3],
        (Option<Fit>, Option<u64>),
        (bool,bool,Option<usize>,bool,usize),
    )>,
    nearest: [Option<[usize; 2]>; 2],
    pub water: bool,
    shells: Vec<Vec<J>>,
    pub full: bool,
    draws: [Option<render::Draw>; 2],
}
fn coords(x: &J, n: usize) -> Result<Vec<Vec3>, String> {
    let b = base64::engine::general_purpose::STANDARD
        .decode(raw(x))
        .map_err(|_| "Invalid view data.")?;
    if b.len() != 12 * n || n == 0 || n > 8192 {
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
    pub(super) fn check_probe(&self,d:&J,ex:&Explore){
        let q=&d["probe"];
        let s=self.sample[self.frame];
        assert_eq!(s,ex.tools.sample);
        for (slot,leg) in self.ids.iter().enumerate(){
            let row=&q["rows"][*leg];
            for h in probe::ids(&q["polar"]){
                assert_eq!(self.shown[slot].contains(&h),ex.tools.show_h);
            }
            for i in vectors::group(d,&ex.tools){
                let delta=self.views[slot][self.frame][i]-vectors::reference(d,*leg,i).unwrap();
                if let Some(r)=row["shifts"][i.to_string()][s].as_f64(){
                    assert!((delta.length() as f64-r).abs()<1e-4);
                }
            }
        }
    }
    pub(super) fn invalidate_probe(&mut self) { self.drawn=None; }
    // The display harness checks the actual draw cache against the worker's
    // independent, double precision RMSD for each successive reference layer.
    pub(super) fn check_overlay(&self, d: &J, fit: Fit) {
        let s = self.sample[self.frame];
        let metric = match fit {
            Fit::Original => "total",
            Fit::Centered => "centered",
            Fit::Fitted => "deformation",
            Fit::Off => unreachable!(),
        };
        for (slot, &run) in self.ids.iter().enumerate() {
            let row = &d["motion"]["rows"][run];
            let shifts = &self.shifts[slot];
            if fit == Fit::Fitted && row["matrix"][s].is_null() {
                assert!(shifts.is_empty() && self.ghosts[slot].is_none());
                continue;
            }
            assert_eq!(shifts.len(), list(&d["motion"]["heavyAtomIndices"]).len());
            let ms = shifts.iter().map(|(_,r)| f64::from(*r).powi(2)).sum::<f64>() / shifts.len() as f64;
            assert!((ms.sqrt()-row[metric][s].as_f64().unwrap()).abs()<1e-4, "Overlay mismatch for {metric}");
        }
    }
    pub(super) fn focus_on(&mut self, a: usize, b: usize) {
        self.full = false;
        self.framing = Framing::Protein;
        let x = &self.views[0][self.frame];
        self.focus = Some((x[a] + x[b]) * 0.5);
        self.cam.pan = egui::Vec2::ZERO;
        self.cam.zoom = 1.;
        self.other_cam = self.cam.clone();
    }
    pub(super) fn cancel_swap(&mut self) {
        self.choice = self.ids;
    }

    pub(super) fn points(&self) -> impl Iterator<Item = [f32; 3]> + '_ {
        self.views.iter().flatten().flatten().map(|v| v.to_array())
    }
    pub fn len(&self) -> usize {
        self.sample.len()
    }
    pub fn new(data: &J, views: &J) -> Result<Self, String> {
        let mut out = Self {
            rate: 8.,
            full: true,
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
        out.input = list(&data["inputLigand"]).iter().map(vec3).collect();
        if out.input.len() != n - split || !data["proteinCenter"].is_array() {
            return Err("Reopen the study with the matching solvent worker.".into());
        }
        out.center = vec3(&data["proteinCenter"]);
        out.origin = out.input.iter().copied().sum::<Vec3>() / out.input.len() as f32;
        // Use all saved frames in both trajectories, including those not buffered for playback.
        out.extent = out
            .ids
            .iter()
            .map(|i| num(&data["runs"][*i]["fitRadius"]) as f32)
            .chain(out.input.iter().map(|x| x.distance(out.center)))
            .fold(5., f32::max)
            * 1.12;
        Ok(out)
    }
    fn draw(&mut self, renderer: &Arc<render::Renderer>, doc: &J, selected: &str, ex: &Explore, fit: Option<Fit>) {
        let highlight = if ex.graph == Graph::Fragments {
            ex.fragment.as_str()
        } else {
            ""
        };
        let probing=ex.graph==Graph::Atoms && probe::same(doc,selected,&ex.triple);
        let t=&ex.tools;
        let cache = (
            self.frame,
            selected.to_owned(),
            self.full,
            self.water,
            ex.triple.clone(),
            ex.show_near,
            ex.show_bond,
            ex.pin,
            highlight.to_owned(),
            [self.overlay, self.trail, self.reference],
            (fit, doc["motion"]["sample"].as_u64()),
            (probing,t.show_h,t.hydrogen,t.picking,t.vectors),
        );
        if self.drawn.as_ref() == Some(&cache) {
            return;
        }
        let atoms = list(&doc["atoms"]);
        let split = count(&doc["split"]);
        let q=&doc["probe"];
        let polar=probe::ids(&q["polar"]);
        let path=probe::ids(&q["ids"]);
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
            if probing {
                for &idx in &path {
                    if idx<split {pocket.insert(residue(idx));}
                }
            }
            let is_h=|i:usize| raw(&atoms[i][0])=="H";
            let visible = |i:usize| (i>=split || pocket.contains(residue(i))) &&
                (!is_h(i) || (probing && t.show_h && (polar.contains(&i) || path.contains(&i))));
            self.shown[slot] = (0..x.len())
                .filter(|&i| visible(i) && ((probing && (t.picking || polar.contains(&i))) ||
                    (i<split && !is_h(i) && doc["names"][residue(i)].is_string())))
                .collect();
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
                if is_h(i) {
                    mesh.ball(*point,if t.hydrogen==Some(i){0.205}else{0.139},color(i),12,16);
                } else if i >= split {
                    mesh.ball(*point, 0.25, color(i), 14, 20);
                } else if residue(i) == selected {
                    mesh.ball(*point, 0.14, color(i), 8, 10);
                    for j in split..x.len() {
                        let d = point.distance(x[j]);
                        if visible(j) && !is_h(j) && d <= best {
                            best = d;
                            nearest = Some((i, j));
                        }
                    }
                }
            }
            let display_order = |edge: usize, b: &serde_json::Value| {
                let v = &doc["displayOrders"][edge];
                crate::chemistry::Order::value(if v.is_number() { v } else { &b[2] })
            };
            let edges = list(&doc["bonds"]).iter().enumerate().filter_map(|(edge, b)| {
                let (i, j) = (count(&b[0]), count(&b[1]));
                (i >= split && j >= split && i < x.len() && j < x.len())
                    .then(|| ([i, j], display_order(edge, b)))
            });
            let layout = crate::chemistry::BondLayout::new(x.len(), edges);
            for (edge,b) in list(&doc["bonds"]).iter().enumerate() {
                let (i, j) = (count(&b[0]), count(&b[1]));
                if i >= x.len() || j >= x.len() || !visible(i) || !visible(j) {
                    continue;
                }
                let center = (x[i] + x[j]) * 0.5;
                let rad = if is_h(i)||is_h(j) {0.047} else if i >= split {
                    0.116
                } else if residue(i) == selected {
                    0.09
                } else {
                    0.055
                };
                if i>=split && j>=split {
                    let order = display_order(edge, b);
                    let off = layout.offset(&x, [i, j], order);
                    crate::chemistry::bond(&mut mesh,[x[i],x[j]],[color(i),color(j)],rad,order,off,12);
                } else {
                    for k in [i,j]{mesh.cylinder(x[k], center, rad, color(k));}
                }
            }
            self.nearest[slot] = nearest.map(|(i, j)| [i, j]);
            let sample = self.sample[self.frame];
            let run = &doc["runs"][self.ids[slot]];
            let mut drawn = None;
            if ex.show_bond && hit(run, ex, sample) {
                if let Some([d, h, a]) = track_ids(doc, ex) {
                    if !probing {
                        mesh.cylinder(x[d], x[h], 0.043, Vec3::splat(0.84));
                        mesh.ball(x[h], 0.095, Vec3::splat(0.92), 9, 12);
                    }
                    mesh.dash_tint(if probing && !t.show_h {x[d]} else {x[h]}, x[a], mesh::TEAL);
                    drawn = Some([d.min(a), d.max(a)]);
                }
            }
            if let Some([i, j]) = ex.pin {
                if drawn != ex.pin {
                    mesh.dash_tint(x[i], x[j], mesh::VIOLET);
                }
            }
            if ex.show_near && self.nearest[slot] != drawn && self.nearest[slot] != ex.pin {
                if let Some([i, j]) = self.nearest[slot] {
                    mesh.dash_tint(x[i], x[j], Vec3::new(0.98, 0.46, 0.55));
                }
            }
            if !highlight.is_empty() {
                for id in list(&doc["fragments"][highlight]) {
                    let i = count(id);
                    mesh.ball(x[i], 0.36, color(i), 14, 20);
                }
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
            // Recorded A/B poses stay in the protein frame. Only the reference can move.
            let ghost = breakdown::ghost(&doc["motion"]["rows"][self.ids[slot]], sample,
                fit.unwrap_or(Fit::Off)).filter(|points| points.len() == x.len()-split);
            self.shifts[slot] = ghost.as_ref().map(|ref_xyz| breakdown::shifts(doc, x, ref_xyz)).unwrap_or_default();
            if let Some(ref_xyz) = &ghost {
                for &(i,_) in &self.shifts[slot] {
                    mesh.ball(ref_xyz[i-split], 0.12, mesh::element(raw(&atoms[i][0]),mesh::VIOLET), 8, 10);
                }
            }
            for (enabled, xyz, tint) in [
                (
                    self.overlay,
                    &self.views[1 - slot][self.frame][split..],
                    mesh::TEAL,
                ),
                (self.reference && fit.is_none(), self.input.as_slice(), mesh::VIOLET),
                (ghost.is_some(), ghost.as_deref().unwrap_or(&[]), mesh::VIOLET),
            ] {
                if !enabled {
                    continue;
                }
                for b in list(&doc["bonds"]) {
                    let (i, j) = (count(&b[0]), count(&b[1]));
                    if i < split
                        || j < split
                        || i >= x.len()
                        || j >= x.len()
                        || is_h(i) || is_h(j)
                        || !visible(i)
                        || !visible(j)
                    {
                        continue;
                    }
                    let (a, b) = (xyz[i - split], xyz[j - split]);
                    let mid = (a + b) * 0.5;
                    for (index, pos) in [(i, a), (j, b)] {
                        mesh.cylinder(pos, mid, 0.061, mesh::element(raw(&atoms[index][0]), tint));
                    }
                }
            }
            self.ghosts[slot] = ghost;
            if self.trail {
                let trail = list(&run["centroids"]);
                for (j, v) in trail.iter().take(sample + 1).enumerate() {
                    let shade = 0.4 + 0.6 * (j + 1) as f32 / (sample + 1) as f32;
                    mesh.ball(vec3(v), 0.094, mesh::GOLD * shade, 6, 8);
                }
            }
            renderer.update_dynamic(&mut self.draws[slot], &mesh);
        }
        self.drawn = Some(cache);
    }
}

fn hit(run: &J, ex: &Explore, s: usize) -> bool {
    let t = &run["geometry"][&ex.triple];
    t["unavailable"].is_null()
        && list(&t["hits"])
            .iter()
            .any(|i| i.as_u64() == Some(s as u64))
}
fn short_track(d: &J, ex: &Explore) -> String {
    track_ids(d, ex)
        .map(|[i, h, j]| format!("{}–{} ··· {}", tag(d, i), tag(d, h), tag(d, j)))
        .unwrap_or_default()
}
fn pick_pair(ui: &mut Ui, ex: &mut Explore, d: &J, selected: &str, p: &Playback) {
    ui.set_min_width(250.);
    heading(ui, &named(d, selected));
    ui.checkbox(&mut ex.labels, "Measurement labels");
    ui.checkbox(&mut ex.show_near, "Rose   ·   Nearest heavy pair ≤4 Å");
    let candidates = eligible(d, selected);
    if candidates.is_empty() {
        muted(ui, "No recorded hydrogen geometry for this residue.");
    } else {
        ui.checkbox(&mut ex.show_bond, "Cyan   ·   Qualifying H geometry");
        muted(ui, "Follow donor · hydrogen · acceptor");
        for name in candidates {
            if ui
                .selectable_value(&mut ex.triple, name.clone(), name)
                .clicked()
            {
                ex.show_bond = true;
            }
        }
    }
    ui.separator();
    heading(ui, "Pin a heavy pair across both runs");
    for (index, slot) in ["A", "B"].iter().enumerate() {
        if let Some([i, j]) = p.nearest[index] {
            let r = format!(
                "Pin {slot}   {} ↔ {}    {:.2} Å",
                tag(d, i),
                tag(d, j),
                p.views[index][p.frame][i].distance(p.views[index][p.frame][j])
            );
            if ui.button(r).clicked() {
                ex.pin = Some([i, j]);
                ex.labels = true;
            }
        }
    }
    if ex.pin.is_some() {
        if ui.button("Clear violet pin").clicked() {
            ex.pin = None;
        }
    }
    muted(ui, "Coincident lines draw once. H geometry takes priority.");
}
fn plot(
    ui: &mut Ui,
    title: &str,
    v: [&J; 2],
    times: &[f64],
    sample: usize,
    threshold: Option<f64>,
) -> Option<usize> {
    let (a, b) = (samples(v[0]), samples(v[1]));
    if a.len() != times.len() || b.len() != times.len() {
        muted(ui, "Measurements unavailable");
        return None;
    }
    let mut t = crate::chart::Trace::new(title, &a);
    t.b = Some(&b);
    t.times = Some(times);
    t.focus = Some(sample);
    t.interactive = true;
    t.target = threshold;
    t.wrapped_degrees = title == "Torsion · °";
    ui.strong(title);
    t.height = (ui.available_height() - 4.).max(64.);
    t.show(ui)
}

fn plot_panel(ui: &mut Ui, d: &J, p: &Playback, ex: &mut Explore, selected: &str) -> Option<usize> {
    let [a, b] = p.ids.map(|i| &d["runs"][i]);
    let times = samples(&a["traces"]["ps"]);
    let s = p.sample[p.frame];
    let mut jump = None;
    ui.spacing_mut().item_spacing.y = 3.;
    ui.horizontal_wrapped(|ui| {
        for (mode, name) in [
            (Graph::Overview, "Overview"),
            (Graph::Geometry, "H geometry"),
            (Graph::Fragments, "Fragments"),
            (Graph::Environment, "Conditions"),
            (Graph::Migration, "Migration"),
            (Graph::Breakdown, "Motion"),
            (Graph::Atoms,"Atoms"),
        ] {
            if mode == Graph::Atoms && !probe::same(d, selected, &ex.triple) {
                continue;
            }
            if mode == Graph::Geometry && ex.triple.is_empty() {
                continue;
            }
            ui.selectable_value(&mut ex.graph, mode, name);
        }
        if ex.graph == Graph::Fragments {
            ex.choose_fragment(ui, d);
        }
        muted(ui, "A solid   ·   B dashed");
    });
    let charts = match ex.graph {
        Graph::Atoms => vec![
            ("Torsion · °","torsion",None),
            ("Backbone · Å","backbone",None),
            ("Local polar H · Å","polarLocal",None),
        ],
        Graph::Geometry => vec![
            ("Donor–acceptor · Å", "da", Some(3.5)),
            ("H–acceptor · Å", "ha", Some(2.5)),
            ("D–H–A · °", "angle", Some(120.)),
        ],
        Graph::Fragments => vec![
            ("Region RMSD · Å", "fragment", None),
            ("Ligand RMSD · Å", "rmsd", None),
        ],
        Graph::Environment => vec![
            ("Temperature · K", "kelvin", None),
            ("Density · g/mL", "density", None),
            ("Pressure · bar", "bar", Some(1.)),
        ],
        Graph::Breakdown => breakdown::SERIES.iter().map(|&(title,key)| (title,key,None)).collect(),
        Graph::Migration => vec![
            ("Centroid from input · Å", "migration", None),
            ("Ligand RMSD · Å", "rmsd", None),
        ],
        Graph::Overview => vec![
            ("Ligand RMSD · Å", "rmsd", None),
            ("Box potential · kJ/mol", "potential", None),
        ],
    };
    let cols = if ui.available_width() < charts.len() as f32 * 202. {
        1
    } else {
        charts.len()
    };
    for group in charts.chunks(cols) {
        ui.columns(group.len(), |uis| {
            for (col, (title, key, target)) in uis.iter_mut().zip(group) {
                let v = if ex.graph == Graph::Atoms {
                    p.ids.map(|i| &d["probe"]["rows"][i][*key])
                } else if ex.graph == Graph::Breakdown {
                    p.ids.map(|i| &d["motion"]["rows"][i][*key])
                } else { [a, b].map(|r| match *key {
                    "fragment" => &r["fragmentRmsd"][&ex.fragment],
                    _ if ex.graph == Graph::Geometry => &r["geometry"][&ex.triple][*key],
                    _ => &r["traces"][*key],
                }) };
                if let Some(i) = plot(col, title, v, &times, s, *target) {
                    jump = Some(i);
                }
            }
        });
    }
    jump
}

fn annotate(
    ui: &Ui,
    rect: egui::Rect,
    cam: &render::Camera,
    anchor: Vec3,
    center: Vec3,
    extent: f32,
    text: String,
    row: usize,
) {
    if rect.height() < 74. || rect.width() < 172. {
        return;
    }
    let v = cam.rot * (anchor - center);
    let xy = rect.center()
        + cam.pan
        + egui::vec2(v.x, -v.y) * cam.zoom * rect.width().min(rect.height()) / (2. * extent);
    if !rect.contains(xy) {
        return;
    }
    let pal = appearance::colors(ui);
    let painter = ui.painter_at(rect);
    let galley = painter.layout_no_wrap(text, egui::FontId::proportional(12.), pal.ink);
    let size = galley.size() + egui::vec2(14., 8.);
    if size.x > rect.width() - 10. {
        return;
    }
    let x = if xy.x < rect.center().x {
        rect.left() + 8.
    } else {
        rect.right() - size.x - 8.
    };
    let x = x.clamp(rect.left() + 4., rect.right() - size.x - 4.);
    // Keep labels outside the central binding site in both panels.
    let y = match row {
        0 => rect.top()+6.,
        1 => rect.bottom()-size.y-6.,
        _ => rect.top()+size.y+10.,
    };
    let badge = egui::Rect::from_min_size(egui::pos2(x, y), size);
    painter.line_segment(
        [xy, badge.clamp(xy)],
        egui::Stroke::new(0.8_f32, pal.secondary.gamma_multiply(0.5)),
    );
    painter.rect_filled(badge, 6., pal.raised);
    painter.galley(badge.min + egui::vec2(7., 4.), galley, pal.ink);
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
        let ex = &mut self.explore;
        if runs.len() == 1 {
            muted(ui, "Both views show the only completed run.");
        }
        if let Some(s) = ex.cursor.take() {
            p.play = false;
            if let Some(i) = p.sample.iter().position(|j| *j == s) {
                p.frame = i;
            } else {
                self.swapping = true;
                let req = json!({"op":"views","key":d["key"],"viewRevision":d["viewRevision"],"left":p.choice[0],"right":p.choice[1],"focus":s});
                ex.cursor = Some(s);
                self.send(req);
                return;
            }
        }
        let motion = ex.graph == Graph::Breakdown;
        let probing = ex.graph==Graph::Atoms;
        if !probing && p.framing==Framing::Atoms {p.framing=Framing::Follow;}
        let end_sample = count(&d["plan"]["intervals"]);
        let step = |p: &mut Playback, ex: &mut Explore, next: bool| {
            p.play = false;
            let advance = |at:usize, last:usize| if next {(at+1).min(last)} else {at.saturating_sub(1)};
            if motion || probing {
                ex.cursor = Some(advance(p.sample[p.frame],end_sample));
            } else {
                p.frame = advance(p.frame, p.len()-1);
            }
        };
        if !ui.ctx().wants_keyboard_input() {
            let next = ui.input(|i| i.key_pressed(egui::Key::ArrowRight));
            let prev = ui.input(|i| i.key_pressed(egui::Key::ArrowLeft));
            if next || prev {
                step(p,ex,next);
                ui.ctx().request_repaint();
            }
        }
        let now = ui.input(|i| i.time);
        if p.play {
            if now - p.last >= 1. / p.rate {
                p.frame = (p.frame + 1) % p.len();
                p.last = now;
            }
            ui.ctx().request_repaint_after(Duration::from_millis(20));
        }
        if p.choice[0]==p.choice[1] {
            muted(ui,"Both panes show the same run. Choose a second completed run for comparison.");
        }
        let compact = ui.available_width() < 935.;
        let cameras = |ui: &mut Ui, p: &mut Playback| {
            if probing && ui.selectable_label(p.focus.is_none() && p.framing==Framing::Atoms,"Fit atoms").clicked() {
                p.focus=None;p.framing=Framing::Atoms;
                for cam in [&mut p.cam,&mut p.other_cam] {cam.zoom=1.;cam.pan=egui::Vec2::ZERO;}
            }
            for (mode,title) in [(Framing::Protein,"Fit both"),(Framing::Input,"Docking site"),(Framing::Follow,"Follow ligand")] {
                if ui.selectable_label(p.focus.is_none() && p.framing==mode,title).clicked() {
                    p.framing=mode;
                    p.focus=None;
                    for cam in [&mut p.cam,&mut p.other_cam] {cam.zoom=1.;cam.pan=egui::Vec2::ZERO;}
                    if mode==Framing::Protein {p.full=true;}
                    if mode==Framing::Input && !motion && !probing {p.reference=true;}
                }
            }
            ui.separator();
            if ui.toggle_value(&mut p.separate,"Independent cameras").changed() {
                p.other_cam=p.cam.clone();
            }
            ui.toggle_value(&mut p.overlay,"Overlay A/B").on_hover_text("Other ligand in teal in the same protein frame");
            if !motion && !probing {
                ui.toggle_value(&mut p.reference,"Input pose").on_hover_text("Violet carbons mark the original docking pose");
            }
            ui.toggle_value(&mut p.trail,"Centroid trail").on_hover_text("One dot per saved ligand center through the current sample. Periodic wrapping can cause jumps.");
        };
        let layer_controls = |ui: &mut Ui, p: &mut Playback| {
            ui.toggle_value(&mut p.full, "Whole solute");
            ui.toggle_value(&mut p.water, "Nearby solvent")
                .on_hover_text(
                    "Within 6 Å of ligand heavy atoms. Red water O, violet Na⁺, green Cl⁻.",
                );
            if let Some([a, _, b]) = track_ids(d, ex) {
                if ui
                    .button("Focus pair")
                    .on_hover_text("Center the same donor and acceptor in both views")
                    .clicked()
                {
                    p.focus_on(a, b);
                }
            }
            if ui.button("Reset view").clicked() {
                p.focus = None;
                p.framing = Framing::Protein;
                p.cam.reset_view();
                p.other_cam = p.cam.clone();
            }
        };
        ui.horizontal_wrapped(|ui| {
            for (slot, prefix) in ["A", "B"].iter().enumerate() {
                egui::ComboBox::from_id_salt(("leg", slot))
                    .width(if compact { 139. } else { 165. })
                    .selected_text(format!("{prefix}    {}", label(&runs[p.choice[slot]])))
                    .show_ui(ui, |ui| {
                        for (idx, r) in runs.iter().enumerate() {
                            ui.selectable_value(&mut p.choice[slot], idx, label(r));
                        }
                    });
            }
            if compact {
                ui.menu_button("View", |ui| {
                    layer_controls(ui, p);
                    if probing { cameras(ui, p); }
                });
            } else {
                layer_controls(ui, p);
            }
            layout.toggle(ui);
        });
        if !compact || !probing {
            ui.horizontal_wrapped(|ui| cameras(ui, p));
        }
        if p.ids != p.choice {
            self.swapping = true;
            let job = json!({"op":"views","key":d["key"],"viewRevision":d["viewRevision"],"left":p.choice[0],"right":p.choice[1],"focus":p.sample[p.frame]});
            ex.cursor = Some(p.sample[p.frame]);
            self.send(job);
            return;
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button(if p.play { "Pause" } else { "Play" }).clicked() {
                p.play = !p.play;
                p.last = now;
            }
            if ui.button("‹").clicked() {
                step(p,ex,false);
                ui.ctx().request_repaint();
            }
            if ui.button("›").clicked() {
                step(p,ex,true);
                ui.ctx().request_repaint();
            }
            let end = p.len() - 1;
            ui.spacing_mut().slider_width = (ui.available_width() - 440.).clamp(96., 480.);
            if ui
                .add(egui::Slider::new(&mut p.frame, 0..=end).show_value(false))
                .changed()
            {
                p.play = false;
            }
            ui.monospace(format!(
                "{:.3} ps",
                num(&runs[0]["traces"]["ps"][p.sample[p.frame]])
            ));
            let mut value = p.sample[p.frame] + 1;
            let max = count(&d["plan"]["intervals"]) + 1;
            if ui
                .add(
                    egui::DragValue::new(&mut value)
                        .range(1..=max)
                        .prefix("Sample "),
                )
                .changed()
            {
                ex.cursor = Some(value - 1);
                ui.ctx().request_repaint();
            }
            ui.add(
                egui::DragValue::new(&mut p.rate)
                    .range(1.0..=30.)
                    .suffix(" fps"),
            );
            if !self.selected.is_empty() && !probing {
                ui.menu_button(format!("Pairs · {}", named(d, &self.selected)), |ui| {
                    pick_pair(ui, ex, d, &self.selected, p)
                });
            }
        });
        if probing {
            if vectors::controls(ui,d,&mut ex.tools) {
                ex.tools.sample=p.sample[p.frame];
                if ex.tools.picking {
                    ex.tools.picking = false;
                    ex.tools.path = probe::ids(&d["probe"]["ids"]);
                }
                self.page = 8;
                p.play = false;
                return;
            }
            if ex.tools.picking {p.play=false;}
        } else if motion {
            ui.horizontal_wrapped(|ui| {
                muted(ui,format!("Violet reference   ·   {}",breakdown::baseline(&d["motion"])));
                for (fit, title) in [(Fit::Off,"Hide"),(Fit::Original,"Original"),
                        (Fit::Centered,"Centered"),(Fit::Fitted,"Best fit")] {
                    ui.selectable_value(&mut ex.fit,fit,title);
                }
                if ui.button("Motion details").clicked() {
                    ex.motion_sample = p.sample[p.frame];
                    ex.show_fragments = false;
                    self.page = 5;
                    p.play = false;
                }
                if ex.fit != Fit::Off {
                    ui.menu_button("Atom shifts", |ui| {
                        p.play = false;
                        p.draw(renderer, d, &self.selected, ex, Some(ex.fit));
                        ui.set_width(295.);
                        ui.checkbox(&mut ex.atom_shift, "Label largest shift");
                        muted(ui,"Distance from the displayed reference · Å");
                        muted(ui,"Use Best fit for internal deformation.");
                        ui.columns(2, |cols| {
                            for (slot, col) in cols.iter_mut().enumerate() {
                                col.strong(if slot==0 { "A" } else { "B" });
                                egui::ScrollArea::vertical().id_salt(("shifts",slot)).max_height(210.).show(col,|ui|{
                                    if p.shifts[slot].is_empty() {muted(ui,"Unavailable");}
                                    for &(idx, distance) in &p.shifts[slot] {
                                        ui.monospace(format!("{}  {distance:.3}",tag(d,idx)));
                                    }
                                });
                            }
                        });
                    });
                }
                if p.len() < end_sample+1 {
                    muted(ui,"Play skips samples.");
                }
            });
        } else if p.len() != count(&d["plan"]["intervals"]) + 1 {
            muted(ui,format!("{} playback frames. Enter a sample for exact coordinates. Click a contact residue to inspect.",p.len()));
        }
        layout.show(ui, "solvent", |ui| {
            if let Some(s) = plot_panel(ui, d, p, ex, &self.selected) {
                ex.cursor = Some(s);
                p.play = false;
                ui.ctx().request_repaint();
            }
        });
        if probing && ex.graph != Graph::Atoms && ex.tools.picking {
            ex.tools.picking = false;
            ex.tools.path = probe::ids(&d["probe"]["ids"]);
        }
        if !probing && ex.graph == Graph::Atoms {
            p.focus = None;
            p.framing = Framing::Atoms;
            p.reference = false;
        }
        self.comparison_scene(ui,renderer);
    }

    fn comparison_scene(&mut self,ui:&mut Ui,renderer:&Arc<render::Renderer>) {
        let d=&self.result;
        let p=&mut self.playback;
        let runs=list(&d["runs"]);
        let ex=&mut self.explore;
        let fit = (ex.graph == Graph::Breakdown).then_some(ex.fit);
        p.draw(renderer, d, &self.selected, ex, fit);
        let s = p.sample[p.frame];
        let follow = fit.map(|mode| [0,1].map(|slot| {
            let c = vec3(&runs[p.ids[slot]]["centroids"][s]);
            breakdown::bounds(d, &p.views[slot][p.frame], p.ghosts[slot].as_deref().unwrap_or(&[]), c, mode)
        }));
        let inspecting = ex.graph==Graph::Atoms;
        let bounds=inspecting.then(||[0,1].map(|i|vectors::bounds(d,&ex.tools,p.ids[i],&p.views[i][p.frame],s)));
        let mut picked_atom=None;
        let mut picked = None;
        let peer = p.peer.get_or_insert_with(|| renderer.second_view()).clone();
        let scene = ui.available_rect_before_wrap();
        let pal = appearance::colors(ui);
        ui.painter().rect_filled(scene, 8., pal.viewport);
        ui.painter()
            .vline(scene.center().x, scene.y_range(), (1., pal.rule));
        ui.scope_builder(egui::UiBuilder::new().max_rect(scene), |ui| {
            ui.set_clip_rect(ui.clip_rect().intersect(scene));
            ui.columns(2, |cols| {
                for (i, col) in cols.iter_mut().enumerate() {
                    let r = &runs[p.ids[i]];
                    let mask = count(&r["fp"][self.selected.as_str()]["bins"][s]);
                    let status = if mask & 8 != 0 {
                        "H geometry"
                    } else if mask > 0 {
                        "Contact"
                    } else {
                        "Outside 4 Å"
                    };
                    col.add_space(6.);
                    col.horizontal_wrapped(|ui| {
                        ui.add_space(6.);
                        ui.strong(if i == 0 { "A" } else { "B" });
                        if inspecting {
                            vectors::header(ui,d,&ex.tools,p.ids[i],s,&p.views[i][p.frame]);
                        } else if fit.is_some() {
                            ui.monospace(breakdown::readout(&d["motion"]["rows"][p.ids[i]],s));
                        } else {
                            ui.monospace(format!("RMSD {:.3} Å", num(&r["traces"]["rmsd"][s])));
                            if !self.selected.is_empty() {
                                muted(ui, format!("{}  ·  {status}", named(d, &self.selected)));
                            }
                        }
                    });
                    let (center, extent) = if let Some(c) = p.focus {
                        (c, 5.5)
                    } else {
                        match p.framing {
                            Framing::Atoms => bounds.map(|b|(b[i].0,b[0].1.max(b[1].1))).unwrap_or((p.center,p.extent)),
                            Framing::Protein => (p.center, p.extent),
                            Framing::Input => (p.origin, 10.),
                            Framing::Follow if follow.is_some() => {
                                let bounds = follow.unwrap();
                                (bounds[i].0, bounds[0].1.max(bounds[1].1))
                            }
                            Framing::Follow => {
                                let c = vec3(&r["centroids"][s]);
                                let span = p.views[i][p.frame][count(&d["split"])..]
                                    .iter()
                                    .map(|x| x.distance(c))
                                    .fold(4., f32::max);
                                (c, span + 4.)
                            }
                        }
                    };
                    let camera = if i == 1 && p.separate {
                        &mut p.other_cam
                    } else {
                        &mut p.cam
                    };
                    let (rect, clicked) = camera.interactive(
                        col,
                        if i == 0 { renderer } else { &peer },
                        p.draws[i].iter().cloned().collect(),
                        None,
                        None,
                        None,
                        None,
                        Some(false),
                        None,
                        0.,
                        center,
                        extent,
                        true,
                    );
                    let x = &p.views[i][p.frame];
                    if inspecting {
                        vectors::arrows(col,rect,camera,center,extent,d,&ex.tools,p.ids[i],s,x);
                        if ex.tools.show_h && ex.tools.vectors!=4 {
                            if let Some(h)=ex.tools.hydrogen {
                                annotate(col,rect,camera,x[h],center,extent,
                                    format!("{}   ·   H",probe::atom(d,h)),1);
                            }
                        }
                    }
                    if let Some(point) = col
                        .input(|input| input.pointer.hover_pos())
                        .filter(|p| rect.contains(*p))
                    {
                        if col.rect_contains_pointer(rect) {
                            let scale =
                                camera.zoom * rect.width().min(rect.height()) / (2. * extent);
                            let mut best = 10.;
                            let mut hover = None;
                            for &idx in &p.shown[i] {
                                let v = camera.rot * (x[idx] - center);
                                let distance =
                                    (rect.center() + camera.pan + egui::vec2(v.x, -v.y) * scale)
                                        .distance(point);
                                if distance < best {
                                    best = distance;
                                    hover = Some(idx);
                                }
                            }
                            if let Some(idx) = hover {
                                let (key, atom) =
                                    raw(&d["atoms"][idx][1]).rsplit_once(':').unwrap();
                                col.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                                let custom=inspecting && (ex.tools.picking || d["atoms"][idx][0]=="H");
                                let hint = if custom {format!("{}   ·   Select atom",probe::atom(d,idx))}
                                    else {format!("{} · {atom}   Click to inspect", named(d, key))};
                                let painter = col.painter_at(rect);
                                let galley = painter.layout_no_wrap(
                                    hint,
                                    egui::FontId::proportional(12.),
                                    pal.ink,
                                );
                                let size = galley.size() + egui::vec2(14., 8.);
                                if size.x < rect.width() && size.y < rect.height() {
                                    let xy = egui::pos2(
                                        (point.x + 10.).min(rect.right() - size.x),
                                        (point.y + 15.).min(rect.bottom() - size.y),
                                    );
                                    painter.rect_filled(
                                        egui::Rect::from_min_size(xy, size),
                                        6.,
                                        pal.raised,
                                    );
                                    painter.galley(xy + egui::vec2(7., 4.), galley, pal.ink);
                                }
                                if clicked {
                                    if custom {picked_atom=Some(idx);} else {picked=Some((key.to_owned(), p.ids[i]));}
                                }
                            }
                        }
                    }
                    if fit.is_some() && ex.atom_shift {
                        if let Some(&(idx, distance)) = p.shifts[i].first().filter(|v| v.1 >= 0.0005) {
                            annotate(col, rect, camera, x[idx], center, extent,
                                format!("Max shift   {}  {:.3} Å", tag(d,idx), distance),
                                if rect.height()>=110. && ex.labels && ex.show_bond && !ex.triple.is_empty() {2} else {0});
                        }
                    }
                    if !ex.labels {
                        continue;
                    }
                    let active = hit(r, ex, s);
                    if let Some([a, _, b]) = track_ids(d, ex).filter(|_| ex.show_bond && (rect.height() >= 110. || fit.is_none() || !ex.atom_shift)) {
                        let z = &r["geometry"][&ex.triple];
                        if let (Some(dist), Some(angle)) =
                            (z["da"][s].as_f64(), z["angle"][s].as_f64())
                        {
                            let text = format!(
                                "{}    {:.2} Å  ·  {:.1}°{}",
                                short_track(d, ex),
                                dist,
                                angle,
                                if active { "" } else { "   ·   miss" }
                            );
                            annotate(
                                col,
                                rect,
                                camera,
                                (x[a] + x[b]) * 0.5,
                                center,
                                extent,
                                text,
                                0,
                            );
                        }
                    }
                    if let Some([a, b]) = ex.pin.or(p.nearest[i].filter(|_| ex.show_near)) {
                        let kind = if ex.pin.is_some() { "Pin" } else { "Nearest" };
                        annotate(
                            col,
                            rect,
                            camera,
                            (x[a] + x[b]) * 0.5,
                            center,
                            extent,
                            format!(
                                "{kind}   {} ↔ {}   {:.2} Å",
                                tag(d, a),
                                tag(d, b),
                                x[a].distance(x[b])
                            ),
                            1,
                        );
                    }
                }
            });
        });
        if let Some(i)=picked_atom {
            p.play=false;
            if ex.tools.picking {
                if !probe::neighbors(d,&ex.tools.path).contains(&i) {
                    self.note="Choose a distinct atom bonded to the last pick.".into();
                } else {
                    self.note.clear();
                    ex.tools.path.push(i);
                    if ex.tools.path.len()==4 {
                        let path=ex.tools.path.clone();
                        ex.tools.tab=1;
                        ex.tools.sample=s;
                        ex.tools.picking=false;
                        let anchor=d["motion"]["sample"].as_u64().map(|v|v as usize);
                        self.request_probe(path,anchor);
                        return;
                    }
                }
            } else {
                ex.tools.hydrogen=Some(i);
                ex.tools.vectors=5;
            }
        }
        if let Some((key, run)) = picked {
            self.diagnostic = run;
            self.selected = key;
            self.open_inspector();
        }
    }
}

#[test]
fn only_the_selected_triple_can_light_the_hydrogen_line() {
    let r = json!({"geometry":{"one":{"hits":[0,2]},"another":{"hits":[1]}}});
    let mut t = Explore::default();
    t.triple = "one".to_owned();
    assert!(hit(&r, &t, 0) && !hit(&r, &t, 1) && hit(&r, &t, 2));
    t.triple = "another".to_owned();
    assert!(hit(&r, &t, 1));
}

#[test]
fn view_frames_require_finite_vectors() {
    let raw =
        |v: f32| json!(base64::engine::general_purpose::STANDARD.encode(v.to_le_bytes().repeat(3)));
    assert!(coords(&raw(f32::NAN), 1).is_err());
    assert!(coords(&raw(1.), 2).is_err());
    assert_eq!(coords(&raw(1.), 1).unwrap(), vec![Vec3::ONE]);
}
