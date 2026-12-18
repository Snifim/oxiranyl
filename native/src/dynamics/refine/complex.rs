use super::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(super) struct Model {
    pub prm: Option<String>,
    pub inp: Option<String>,
    pub code: String,
    pub review: bool,
    pub from_pose: bool,
    pub full: bool,
    pub lines: bool,
    pub wire: bool,
    pub ribbon: Option<render::Draw>,
    pub hide_ribbon: bool,
    pub mobile: BTreeSet<String>,
    pub pin: Option<String>,
    pub snapshot: J,
    pub show_input: bool,
    pub show_abl: bool,
    pub notice: String,
    pub surface: Option<render::Draw>,
    pub surface_request: bool,
    pub waiting: Option<std::sync::mpsc::Receiver<mesh::Mesh>>,
    pub deposited: Option<Arc<mesh::Protein>>,
    pub surface_frame: Vec<Vec3>,
    pub armed: bool,
}

pub(super) fn split(d: &J) -> usize {
    d["topology"]["split"]
        .as_u64()
        .map(|x| x as usize)
        .unwrap_or(list(&d["xyz"]).len() / 2)
}

pub(super) fn key(a: &J) -> &str {
    a["id"]
        .as_str()
        .unwrap_or("")
        .rsplit_once(':')
        .map(|x| x.0)
        .unwrap_or("")
}
pub(super) fn residue_shell(atoms: &[J], xyz: &[Vec3], center: Vec3, radius: f32) -> Vec<bool> {
    let included = atoms
        .iter()
        .zip(xyz)
        .filter(|(a, p)| a["element"] != "H" && p.distance(center) <= radius)
        .map(|(a, _)| key(a))
        .collect::<BTreeSet<_>>();
    atoms.iter().map(|a| included.contains(key(a))).collect()
}

pub(super) fn atom_name(a: &J) -> &str {
    a["id"]
        .as_str()
        .unwrap_or("")
        .rsplit(':')
        .next()
        .unwrap_or("")
}
fn code(a: &J) -> &str {
    a["residue"].as_str().unwrap_or("")
}
fn label(a: &J) -> String {
    format!(
        "{} {}",
        code(a),
        a["origin"]
            .as_str()
            .or_else(|| a["id"].as_str())
            .unwrap_or("")
    )
}
pub(super) fn read_model(d: &J) -> bool {
    let atoms = list(&d["topology"]["atoms"]);
    let n = atoms.len();
    let b = split(d);
    (2..=8192).contains(&n)&&b>0&&b<n && accepted(d,n)
      && atoms.iter().all(|a|a["id"].as_str().is_some_and(|id|id.split(':').count()==3)&&a["element"].is_string()&&a["residue"].is_string())
      && list(&d["topology"]["bonds"]).iter().all(|pair|matches!((pair[0].as_u64(),pair[1].as_u64()),(Some(i),Some(j)) if i!=j && i<n as u64 && j<n as u64))
}
impl Workspace {
    pub(crate) fn display_protein(&mut self, p: Arc<mesh::Protein>) {
        self.model.deposited = Some(p);
    }
    pub(crate) fn dock(&mut self, d: J, cam: &render::Camera) {
        *self = Self {
            selected: split(&d),
            doc: d,
            grab: true,
            group: 2,
            dirty: true,
            region: 1,
            stiffness: 2000,
            ..Default::default()
        };
        self.camera.rot = cam.rot;
        self.model = Model {
            from_pose: true,
            full: false,
            lines: true,
            ..Default::default()
        };
    }
    pub(crate) fn in_progress(&self) -> bool {
        self.busy()
    }
    pub(super) fn pose(&self) -> bool {
        self.doc["topology"]["kind"] == "pose"
    }
    pub(super) fn prepared(&self) -> bool {
        self.doc["topology"]["kind"] == "amber"
    }
    pub(super) fn load_pair(&mut self) {
        let mut req = json!({"op":"open","kind":"amber","topology":self.model.prm,"coordinates":self.model.inp,
            "ligand":self.model.code.trim(),"reviewed":self.model.review,"confirmed":self.model.review,"source":"Prepared AMBER"});
        if self.pose() {
            let d = &self.doc;
            req["source"] = json!(format!(
                "{} · {}",
                d["topology"]["assembly"], d["topology"]["source"]
            ));
            req["evidence"] = d["topology"]["poseEvidence"].clone();
            req["mapping"]=list(&d["topology"]["atoms"]).iter().enumerate().filter(|(_,a)|a["element"]!="H" && a["extra"]!=true).map(|(i,a)|{
                json!({"id":a["id"],"index":i,"element":a["element"],"ligand":i>=split(d),"name":atom_name(a),"residue":code(a),"xyz":d["xyz"][i]})
            }).collect::<Vec<J>>().into();
        }
        let cam = self.camera.clone();
        let snapshot = if self.pose() {
            self.doc.take()
        } else {
            J::Null
        };
        *self = Self {
            session: Some(Session::new()),
            grab: true,
            stiffness: 2000,
            region: 1,
            camera: cam,
            ..Default::default()
        };
        self.model.from_pose = !snapshot.is_null();
        self.model.snapshot = snapshot;
        self.send("Checking AMBER inputs", req);
    }
    pub(super) fn load_abl(&mut self) {
        let mut req = json!({"op":"open","kind":"abl","confirmed":true,"run":1,"rank":1});
        let pose = self.pose();
        if pose {
            let d = &self.doc;
            let ids = &d["topology"]["poseEvidence"]["abl"];
            req["run"] = ids[0].clone();
            req["rank"] = ids[1].clone();
            req["source"] = d["topology"]["source"].clone();
            req["mapping"] = list(&d["topology"]["atoms"])
                .iter()
                .enumerate()
                .filter(|(_, a)| a["element"] != "H" && a["extra"] != true)
                .map(|(i, a)| {
                    json!({"id":a["id"],"element":a["element"],"residue":a["residue"],
                                  "ligand":i>=split(d),"xyz":d["xyz"][i]})
                })
                .collect::<Vec<_>>()
                .into();
        }
        let cam = self.camera.clone();
        let pending_pair = if pose { self.view_pair() } else { J::Null };
        let snapshot = if pose { self.doc.take() } else { J::Null };
        *self = Self {
            session: Some(Session::new()),
            grab: true,
            group: 2,
            region: 3,
            stiffness: 2000,
            pending_pair,
            camera: if pose { cam } else { Default::default() },
            ..Default::default()
        };
        self.model.snapshot = snapshot;
        self.model.from_pose = pose;
        self.send("Checking 1IEP atoms and parameters", req);
    }
    pub(super) fn abl_setup(&mut self, ui: &mut Ui) {
        if !self.model.show_abl {
            return;
        }
        let mut open = false;
        ui.group(|ui|{
            ui.strong(if self.pose(){"Prepare the original saved pose"}else{"Imatinib · ABL · 1IEP · run 1 · pose 1"});
            small(ui,"Chain A 225–498 · ff14SB · modeled OXT and H · charged termini · neutral HIE. Imatinib +1 · GAFF2 with AM1-BCC and estimated terms.");
            small(ui,"Exploratory vacuum model without waters or ions. No binding or stability estimate. Opening replaces this workspace and resets manual changes. Save first.");
            ui.horizontal_wrapped(|ui|{
                open=ui.button("Open prepared complex").clicked();
                if ui.button("Cancel").clicked(){self.model.show_abl=false;}
            });
        });
        if open {
            self.load_abl();
        }
    }
    pub(super) fn inputs(&mut self, ui: &mut Ui) {
        if !self.model.show_input {
            return;
        }
        ui.group(|ui| {
            small(ui,"Reviewed noncovalent systems only · explicit H · ligand last · ≤8192 atoms · vacuum. Verify all atom identities, stereo, protonation and force-field terms independently. CP-17 is excluded.");
            if self.pose(){small(ui,"Match the original pose in its protein frame. Display-only waters and ions are excluded. A drag preview is never used as input.")}
            ui.horizontal_wrapped(|ui|{
                for i in 0..2{
                    let loaded=if i==0{self.model.prm.is_some()}else{self.model.inp.is_some()};
                    if ui.button(format!("{} {}",if i==0{"prmtop"}else{"inpcrd"},if loaded{"✓"}else{"…"})).clicked(){
                        let types:&'static [&'static str]=if i==0{&["prmtop","parm7"]}else{&["inpcrd","rst7"]};
                        pick(types,if i==0{8000000}else{1000000},move|app,result|{
                            let m=&mut app.motion.refine.model;
                            m.review=false;
                            match result{Ok((_,text))=>{m.notice.clear();if i==0{m.prm=Some(text)}else{m.inp=Some(text)}},Err(e)=>m.notice=e}
                        });
                    }
                }
                if ui.add(egui::TextEdit::singleline(&mut self.model.code).desired_width(125.).char_limit(8).hint_text("Ligand code")).changed(){self.model.review=false;}
                ui.checkbox(&mut self.model.review,"I verified this pair");
                if ui.add_enabled(self.model.prm.is_some()&&self.model.inp.is_some()&&!self.model.code.trim().is_empty()&&self.model.review,egui::Button::new("Check & open")).clicked(){self.load_pair();}
            });
            if !self.model.notice.is_empty(){ui.label(&self.model.notice);}
        });
    }
    pub(super) fn framing(&self, x: &[Vec3]) -> (Vec3, f32) {
        if !self.doc["topology"]["split"].is_number() {
            return (
                x.iter().sum::<Vec3>() / x.len() as f32,
                if self.product { 10. } else { 7.6 },
            );
        }
        let fit = if self.model.full {
            x
        } else {
            &x[split(&self.doc)..]
        };
        let mid = fit.iter().sum::<Vec3>() / fit.len() as f32;
        (
            mid,
            fit.iter().map(|v| v.distance(mid)).fold(0f32, f32::max)
                + if self.model.full { 2. } else { 6. },
        )
    }
    // Surface meshes are specific to one displayed receptor frame. Allow play
    // while a background calculation is finishing, but never reuse a stale mesh.
    pub(super) fn surface(
        &mut self,
        ui: &mut Ui,
        renderer: &Arc<render::Renderer>,
        x: &[Vec3],
        center: Vec3,
    ) {
        if !self.doc["topology"]["split"].is_number() {
            return;
        }
        let n = split(&self.doc);
        if self.model.surface_request {
            self.model.surface_request = false;
            let mut model = mesh::Protein::default();
            let atoms = list(&self.doc["topology"]["atoms"]);
            for (i, p) in x[..n].iter().enumerate() {
                if atoms[i]["element"] == "H" || atoms[i]["extra"] == true {
                    continue;
                }
                let sym = atoms[i]["element"]
                    .as_str()
                    .unwrap_or("")
                    .chars()
                    .next()
                    .unwrap_or('C');
                model
                    .atoms
                    .push((*p, crate::sterics::display_radius(sym).unwrap_or(1.7)));
            }
            model.center = center;
            model.extent = x[..n].iter().map(|p| p.distance(center)).fold(0., f32::max) + 5.;
            let (tx, rx) = std::sync::mpsc::channel();
            self.model.waiting = Some(rx);
            self.model.surface_frame = x[..n].to_vec();
            let full = self.model.full;
            std::thread::spawn(move || {
                let _ = tx.send(model.surface(center, full, None).0);
            });
        }
        if let Some(rx) = &self.model.waiting {
            match rx.try_recv() {
                Ok(surface) => {
                    self.model.surface = renderer.upload(&surface);
                    self.model.waiting = None;
                }
                Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                    self.model.waiting = None;
                    self.note = "Surface unavailable.".into();
                }
                Err(_) => ui
                    .ctx()
                    .request_repaint_after(std::time::Duration::from_millis(30)),
            }
        }
        if self.model.surface.is_some() && self.model.surface_frame != x[..n] {
            self.model.surface = None;
        }
    }
    pub(super) fn context(&mut self, renderer: &Arc<render::Renderer>, x: &[Vec3], center: Vec3) {
        if self.model.hide_ribbon || !self.doc["topology"]["split"].is_number() {
            self.model.ribbon = None;
            return;
        }
        let atoms = list(&self.doc["topology"]["atoms"]);
        let mut model = mesh::Protein::default();
        if let Some(p) = &self.model.deposited {
            if self.model.ribbon.is_none() {
                renderer.update_dynamic(&mut self.model.ribbon, &p.ribbon(center, true));
            }
            return;
        }
        let mut residues = BTreeMap::new();
        for (i, a) in atoms[..split(&self.doc)].iter().enumerate() {
            if a["extra"] != true {
                residues.insert((key(a), atom_name(a)), i);
            }
        }
        let mut seg = 0;
        let mut prev: Option<(Vec3, &str)> = None;
        for (i, a) in atoms[..split(&self.doc)].iter().enumerate() {
            if atom_name(a) != "CA" {
                continue;
            }
            let chain = key(a).split(':').next().unwrap();
            let (Some(&c), Some(&o)) = (residues.get(&(key(a), "C")), residues.get(&(key(a), "O")))
            else {
                continue;
            };
            if prev.is_none_or(|(p, ch)| ch != chain || p.distance(x[i]) > 4.4) {
                seg += 1
            }
            model.chain.push((
                x[i],
                x[o] - x[c],
                if self.doc["topology"]["kind"] == "helix" {
                    'H'
                } else {
                    'L'
                },
                seg,
            ));
            prev = Some((x[i], chain));
        }
        renderer.update_dynamic(&mut self.model.ribbon, &model.ribbon(center, true));
    }
}

#[derive(Clone)]
pub(super) struct Hit {
    pub i: usize,
    pub j: usize,
    pub dist: f32,
    pub class: &'static str,
    pub angle: Option<f32>,
}
pub(super) fn contacts(d: &J, x: &[Vec3], cutoff: f32) -> BTreeMap<String, Hit> {
    let atoms = list(&d["topology"]["atoms"]);
    let n = split(d);
    let mut out = BTreeMap::new();
    let lo = x[n..]
        .iter()
        .copied()
        .fold(Vec3::splat(f32::MAX), Vec3::min)
        - Vec3::splat(cutoff);
    let hi = x[n..]
        .iter()
        .copied()
        .fold(Vec3::splat(f32::MIN), Vec3::max)
        + Vec3::splat(cutoff);
    let mut hs: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut adj = vec![Vec::new(); x.len()];
    for b in list(&d["topology"]["bonds"]) {
        let (a, b) = (num(&b[0]) as usize, num(&b[1]) as usize);
        adj[a].push(b);
        adj[b].push(a);
        if atoms[a]["element"] == "H" {
            hs.entry(b).or_default().push(a)
        }
        if atoms[b]["element"] == "H" {
            hs.entry(a).or_default().push(b)
        }
    }
    let heavy: Vec<_> = (n..x.len())
        .filter(|&i| atoms[i]["element"] != "H")
        .collect();
    let supported = list(&d["topology"]["additionalAcceptors"]);
    let mut grid = BTreeMap::<[i32; 3], Vec<usize>>::new();
    let cell = |p: Vec3| (p / cutoff).floor().as_ivec3().to_array();
    for j in heavy {
        grid.entry(cell(x[j])).or_default().push(j);
    }
    for i in 0..n {
        if atoms[i]["element"] == "H" || x[i].cmplt(lo).any() || x[i].cmpgt(hi).any() {
            continue;
        }
        let [a, b, c] = cell(x[i]);
        for u in a - 1..=a + 1 {
            for v in b - 1..=b + 1 {
                for w in c - 1..=c + 1 {
                    let Some(js) = grid.get(&[u, v, w]) else {
                        continue;
                    };
                    for &j in js {
                        let dist = x[i].distance(x[j]);
                        if dist > cutoff {
                            continue;
                        }
                        let k = key(&atoms[i]);
                        if out.get(k).is_some_and(|h: &Hit| h.dist <= dist) {
                            continue;
                        }
                        let polar =
                            |t: usize| matches!(atoms[t]["element"].as_str(), Some("N" | "O"));
                        let mut angle = None;
                        let class = if dist < 2. {
                            "Short pair"
                        } else if atoms[i]["extra"] == true {
                            "Water / ion"
                        } else if polar(i) && polar(j) && dist <= 3.5 {
                            for (d, a) in [(i, j), (j, i)] {
                                if !supported.iter().any(|x| x.as_u64() == Some(a as u64))
                                    && (atoms[a]["element"] != "O"
                                        || !(adj[a].len() == 1
                                            && atoms[adj[a][0]]["element"] == "C"
                                            || adj[a].len() == 2
                                                && adj[a]
                                                    .iter()
                                                    .all(|&id| atoms[id]["element"] == "H")))
                                {
                                    continue;
                                }
                                if let Some(hs) = hs.get(&d) {
                                    for &h in hs {
                                        if (0.7..=1.25).contains(&x[d].distance(x[h]))
                                            && (0.001..=2.5).contains(&x[h].distance(x[a]))
                                        {
                                            let deg = (x[d] - x[h])
                                                .angle_between(x[a] - x[h])
                                                .to_degrees();
                                            if deg >= 120. {
                                                angle = Some(deg);
                                            }
                                        }
                                    }
                                }
                            }
                            if angle.is_some() {
                                "H geometry"
                            } else {
                                "Polar pair"
                            }
                        } else if atoms[i]["element"] == "C" && atoms[j]["element"] == "C" {
                            "C contact"
                        } else {
                            "Nearby"
                        };
                        out.insert(
                            k.to_string(),
                            Hit {
                                i,
                                j,
                                dist,
                                class,
                                angle,
                            },
                        );
                    }
                }
            }
        }
    }
    out
}
impl Workspace {
    pub(super) fn contact_panel(&mut self, ui: &mut Ui) {
        if self.product {
            return;
        }
        let x = self.moved();
        let d = &self.doc;
        let orig = xyz(d);
        let start = contacts(d, &orig, 4.);
        let now = contacts(d, &x, 4.);
        let active = contacts(d, &orig, 5.);
        audit::show(ui, d, &x, list(&d["topology"]["atoms"]), &now);
        if let Some(k) = self.model.pin.clone() {
            self.track_residue(ui, &k, &orig, &x, start.get(&k), now.get(&k));
        }
        self.trajectory_report(ui);
        let atoms = list(&self.doc["topology"]["atoms"]);
        let mut keys = now
            .keys()
            .chain(start.keys())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        keys.sort_by(|a, b| {
            let dist = |k: &String| now.get(k).map_or(10., |h| h.dist);
            dist(a).total_cmp(&dist(b))
        });
        let mut pin = self.model.pin.clone();
        let mut mobile = self.model.mobile.clone();
        ui.separator();
        ui.strong(format!("Contacts   ·   {} within 4 Å", now.len()));
        small(ui,"Nearest heavy pair per residue. Click to pin. Geometry alone cannot establish binding.");
        if self.session.is_some() && matches!(self.region, 1 | 3) {
            ui.collapsing("Flexible residues · within 5 Å", |ui| {
                small(ui, "Empty selection includes the entire original pocket.");
                for (k, h) in &active {
                    let mut on = mobile.contains(k);
                    if ui
                        .add_enabled(
                            !self.busy(),
                            egui::Checkbox::new(&mut on, format!("{}   {}", code(&atoms[h.i]), k)),
                        )
                        .changed()
                    {
                        if on {
                            mobile.insert(k.clone());
                        } else {
                            mobile.remove(k);
                        }
                    }
                }
            });
        }
        if let Some(k) = self.model.pin.clone().as_ref() {
            if let Some(h) = now.get(k) {
                let a = &atoms[h.i];
                ui.label(format!(
                    "Nearest   {}  ↔  {}  ·  {:.2} Å",
                    label(a),
                    label(&atoms[h.j]),
                    x[h.i].distance(x[h.j])
                ));
                if let Some(angle) = h.angle {
                    small(ui, &format!("D–H–A candidate   {angle:.1}°"))
                }
                if self.final_frame() && !self.changed() && !self.busy() {
                    let t = &self.result()["pairTerms"][k];
                    if t.is_array() {
                        small(ui,&format!("Direct pair sum · kJ/mol\nCoulomb {:.2}   ·   LJ {:.2}\nVacuum terms only. No affinity estimate.",num(&t[0]),num(&t[1])));
                    }
                }
            }

            if ui.small_button("Unpin").clicked() {
                pin = None
            }
        }
        egui::ScrollArea::vertical()
            .id_salt("contact-list")
            .max_height(260.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                for k in keys {
                    let (a, b) = (start.get(k), now.get(k));
                    let h = b.or(a).unwrap();
                    let change = match (a, b) {
                        (Some(l), Some(r)) if l.i == r.i && l.j == r.j => "Kept",
                        (Some(_), Some(_)) => "Shifted",
                        (None, _) => "Gained",
                        _ => "Lost",
                    };
                    let dist =
                        |h: Option<&Hit>| h.map_or("—".to_owned(), |v| format!("{:.2}", v.dist));
                    if ui
                        .selectable_label(
                            pin.as_ref() == Some(k),
                            format!("{} {}    {} → {} Å", code(&atoms[h.i]), k, dist(a), dist(b)),
                        )
                        .clicked()
                    {
                        pin = Some(k.clone());
                    }
                    small(
                        ui,
                        &format!(
                            "{change} · {} · {} ↔ {}",
                            h.class,
                            atom_name(&atoms[h.i]),
                            atom_name(&atoms[h.j])
                        ),
                    );
                }
            });
        if self.result()["method"] == "LangevinMiddle" && !self.changed() && !self.busy() {
            let report = &self.result()["occupancy"];
            ui.collapsing("MD occupancy · explicit H",|ui|{
                let total=list(&self.result()["samples"]).len();
                for h in list(&report["hydrogen"]){
                    ui.label(format!("{}    {} / {total}",h["pair"].as_str().unwrap_or(""),h["count"]));
                    if h["entries"].is_number(){
                        let on=list(&h["activeFrames"]).iter().any(|x|x.as_u64()==Some(self.player.cursor as u64));
                        small(ui,&format!("{} now · {} gained · {} lost between samples",if on{"Present"}else{"Absent"},h["entries"],h["exits"]));
                    }
                }
                if list(&report["hydrogen"]).is_empty(){small(ui,"No qualifying cross-chain hydrogen geometry.")}
                small(ui,"Carbonyl / water O and supported STI nitrogen acceptors. D–A 2–3.5 Å, H–A ≤2.5 Å, D–H–A ≥120°. Short sampled counts only.");
            });
        }
        if pin != self.model.pin {
            self.tracking = tracking::Tracker::default();
            self.model.pin = pin;
            self.dirty = true;
        }
        if mobile != self.model.mobile {
            self.model.mobile = mobile;
            self.confirmed = false;
        }
    }
}

#[test]
fn comparison_uses_both_receptor_and_ligand_coordinates() {
    let d = json!({"topology":{"atoms":[
        {"id":"A:1:O","element":"O","residue":"TST"},
        {"id":"A:1:C","element":"C","residue":"TST"},
        {"id":"B:1:N","element":"N","residue":"LIG"},
        {"id":"B:1:H","element":"H","residue":"LIG"}],
        "bonds":[[0,1,1],[2,3,1]],"split":2}});
    let mut x = vec![Vec3::ZERO, -Vec3::X, Vec3::X * 3., Vec3::X * 2.];
    let h = contacts(&d, &x, 4.);
    assert_eq!(h["A:1"].class, "H geometry");
    x[0].x = -2.;
    x[1].x = -3.;
    assert!(contacts(&d, &x, 4.).is_empty());
    x[2].x = 1.;
    x[3].x = 0.;
    assert_eq!(contacts(&d, &x, 4.)["A:1"].dist, 3.);
}

#[test]
fn pocket_shell_preserves_whole_residues_without_borrowing_other_chains() {
    let a = json!([{"id":"A:1:CA","element":"C"},{"id":"A:1:O","element":"O"},
                  {"id":"B:1:CA","element":"C"},{"id":"B:1:H","element":"H"}]);
    assert_eq!(
        residue_shell(
            list(&a),
            &[Vec3::X, 3. * Vec3::X, 4. * Vec3::X, Vec3::ZERO],
            Vec3::ZERO,
            1.5
        ),
        [true, true, false, false]
    );
}
