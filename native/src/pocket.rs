//! Display-only measurements of saved structures in their original coordinate frame.
pub mod compare;
pub mod wire;
use super::*;
use egui::{pos2, vec2, Pos2, Rect};
use glam::Vec3;
use std::collections::BTreeSet;

#[derive(Clone,serde::Serialize,serde::Deserialize)]
struct Atom {
    name: String,
    xyz: Vec3,
}

struct Residue {
    id: String,
    atoms: Vec<Atom>,
    extra: bool,
}

/// Snapshot of the frame used for both label projection and hit testing.
pub struct Viewport<'a> {
    pub cam: &'a render::Camera,
    pub depth: (f32, f32),
    pub origin: Vec3,
    pub radius: f32,
    pub rect: Rect,
    pub clicked: bool,
    pub reserved: &'a [Rect],
}

pub struct Catalog {
    hash: String,
    rows: Vec<Residue>,
}

impl Catalog {
    pub fn custom(model: &J) -> Self {
        let rows = list(&model["rows"])
            .iter()
            .zip(list(&model["labels"]))
            .map(|(r, names)| {
                let id = format!(
                    "{} {} {}",
                    r[0].as_str().unwrap_or_default(),
                    names[0].as_str().unwrap_or_default(),
                    r[1]
                );
                let atoms = list(names)
                    .iter()
                    .skip(1)
                    .enumerate()
                    .map(|(k, n)| Atom {
                        name: n.as_str().unwrap_or_default().into(),
                        xyz: Vec3::from_array(std::array::from_fn(|j| {
                            num(&r[3 + 3 * k + j]) as f32 * 0.001
                        })),
                    })
                    .collect();
                Residue {
                    id,
                    atoms,
                    extra: false,
                }
            })
            .collect();
        Self {
            hash: model["sha256"].as_str().unwrap_or_default().into(),
            rows,
        }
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

// Nearest heavy-atom geometry only. Atom names give standard protein elements.
fn pair_type(protein:&str, ligand:&str, distance:f32, extra:bool)->&'static str {
    if extra { return "Water / ion proximity"; }
    if distance < 2. {return "Short pair · review";}
    if distance <= 3.5 && protein.starts_with(['N','O']) && matches!(ligand,"N"|"O"|"NA"|"OA"|"NS"|"OS") {
        "Polar pair"
    } else if distance <= 4. && protein.starts_with('C') && matches!(ligand,"C"|"A") {
        "Carbon contact"
    } else if distance <= 4. && ((protein.starts_with('C') && matches!(ligand,"N"|"O"|"NA"|"OA"|"NS"|"OS"))
        || (protein.starts_with(['N','O']) && matches!(ligand,"C"|"A"))) {
        "Mixed C···N/O"
    } else if distance <= 4. { "Close contact" } else { "Nearby" }
}

struct Contact {
    kind: &'static str,
    symbol: String,
    row: usize,
    atom: usize,
    ligand: usize,
    distance: f32,
}

// Conservative broad phase. This skips the ligand loop only when even the
// enclosing axis-aligned box is farther than the search cutoff.
fn neighborhood(mol:&Molecule, radius:f32)->impl Fn(Vec3)->bool {
    let (lo,hi)=mol.xyz.iter().fold((Vec3::splat(f32::INFINITY),Vec3::splat(f32::NEG_INFINITY)),
        |(lo,hi), &p| (lo.min(p),hi.max(p)));
    let pad=Vec3::splat(radius + 0.001);
    move |p| p.cmpge(lo-pad).all() && p.cmple(hi+pad).all()
}
fn nearby(catalog: &Catalog, mol: &Molecule) -> Vec<Contact> {
    let mut result = Vec::new();
    let relevant=neighborhood(mol,10.);
    for (row, r) in catalog.rows.iter().enumerate() {
        let mut best = f32::INFINITY;
        let mut pair = (0, 0);
        for (i, a) in r.atoms.iter().enumerate() {
            if !relevant(a.xyz) { continue; }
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
            let symbol=mol.symbols[pair.1].clone();
            result.push(Contact {
                kind: pair_type(&r.atoms[pair.0].name,&symbol,best.sqrt(),r.extra),
                symbol,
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

#[derive(serde::Serialize,serde::Deserialize)]
pub struct Pocket {
    pub active: bool,
    #[serde(skip)]
    pub key: String,
    source: String,
    pub isolate: bool,
    pub center: Option<Vec3>,
    radius: f32,
    mode: usize,
    backbone: bool,
    side: bool,
    extras: bool,
    pinned: BTreeSet<String>,
    hidden: BTreeSet<String>,
    hide_all: bool,
    highlight: Option<usize>,
    name: String,
    #[serde(skip)]
    contacts: Vec<Contact>,
    pub details: bool,
    measure: usize,
    points: Vec<Atom>,
    #[serde(skip)]
    notice: String,
}

impl Pocket {
    // Limit overlay clutter only. The chemical inventory, measurements, pins and wire mesh are unchanged.
    fn nearest_markers_only(&self,focused:bool)->bool {
        self.mode==2 && self.measure==0 && !self.isolate && !focused
    }
}
#[test]
fn nearby_declutters_without_removing_measurement_targets(){
    let mut p=Pocket::default();
    assert!(p.nearest_markers_only(false));
    assert!(!p.nearest_markers_only(true));
    p.measure=2;
    assert!(!p.nearest_markers_only(false));
    p.measure=0;
    p.isolate=true;
    assert!(!p.nearest_markers_only(false));
    p.isolate=false;
    p.mode=5;
    assert!(!p.nearest_markers_only(false));
}
impl Default for Pocket {
    fn default() -> Self {
        Self {
            active: false,
            key: String::new(),
            source: String::new(),
            isolate: false,
            center: None,
            radius: 5.,
            mode: 2,
            backbone: true,
            side: true,
            extras: false,
            pinned: Default::default(),
            hidden: Default::default(),
            hide_all: false,
            highlight: None,
            name: String::new(),
            contacts: Vec::new(),
            details: false,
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
    // Rebind annotations only to atoms that still exist in this exact frame.
    pub fn rebind(&mut self,catalog:&Catalog,key:String,mol:&Molecule){
        if self.source!=catalog.hash || self.mode>5 || !(3.0..=10.).contains(&self.radius) ||
            !matches!(self.measure,0|2|3) || self.points.len()>self.measure ||
            self.pinned.len()+self.hidden.len()>2*catalog.rows.len() {
            *self=Self{active:self.active,..Default::default()};
            self.update(catalog,key,mol);return;
        }
        let mut names=std::collections::HashSet::new();
        for r in &catalog.rows {names.insert(r.id.as_str());}
        self.pinned.retain(|s|names.contains(s.as_str()));
        self.hidden.retain(|s|names.contains(s.as_str()));
        self.highlight=self.highlight.filter(|i|*i<catalog.rows.len());
        let atom_exists=|p:Vec3|catalog.rows.iter().any(|r|r.atoms.iter().any(|a|a.xyz==p));
        self.center=self.center.filter(|&c|atom_exists(c));
        if !self.points.iter().all(|a|atom_exists(a.xyz) || mol.xyz.contains(&a.xyz)){self.points.clear();}
        self.contacts=nearby(catalog,mol);
        self.key=key;
    }

    pub fn update(&mut self, catalog: &Catalog, key: String, mol: &Molecule) {
        if self.key == key && self.source == catalog.hash {
            return;
        }
        if self.source != catalog.hash {
            self.pinned.clear();
            if self.mode == 4 {
                self.mode = 2;
            }
            self.hide_all = false;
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
        self.hide_all = false;
        self.backbone = true;
        self.side = true;
        self.clear_focus();
        Ok(())
    }

    fn clear_focus(&mut self) {
        self.center = None;
        self.highlight = None;
        self.points.clear();
    }

    pub fn measure_picker(&mut self,ui:&mut Ui){
        let name=match self.measure{2=>"Distance",3=>"Angle",_=>"Pin"};
        ui.menu_button(format!("Measure · {name}"),|ui|{
            for (n,s) in [(0,"Pin mode"),(2,"Distance · Å"),(3,"Angle · °")]{
                let choice = ui.selectable_value(&mut self.measure, n, s);
                if choice.changed() {
                    self.points.clear();
                    if n > 0 && !self.backbone && !self.side {
                        self.backbone = true;
                        self.side = true;
                    }
                }
                if choice.clicked() { ui.close_menu(); }
            }
            if ui.button("Clear markers").clicked(){self.clear_focus();ui.close_menu();}
        });
    }
    pub fn recenter(&mut self) {
        self.center = None;
        self.highlight = None;
    }

    pub fn controls(&mut self, ui: &mut Ui, model: &Catalog, v: &mut View, system: usize) {
        if self.source != model.hash {
            ui.ctx().request_repaint();
            return;
        }
        if self.inspector(ui, model, &mut v.style, system) {
            // Move the focus without discarding the user's camera orientation.
            v.focus_residue();
        }
    }

    pub fn show_protein(&mut self) {
        self.isolate = false;
    }

    pub fn residues_hidden(&self) -> bool {
        self.hide_all
    }
    pub fn contact_visible(&self, id: Option<&str>) -> bool {
        !self.hide_all && id.is_none_or(|name| !self.hidden.contains(name))
    }
    pub fn toggle_residues(&mut self, style: &mut usize) -> bool {
        let ligand_only = *style == 2;
        self.hide_all = !ligand_only && !self.hide_all;
        if ligand_only {
            *style = 0;
            self.show_protein();
        }
        if !self.hide_all && !self.backbone && !self.side {
            self.backbone = true;
            self.side = true;
        }
        ligand_only
    }

    fn inspector(
        &mut self,
        ui: &mut Ui,
        model: &Catalog,
        style: &mut usize,
        system: usize,
    ) -> bool {
        let mut reset = false;
        ui.heading("Pocket labels");
        small(
            ui,
            match system {
                4 => "Imported model   ·   Author residue IDs",
                2 => "1IEP   ·   Author chain and residue number",
                _ => "8P0T   ·   PDB label chain and sequence number",
            },
        );
        let paused = *style == 2 || self.hide_all;
        ui.horizontal_wrapped(|ui| {
            if ui.button(if paused {"Show residues"} else {"Hide all residues"})
                .on_hover_text("Toggle residue labels, atom markers and measurements. Pins and individual visibility are kept.")
                .clicked() {
                self.toggle_residues(style);
            }
            if ui.button("Recenter").clicked() {
                self.recenter();
                reset = true;
            }
        });
        if *style == 2 {
            small(ui, "Ligand only. Show residues to return to the pocket.");
            return reset;
        }
        if self.hide_all {
            small(ui,"Residue markers and measurements are hidden. Choose Ligand only to hide the protein too.");
        } else {
            let limit = format!("Within {:.1} Å", self.radius.min(4.));
            let names = ["Off", "On hover", "Nearest labels", limit.as_str(), "Pinned", "All in radius"];
            crate::appearance::dropdown(ui,"label-scope",ui.available_width(),
                format!("Labels · {}", names.get(self.mode).unwrap_or(&"Unknown")),|ui| {
                for (i, name) in names.iter().enumerate() {
                    ui.selectable_value(&mut self.mode,i,*name);
                }
            });
            if ui
                .add(
                    egui::Slider::new(&mut self.radius, 3.0..=10.0)
                        .step_by(0.5)
                        .suffix(" Å")
                        .text("Radius"),
                )
                .changed()
            {
                self.points.clear();
            }
            let nearby = self.contacts.iter().filter(|c|
                c.distance <= self.radius && (!model.rows[c.row].extra || self.extras)).count();
            small(ui, &format!("{nearby} rows in radius · Labels may be limited by space."));
            small(ui,"Nearest heavy atoms · Proximity alone cannot confirm binding.");
            if self.mode == 4 {
                small(
                    ui,
                    "Pin a residue below or choose Nearest labels.",
                );
            }
            ui.checkbox(&mut self.details,"Contact types");
            if self.details {
                small(ui,"Nearest pair only. Polar pairs are N/O within 3.5 Å. Carbon pairs within 4 Å suggest packing. Charges, H positions and angles are unverified. Distances alone cannot identify bonds.");
            }
            ui.strong(if self.nearest_markers_only(false) {"Nearest markers · pin for detail"}else{"Atom markers"});
            ui.horizontal_wrapped(|ui| {
                let mut changed = ui.checkbox(&mut self.backbone, "Backbone").changed();
                changed |= ui.checkbox(&mut self.side, "Side chains").changed();
                if model.rows.iter().any(|r| r.extra) {
                    changed |= ui.checkbox(&mut self.extras, "Water / metal").changed();
                }
                if changed {
                    self.points.clear();
                }
            });
        }
        ui.checkbox(&mut self.isolate, "Isolate pocket")
            .on_hover_text(
                "Hide the protein surface or ribbons and keep the visible pocket markers.",
            );
        if self.hide_all {
            return reset;
        }

        ui.separator();
        ui.horizontal_wrapped(|ui| {
            self.measure_picker(ui);
            if ui
                .add_enabled(
                    !self.points.is_empty() || self.highlight.is_some(),
                    egui::Button::new("Clear"),
                )
                .clicked()
            {
                self.clear_focus();
            }
        });
        if self.measure > 0 {
            small(
                ui,
                if self.measure == 2 {
                    "Click two atom markers."
                } else {
                    "Click three atom markers. The second atom is the vertex."
                },
            );
            for (i, p) in self.points.iter().enumerate() {
                ui.label(format!("{}   {}", i + 1, p.name));
            }
            if self.points.len() == self.measure {
                ui.strong(measurement(&self.points).unwrap_or_else(|| "Undefined angle".into()));
            }
        }
        ui.horizontal_wrapped(|ui| {
            appearance::entry(ui, (ui.available_width() - 148.).max(117.),
                egui::TextEdit::singleline(&mut self.name).char_limit(32), "Pocket name",false);
            if ui
                .add_enabled(
                    !self.pinned.is_empty() && !self.name.trim().is_empty(),
                    egui::Button::new("Save"),
                )
                .on_disabled_hover_text("Pin at least one residue and enter a pocket name.")
                .clicked()
            {
                let obj = serde_json::json!({"schema":"oxiranyl-pocket/1","source":model.hash,
                    "name":self.name,"radius":self.radius,"pinned":self.pinned});
                self.notice = save("pocket.json", obj.to_string().as_bytes());
            }
            if ui.button("Restore").clicked() {
                pick(&["json"], 65536, move |app, choice| {
                    let catalog = if system == 4 {
                        app.study.catalog.as_ref()
                    } else {
                        Some(&app.d.catalogs[usize::from(system == 2)])
                    };
                    let result = choice.and_then(|(_, text)| {
                        let model = catalog.filter(|_| app.system == system)
                            .ok_or("The active structure changed.")?;
                        app.pocket.restore(model, &text).map_err(String::from)
                    });
                    app.pocket.notice = match result {
                        Ok(()) => {
                            app.v.focus_residue();
                            "Selection restored".into()
                        }
                        Err(e) => e,
                    };
                });
            }
        });
        if !self.notice.is_empty() {
            ui.label(&self.notice);
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(!self.hidden.is_empty(), egui::Button::new("Show hidden"))
                .clicked()
            {
                self.hidden.clear();
            }
            if ui
                .add_enabled(!self.pinned.is_empty(), egui::Button::new("Unpin all"))
                .clicked()
            {
                self.pinned.clear();
                if self.mode == 4 {
                    self.mode = 2;
                }
            }
        });
        let mut count = 0;
        let mut visible = 0;
        // Keep the action columns stationary as the text changes between Pin and Unpin.
        for c in &self.contacts {
            let r = &model.rows[c.row];
            if c.distance > self.radius || (r.extra && !self.extras) {
                continue;
            }
            let pinned = self.pinned.contains(&r.id);
            let hidden = self.hidden.contains(&r.id);
            if pinned && !hidden {
                count += 1;
            }
            visible += 1;
            ui.push_id(c.row, |ui| {
                let compact = ui.available_width() < 265.;
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = vec2(4., 3.);
                    let width = (ui.available_width() - if compact { 62. } else { 194. }).max(68.);
                    let name = egui::Button::new(&r.id)
                        .frame(false)
                        .selected(self.highlight == Some(c.row))
                        .corner_radius(appearance::CONTROL_RADIUS)
                        .stroke(egui::Stroke::NONE)
                        .truncate();
                    if ui
                        .add_sized([width, 29.], name)
                        .on_hover_text(format!(
                            "{} · {} to ligand atom {} · Center and highlight",
                            r.id,
                            r.atoms[c.atom].name,
                            c.ligand + 1
                        ))
                        .clicked()
                    {
                        // The requested row must be visible when the camera moves to it.
                        if self.mode == 4 && !pinned {
                            self.mode = 2;
                        }
                        if !self.backbone && !self.side {
                            self.backbone = true;
                            self.side = true;
                        }
                        self.highlight = Some(c.row);
                        self.hidden.remove(&r.id);
                        self.center = Some(r.atoms[c.atom].xyz);
                        reset = true;
                    }
                    ui.add_sized(
                        [58., 29.],
                        egui::Label::new(format!("{:.2} Å", c.distance)).extend(),
                    );
                    if ui
                        .add_sized(
                            [60., 29.],
                            egui::Button::new(if pinned { "Unpin" } else { "Pin" })
                                .selected(pinned)
                                .corner_radius(appearance::CONTROL_RADIUS)
                                .stroke(egui::Stroke::NONE),
                        )
                        .clicked()
                    {
                        if !self.pinned.remove(&r.id) {
                            self.pinned.insert(r.id.clone());
                            self.hidden.remove(&r.id);
                        }
                    }
                    if ui
                        .add_sized(
                            [60., 29.],
                            egui::Button::new(if hidden { "Show" } else { "Hide" }),
                        )
                        .clicked()
                        && !self.hidden.remove(&r.id)
                    {
                        self.hidden.insert(r.id.clone());
                        self.points.clear();
                        if self.highlight == Some(c.row) {
                            self.highlight = None;
                        }
                    }
                });
                if (self.details || self.pinned.contains(&r.id) || self.highlight == Some(c.row)) && !hidden {
                    small(ui,&format!("{}   ·   {} ↔ {} {}",c.kind,r.atoms[c.atom].name,mesh::symbol(&c.symbol),c.ligand+1));
                }
            });
        }
        if visible == 0 {
            small(ui, "No residues within the selected radius and layers.");
        }
        if count < self.pinned.len() {
            small(
                ui,
                "Some pins are hidden or outside the visible radius or layers.",
            );
        }
        reset
    }

    pub fn draw_contacts(&self, model:&Catalog, mol:&Molecule, mesh:&mut mesh::Mesh) {
        if !self.details || self.hide_all {return;}
        for c in &self.contacts {
            let r=&model.rows[c.row];
            let a=&r.atoms[c.atom];
            let main=matches!(a.name.as_str(),"N"|"C"|"CA"|"O"|"OXT");
            if c.distance>self.radius.min(4.) || self.hidden.contains(&r.id)
                || (self.mode==4 && !self.pinned.contains(&r.id))
                || (r.extra && !self.extras) || (!r.extra && !(if main{self.backbone}else{self.side})) {continue;}
            mesh.dash(a.xyz,mol.xyz[c.ligand]);
            mesh.sphere(a.xyz,0.15,mesh::atom_color(if r.extra {&a.name} else {a.name.get(..1).unwrap_or("")}));
            mesh.sphere(mol.xyz[c.ligand],0.23,mesh::atom_color(&c.symbol));
        }
    }

    pub fn contact_stamp(&self)->String{
        if !self.details || self.hide_all {return String::new();}
        format!("{}-{}-{}-{}-{}-{}-{:?}-{:?}",self.key,self.radius,self.mode,self.backbone,self.side,self.extras,self.hidden,self.pinned)
    }

    pub fn paint(
        &mut self,
        ui: &Ui,
        model: &Catalog,
        mol: &Molecule,
        viewport: Viewport<'_>,
    ) {
        let Viewport { cam, depth, origin, radius, rect, clicked, reserved } = viewport;
        if self.hide_all || !rect.is_positive() {
            return;
        }
        let paint = ui.painter().with_clip_rect(rect);
        let project = |xyz| {
            let p: Vec3 = cam.rot * (xyz - origin);
            rect.center()
                + cam.pan
                + vec2(p.x, -p.y) * cam.zoom * rect.width().min(rect.height()) / (2. * radius)
        };
        // Ignore atoms behind a temporary inspector, sidebar or command window.
        let pointer = ui.ctx().pointer_hover_pos().filter(|_| ui.rect_contains_pointer(rect));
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
            if self.mode == 4 && !pinned {
                continue;
            }
            let highlighted = self.highlight == Some(c.row);
            let mut anchor = None;
            let nearest_only=self.nearest_markers_only(pinned || highlighted);
            for (i, a) in r.atoms.iter().enumerate() {
                if nearest_only && i!=c.atom {continue;}
                let main = matches!(a.name.as_str(), "N" | "C" | "CA" | "O" | "OXT");
                if !r.extra && !(if main { self.backbone } else { self.side }) {
                    continue;
                }
                let (back,front)=depth;
                if !self.isolate && !(back..=front).contains(&(cam.rot*(a.xyz-origin)).z) {continue;}
                let p = project(a.xyz);
                if !rect.contains(p) {
                    continue;
                }
                if i == c.atom {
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
        used.extend_from_slice(reserved);
        // Leave space around the displayed ligand when placing text boxes.
        used.extend(
            mol.xyz
                .iter()
                .map(|&xyz| Rect::from_center_size(project(xyz), vec2(14., 14.))),
        );
        // Keep text off bonds as well as atom centers, even when zoomed in.
        for &[a,b] in &mol.bonds {
            let (a,b)=(project(mol.xyz[a]),project(mol.xyz[b]));
            if Rect::from_two_pos(a,b).intersects(rect) {
                used.push(Rect::from_two_pos(a,b).expand(3.));
            }
        }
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
                2 => pinned || highlighted || drawn < if rect.width()<500. || rect.height()<280. {3}else{8},
                3 => c.distance <= 4.,
                4 => pinned,
                _ => true,
            };
            if !eligible {
                continue;
            }
            let r = &model.rows[c.row];
            let text = if self.details {format!("{} · {} ↔ {}{} · {} · {:.2} Å",r.id,r.atoms[c.atom].name,mesh::symbol(&c.symbol),c.ligand+1,c.kind,c.distance)}
                       else {format!("{}   {:.2} Å", r.id, c.distance)};
            let dark=ui.visuals().dark_mode;
            let color=match (pinned || highlighted,dark) {
                (true,true)=>Color32::from_rgb(255,212,137),
                (true,false)=>Color32::from_rgb(126,65,3),
                (false,true)=>Color32::WHITE,
                (false,false)=>Color32::from_gray(33),
            };
            let galley = paint.layout_no_wrap(text, egui::FontId::proportional(12.), color);
            let size = galley.size() + vec2(16., 10.);
            if let Some(box_rect) = place_label(rect, &used, p, size) {
                let edge = box_rect.clamp(p);
                paint.line_segment([p, edge], egui::Stroke::new(1_f32, Color32::from_gray(148)));
                paint.rect_filled(
                    box_rect,
                    crate::appearance::CONTROL_RADIUS,
                    if dark {Color32::from_black_alpha(219)}else{Color32::from_white_alpha(240)},
                );
                paint.galley(box_rect.min + vec2(8., 5.), galley, color);
                used.push(box_rect.expand(3.));
                drawn += 1;
            }
        }
    }
}

pub(crate) fn place_label(frame: Rect, used: &[Rect], anchor: Pos2, size: egui::Vec2) -> Option<Rect> {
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
    fn inspector_clicks_hide_restore_and_keep_pins() {
        let model = Catalog {
            hash: "fake".into(),
            rows: vec![Residue {
                id: "A GLY 1".into(),
                atoms: vec![atom(Vec3::X)],
                extra: false,
            }],
        };
        let mol = Molecule {
            xyz: vec![Vec3::ZERO],
            symbols: vec!["C".into()],
            ..Default::default()
        };
        for width in [238., 306., 480.] {
            let mut panel = crate::ui_test::Panel::new(width);
            let mut p = Pocket::default();
            let mut style = 0;
            p.update(&model, "one".into(), &mol);
            macro_rules! click {
                ($name:expr) => {
                    panel.click($name, |ui| {
                        p.inspector(ui, &model, &mut style, 2);
                    })
                };
            }
            click!("A GLY 1");
            assert_eq!(p.center, Some(Vec3::X));
            click!("Hide all residues");
            assert_eq!(p.center,Some(Vec3::X));
            click!("Show residues");
            click!("Backbone");
            click!("Backbone");
            click!("Hide");
            click!("Show");
            assert_eq!(p.center,Some(Vec3::X));
            click!("Recenter");
            assert!(p.center.is_none() && p.highlight.is_none());
            click!("Hide");
            assert!(p.hidden.contains("A GLY 1"));
            click!("Show");
            assert!(p.hidden.is_empty());
            click!("Hide");
            click!("Show hidden");
            assert!(p.hidden.is_empty());
            click!("Pin");
            assert!(p.pinned.contains("A GLY 1"));
            click!("Unpin");
            assert!(p.pinned.is_empty());
            click!("Pin");
            click!("Labels · Nearest labels");
            click!("Pinned");
            assert_eq!(p.mode, 4);
            click!("Hide all residues");
            assert!(p.hide_all && !panel.labels.iter().any(|(s, _, _)| s == "A GLY 1"));
            click!("Show residues");
            assert!(!p.hide_all && p.pinned.contains("A GLY 1"));
            click!("Unpin all");
            assert!(p.pinned.is_empty());
            click!("Labels · Nearest labels");
            click!("Pinned");
            click!("A GLY 1");
            assert_eq!(p.mode, 2);
            assert_eq!(p.highlight, Some(0));
            assert!(p.pinned.is_empty());
            click!("Measure · Pin");
            click!("Angle · °");
            assert_eq!(p.measure, 3);
            p.points.push(atom(Vec3::X));
            click!("Measure · Angle");
            click!("Angle · °");
            assert_eq!(p.points.len(), 1);
            let mut copy: Pocket=serde_json::from_slice(&serde_json::to_vec(&p).unwrap()).unwrap();
            copy.rebind(&model,"one".into(),&mol);
            assert_eq!(copy.points.len(),1);
            assert_eq!(copy.center,Some(Vec3::X));
            copy.source="different frame".into();
            copy.rebind(&model,"two".into(),&mol);
            assert!(copy.points.is_empty() && copy.center.is_none());
            click!("Clear");
            assert!(p.points.is_empty());
            click!("Measure · Angle");
            click!("Distance · Å");
            assert_eq!(p.measure, 2);
            click!("Side chains");
            click!("Backbone");
            click!("Isolate pocket");
            assert!(!p.side && !p.backbone && p.isolate);
            style = 2;
            click!("Show residues");
            assert_eq!(style, 0);
            assert!(!p.isolate);
        }
    }

    #[test]
    fn hidden_overlays_are_not_painted_or_pickable() {
        let model = Catalog {
            hash: "fake".into(),
            rows: vec![Residue {
                id: "A GLY 1".into(),
                atoms: vec![atom(Vec3::ZERO)],
                extra: false,
            }],
        };
        let mol = Molecule {
            xyz: vec![Vec3::X],
            symbols: vec!["C".into()],
            ..Default::default()
        };
        let mut p = Pocket::default();
        p.update(&model, "one".into(), &mol);
        p.measure = 2;
        p.points.push(atom(Vec3::X));
        let mut panel = crate::ui_test::Panel::new(520.);
        for hidden in [false, true, false] {
            p.hide_all = hidden;
            panel.show(|ui| {
                p.paint(
                    ui,
                    &model,
                    &mol,
                    Viewport {
                        cam: &render::Camera::default(),
                        depth: render::Camera::default().displayed_limits(false),
                        origin: Vec3::ZERO,
                        radius: 8.,
                        rect: Rect::from_min_size(pos2(0., 0.), vec2(500., 500.)),
                        clicked: false,
                        reserved: &[],
                    },
                )
            });
            assert_eq!(
                panel.labels.iter().any(|(s, _, _)| s.contains("A GLY 1")),
                !hidden
            );
            assert_eq!(panel.labels.iter().any(|(s, _, _)| s == "1"), !hidden);

            // The atom at the origin projects to the center of this viewport.
            panel.click_at(pos2(250., 250.), |ui| {
                p.paint(
                    ui,
                    &model,
                    &mol,
                    Viewport {
                        cam: &render::Camera::default(),
                        depth: render::Camera::default().displayed_limits(false),
                        origin: Vec3::ZERO,
                        radius: 8.,
                        rect: Rect::from_min_size(pos2(0., 0.), vec2(500., 500.)),
                        clicked: ui.input(|i| i.pointer.primary_clicked()),
                        reserved: &[],
                    },
                )
            });
            assert_eq!(p.points.len(), if hidden { 1 } else { 2 });
            p.points.truncate(1);
        }
    }

    #[test]
    fn labels_fit_without_collision() {
        let frame = Rect::from_min_size(Pos2::ZERO, vec2(400., 300.));
        let a = place_label(frame, &[], frame.center(), vec2(116., 24.)).unwrap();
        let b = place_label(frame, &[a], frame.center(), vec2(116., 24.)).unwrap();
        assert!(!a.intersects(b) && frame.contains_rect(b));
    }
}

#[test]
fn contact_classes_are_restricted_to_nearest_pair_evidence(){
    assert_eq!(pair_type("CA","A",4.,false),"Carbon contact");
    assert_eq!(pair_type("O","NA",3.5,false),"Polar pair");
    assert_eq!(pair_type("N","OA",3.51,false),"Close contact");
    assert_eq!(pair_type("N","OA",1.9,false),"Short pair · review");
    assert_eq!(pair_type("O","N",3.,true),"Water / ion proximity");
}
