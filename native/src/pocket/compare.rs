//! Contact evidence for two poses in a single, unchanged receptor frame.
mod geometry;
mod screens;
use super::*;
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Clone, Default)]
pub struct Evidence {
    pub label: String,
    pub identity: String,
    pub roles: J,
    pub donors: J,
    pub origin: J,
}
impl Evidence {
    pub fn for_pose(label: String, study: Option<&J>, index: usize) -> Self {
        let Some(r) = study else {
            return Self {
                label,
                ..Default::default()
            };
        };
        let p = &r["poses"][index];
        let a = &r["analysis"];
        let family = &a["rows"][index]["family"];
        let support = list(&a["families"])
            .iter()
            .find(|f| f["id"] == *family)
            .map(|f| &f["support"]);
        Self {
            label,
            identity: r["review"]["ligandPDBQTSHA256"]
                .as_str()
                .filter(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
                .map(|s| format!("pdbqt/{s}"))
                .unwrap_or_default(),
            roles: r["review"]["ligandRoles"].clone(),
            donors: p["donorH"].clone(),
            origin: json!({"output":r["outputSHA256"],"archive":r["archiveSHA256"],"index":index,
                "pose":p["id"],"family":family,"support":support,"completed":a["completed"],
                "planned":a["planned"],"cutoff":a["cutoff"],"ligand":r["ligandSHA256"]}),
        }
    }
    pub fn builtin(label: String, system: usize, edit: usize) -> Self {
        let identity = match system {
            0 => format!("builtin/8p0t/cp/{edit}"),
            1 => "builtin/8p0t/cfz".into(),
            2 => "builtin/1iep/imatinib".into(),
            3 => "builtin/8p0t/ref".into(),
            _ => String::new(),
        };
        Self {
            label,
            identity,
            roles: if system==2 {
                static GRAPH:std::sync::OnceLock<J>=std::sync::OnceLock::new();
                GRAPH.get_or_init(||serde_json::from_str(include_str!("../../../chemflow/imatinib-graph.json")).unwrap())["roles"].clone()
            } else { J::Null },
            ..Default::default()
        }
    }
    fn summary(&self) -> String {
        if self.origin["support"].is_number() {
            format!(
                "{} · family in {}/{} completed · {} planned",
                self.label,
                self.origin["support"],
                self.origin["completed"],
                self.origin["planned"]
            )
        } else {
            self.label.clone()
        }
    }
}

#[derive(Clone, serde::Serialize)]
struct Pair {
    protein_atoms: String,
    ligand_atoms: Vec<usize>,
    protein: Vec3,
    ligand: Vec3,
    distance: f32,
    angle: Option<f32>,
    ligand_element: String,
    hydrogen_bond: Option<geometry::Geometry>,
    screen: screens::Screen,
}
#[derive(Clone, Default, serde::Serialize)]
struct Row {
    residue: String,
    kind: &'static str,
    change: &'static str,
    shared_pairs: Option<usize>,
    a: Vec<Pair>,
    b: Vec<Pair>,
}
type Rows = BTreeMap<(usize, &'static str), Row>;
const POLAR: &str = "Polar pair";
pub const ROSE: Vec3 = Vec3::new(0.94, 0.28, 0.56);
pub const CYAN: Vec3 = Vec3::new(0.025, 0.78, 0.92);
const ION: &str = "Ionic candidate";
const PI: &str = "Aromatic planes";
const EXTRA: &str = "Water / ion";
const SHORT: &str = "Short pair";

fn plane(points: &[Vec3]) -> Option<(Vec3, Vec3)> {
    if points.len() < 3 {
        return None;
    }
    let center = points.iter().copied().sum::<Vec3>() / points.len() as f32;
    let normal = (points[0] - center)
        .cross(points[1] - center)
        .try_normalize()?;
    points
        .iter()
        .all(|p| (*p - center).dot(normal).abs() <= 0.3)
        .then_some((center, normal))
}

fn ring(r: &Residue) -> Option<(&'static [&'static str], Vec3, Vec3)> {
    let atoms: &'static [&str] = match residue_name(r) {
        "PHE" | "TYR" => &["CG", "CD1", "CE1", "CZ", "CE2", "CD2"],
        "HIS" => &["CG", "ND1", "CE1", "NE2", "CD2"],
        "TRP" => &["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"],
        _ => return None,
    };
    let pts: Option<Vec<_>> = atoms
        .iter()
        .map(|n| r.atoms.iter().find(|a| a.name == *n).map(|a| a.xyz))
        .collect();
    let (c, n) = plane(&pts?)?;
    Some((atoms, c, n))
}
pub(super) fn residue_name(r: &Residue) -> &str {
    r.id.split_whitespace().rev().nth(1).unwrap_or("")
}

fn pair_key(p: &Pair) -> (&str, Vec<usize>) {
    let mut atoms = p.ligand_atoms.clone();
    atoms.sort_unstable();
    (p.protein_atoms.as_str(), atoms)
}

// Preserve all distances for display. Identity is independent of nearest-first order.
fn classify(row: &mut Row, comparable: bool, same_roles: bool) {
    let a: BTreeSet<_> = row.a.iter().map(pair_key).collect();
    let b: BTreeSet<_> = row.b.iter().map(pair_key).collect();
    row.shared_pairs = comparable.then(|| a.intersection(&b).count());
    row.change = if !same_roles && !matches!(row.kind, SHORT | EXTRA) {
        "Unassessed"
    } else if a.is_empty() {
        "Gained"
    } else if b.is_empty() {
        "Lost"
    } else if !comparable {
        "Unassessed"
    } else if a == b {
        "Conserved"
    } else {
        "Shifted"
    };
}

fn collect(c: &Catalog, m: &Molecule, e: &Evidence, first: bool, rows: &mut Rows) -> bool {
    let mut count = 0;
    let nonpolar = screens::nonpolar_carbons(m, e);
    let relevant = neighborhood(m, 4.);
    let lig_rings: Vec<_> = list(&e.roles["rings"])
        .iter()
        .filter_map(|entry| {
            if !matches!(list(entry).len(), 5 | 6) {
                return None;
            }
            let ids: Vec<_> = list(entry)
                .iter()
                .map(|i| i.as_u64().unwrap_or(u64::MAX) as usize)
                .collect();
            let pts: Option<Vec<_>> = ids.iter().map(|i| m.xyz.get(*i).copied()).collect();
            let (center, n) = plane(&pts?)?;
            Some((ids, center, n))
        })
        .collect();
    for (row, r) in c.rows.iter().enumerate() {
        let res = residue_name(r);
        let mut add = |kind: &'static str, pair: Pair| {
            let dest = rows.entry((row, kind)).or_insert_with(|| Row {
                kind,
                residue: r.id.clone(),
                ..Default::default()
            });
            if first {
                dest.a.push(pair)
            } else {
                dest.b.push(pair)
            }
            count += 1;
            count <= 12000
        };
        for a in &r.atoms {
            if !relevant(a.xyz) {
                continue;
            }
            for (j, (&l, element)) in m.xyz.iter().zip(&m.symbols).enumerate() {
                if a.xyz.distance_squared(l) > 16.
                    || matches!(element.as_str(), "HD" | "HS" | "H" | "D")
                {
                    continue;
                }
                let distance = a.xyz.distance(l);
                let name = a.name.as_str();
                let charge = e.roles["charges"][j].as_i64().unwrap_or(0);
                let negative =
                    matches!((res, name), ("ASP", "OD1" | "OD2") | ("GLU", "OE1" | "OE2"));
                let positive = matches!((res, name), ("LYS", "NZ") | ("ARG", "NH1" | "NH2" | "NE"));
                let kind = if r.extra {
                    EXTRA
                } else if distance < 2. {
                    SHORT
                } else if (negative && charge > 0) || (positive && charge < 0) {
                    ION
                } else {
                    pair_type(name, element, distance, false)
                };
                let hydrogen_bond = if matches!(kind, POLAR | ION) {
                    geometry::evaluate(c, row, a, m, e, j)
                } else {
                    None
                };
                if !add(
                    kind,
                    Pair {
                        protein_atoms: a.name.clone(),
                        ligand_atoms: vec![j + 1],
                        protein: a.xyz,
                        ligand: l,
                        distance,
                        angle: None,
                        ligand_element: element.clone(),
                        screen: screens::atom(
                            kind,
                            res,
                            name,
                            element,
                            distance,
                            nonpolar[j],
                            hydrogen_bond.as_ref(),
                        ),
                        hydrogen_bond,
                    },
                ) {
                    return false;
                }
            }
        }
        if !r.extra {
            for a in &r.atoms {
                if matches!((res,a.name.as_str()),("LYS","NZ")|("ARG","NH1"|"NH2"|"NE")) {
                    for (ids,pt,n) in &lig_rings {
                        if let Some(p)=cation(a.xyz,*pt,*n,a.name.clone(),ids.iter().map(|i|i+1).collect(),true) {
                            if !add(screens::LABELS[7],p){return false;}
                        }
                    }
                }
            }
            if let Some((names,center,n))=ring(r){
                for (j,l) in m.xyz.iter().enumerate(){
                    if e.roles["charges"][j].as_i64().unwrap_or(0)>0 {
                        if let Some(mut p)=cation(*l,center,n,names.join(" "),vec![j+1],false){
                            p.ligand_element=m.symbols[j].clone();
                            if !add(screens::LABELS[7],p){return false;}
                        }
                    }
                }
            }
        }
        if !lig_rings.is_empty() {
            if let Some((names, center, n)) = ring(r) {
                for (ids, pt, n2) in &lig_rings {
                    let distance = center.distance(*pt);
                    let angle = n.dot(*n2).abs().min(1.).acos().to_degrees();
                    if distance <= 5.5
                        && !add(
                            PI,
                            Pair {
                                protein_atoms: names.join(" "),
                                ligand_atoms: ids.iter().map(|i| i + 1).collect(),
                                protein: center,
                                ligand: *pt,
                                distance,
                                ligand_element: "Ring".into(),
                                hydrogen_bond: None,
                                angle: Some(angle),
                                screen: screens::rings(center - *pt, n, *n2, angle),
                            },
                        )
                    {
                        return false;
                    }
                }
            }
        }
    }
    true
}

fn cation(charge:Vec3,center:Vec3,n:Vec3,protein_atoms:String,ligand_atoms:Vec<usize>,protein_charge:bool)->Option<Pair>{
    let delta=charge-center;
    let (distance,z)=(delta.length(),delta.dot(n));
    let offset=(delta-z*n).length();
    if distance>6. || z.abs()<2.5 || offset>2. {return None;}
    let (protein,ligand)=if protein_charge {(charge,center)}else{(center,charge)};
    Some(Pair{protein_atoms,ligand_atoms,protein,ligand,distance,
        ligand_element:"Ring".into(),hydrogen_bond:None,angle:None,
        screen:screens::Screen{label:screens::LABELS[7],offset:Some(offset),..Default::default()}})
}

fn build(
    c: &Catalog,
    ma: &Molecule,
    a: &Evidence,
    mb: &Molecule,
    b: &Evidence,
) -> Option<Vec<Row>> {
    let mut data = Rows::new();
    if !collect(c, ma, a, true, &mut data) || !collect(c, mb, b, false, &mut data) {
        return None;
    }
    let mut rows: Vec<_> = data.into_values().collect();
    let comparable = !a.identity.is_empty()
        && a.identity == b.identity
        && ma.symbols == mb.symbols
        && ma.bonds == mb.bonds;
    let same_roles = a.roles.is_object() == b.roles.is_object();
    for r in &mut rows {
        for group in [&mut r.a, &mut r.b] {
            group.sort_by(|x, y| x.distance.total_cmp(&y.distance));
        }
        classify(r, comparable, same_roles);
    }
    rows.sort_by(|x, y| {
        let closest = |r: &Row| {
            r.a.iter()
                .chain(r.b.iter())
                .map(|p| p.distance)
                .fold(f32::INFINITY, f32::min)
        };
        closest(x).total_cmp(&closest(y))
    });
    Some(rows)
}

const RULES:&str="Each row compares all atom pairs for one residue and class. Conserved means identical pairs. Shifted includes partial changes. Gained and Lost refer to B. Unassessed means atom correspondence or chemistry is insufficient. Distances show the nearest pair on each side.";
const GEOMETRY:&str="Heavy pairs ≤4 Å. Mixed C···N/O marks proximity only. Cation–π uses a positive site within 6 Å of a ring center, height ≥2.5 Å and lateral offset ≤2 Å. Short <2 Å. Polar N/O ≤3.5 Å. H geometry passes at D–A ≤3.5 Å, H···A ≤2.5 Å and D–H···A ≥120°. Modeled H uses a planar amide bisector at 1.01 Å. Ionic candidates assume conventional Asp/Glu and Lys/Arg charges. Ring centers ≤5.5 Å. Parallel candidates require ≤30°, offset ≤2 Å and separation ≥3 Å. Hydrophobic candidates use nonpolar C pairs ≤4 Å. Clash risk is a heavy-atom radius overlap >0.4 Å with polar exceptions. See docs/pocket-tools.md. Geometry alone cannot prove a bond.";
fn has_geometry(row: &Row) -> bool {
    row.a
        .iter()
        .chain(&row.b)
        .any(|p| p.hydrogen_bond.is_some())
}
fn matches_filter(r: &Row, filter: usize) -> bool {
    match filter {
        1 => r.kind != EXTRA && matches!(r.change, "Gained" | "Lost" | "Shifted"),
        2 => r.kind == SHORT,
        3 => r.kind == EXTRA,
        4 => has_geometry(r),
        5 => r.kind != EXTRA && r.change == "Shifted",
        _ => r.kind != EXTRA,
    }
}
#[derive(Default)]
pub struct Panel {
    pub open: bool,
    pub slot: usize,
    key: String,
    rows: Vec<Row>,
    selected: Option<usize>,
    filter: usize,
    screened: Option<Vec<Row>>,
    hide_lines: bool,
    group: bool,
    residue: Option<String>,
    pair_slot: [usize; 2],
    all_pairs: bool,
    hide_atom_names: bool,
    pub a: Evidence,
    pub b: Evidence,
    error: bool,
    pub revision: u64,
    frame: String,
}
impl Panel {
    fn set_filter(&mut self, filter: usize) {
        self.filter = filter;
        self.screened = screens::filter(&self.rows, filter);
        self.residue = None;
        self.selected = None;
        self.pair_slot = [0; 2];
        self.all_pairs = false;
        self.revision += 1;
    }
    pub(crate) fn check_selection(&mut self) {
        assert!(!self.rows.is_empty());
        self.set_filter(4);
        let rows = self.screened.as_ref().unwrap();
        self.selected = rows
            .iter()
            .position(|r| r.residue == "A ASP 381" && r.kind == POLAR);
        let selected = &rows[self.selected.expect("Missing ASP 381")];
        assert_eq!(selected.change, "Shifted");
        assert!(selected.a[0].hydrogen_bond.is_some() && selected.b[0].hydrogen_bond.is_some());
        self.revision += 1;
    }
    pub fn selected_residue(&self) -> Option<&str> {
        self.selected
            .and_then(|i| self.screened.as_ref().unwrap_or(&self.rows).get(i))
            .map(|r| r.residue.as_str())
    }
    pub fn active(&self) -> bool {
        self.open && !self.error && !self.key.is_empty()
    }
    pub fn clear(&mut self) {
        if !self.key.is_empty() {
            self.key.clear();
            self.rows.clear();
            self.screened = None;
            self.residue = None;
            self.selected = None;
            self.revision += 1;
        }
    }
    pub fn update(
        &mut self,
        key: String,
        c: &Catalog,
        ma: &Molecule,
        a: &Evidence,
        mb: &Molecule,
        b: Evidence,
    ) {
        if self.key == key {
            return;
        }
        self.key = key;
        self.pair_slot = [0; 2];
        self.all_pairs = false;
        self.frame = c.hash.clone();
        self.selected = None;
        self.a = a.clone();
        self.b = b;
        let result = build(c, ma, a, mb, &self.b);
        self.error = result.is_none();
        self.rows = result.unwrap_or_default();
        self.set_filter(self.filter);
    }
    fn shown<'a>(&self, pairs: &'a [Pair], side: usize) -> &'a [Pair] {
        if self.all_pairs && pairs.len() <= 64 {
            return pairs;
        }
        pairs
            .get(self.pair_slot[side])
            .map(std::slice::from_ref)
            .unwrap_or(&[])
    }
    pub fn paint_atom_labels(
        &self,
        ui: &Ui,
        rect: Rect,
        cam: &render::Camera,
        origin: Vec3,
        radius: f32,
        ligands: [&Molecule; 2],
        reserved:&mut Vec<Rect>,
    ) {
        if self.hide_lines
            || self.hide_atom_names
            || !self.active()
            || !rect.is_positive()
            || radius <= 0.
        {
            return;
        }
        let Some(row) = self
            .selected
            .and_then(|i| self.screened.as_ref().unwrap_or(&self.rows).get(i))
        else {
            return;
        };
        let dark = ui.visuals().dark_mode;
        let fg = ui.visuals().text_color();
        let bg = if dark {
            Color32::from_gray(30)
        } else {
            Color32::from_gray(250)
        };
        let paint = ui.painter().with_clip_rect(rect);
        let scale = cam.zoom * rect.width().min(rect.height()) / (2. * radius);
        let project = |xyz| {
            let v: Vec3 = cam.rot * (xyz - origin);
            rect.center() + cam.pan + vec2(v.x, -v.y) * scale
        };
        // Reserve both ligands and the highlighted endpoints before placing any labels.
        let mut used = ligands
            .iter()
            .flat_map(|m| m.xyz.iter())
            .copied()
            .chain(
                [&row.a, &row.b]
                    .into_iter()
                    .enumerate()
                    .filter_map(|(side, pairs)| pairs.get(self.pair_slot[side]).map(|p| p.protein)),
            )
            .map(|xyz| Rect::from_center_size(project(xyz), vec2(1., 1.) * (0.6 * scale + 7.)))
            .collect::<Vec<_>>();
        let mut labeled = BTreeSet::new();
        for (side, pairs, ink) in [
            (0, &row.a, Color32::from_rgb(213, 65, 118)),
            (1, &row.b, Color32::from_rgb(6, 156, 196)),
        ] {
            let Some(p) = pairs.get(self.pair_slot[side]) else {
                continue;
            };
            let tag = if side == 0 { "A" } else { "B" };
            let atom = if row.kind == PI {
                "ring".into()
            } else {
                format!("{}{}", mesh::symbol(&p.ligand_element), p.ligand_atoms[0])
            };
            let mut ends = vec![(p.ligand, format!("{tag} · {atom}"), ink)];
            if labeled.insert(&p.protein_atoms) {
                let name = if row.kind == PI {
                    "ring"
                } else {
                    &p.protein_atoms
                };
                ends.push((
                    p.protein,
                    format!("{} · {name}", row.residue),
                    Color32::from_gray(150),
                ));
            }
            for (xyz, text, stroke) in ends {
                let point = project(xyz);
                if !rect.contains(point) {
                    continue;
                }
                let t = paint.layout_no_wrap(text, egui::FontId::proportional(12.), fg);
                if let Some(r) = place_label(rect, &used, point, t.size() + vec2(14., 8.)) {
                    let tip = r.clamp(point);
                    let gap = (0.27 * scale).min(point.distance(tip) * 0.8);
                    paint.line_segment(
                        [point + (tip - point).normalized() * gap, tip],
                        egui::Stroke::new(1_f32, stroke),
                    );
                    paint.rect_filled(r, 6., bg);
                    paint.rect_stroke(
                        r,
                        6.,
                        egui::Stroke::new(if appearance::high_contrast(){2_f32}else{1_f32}, stroke),
                        egui::StrokeKind::Inside,
                    );
                    paint.galley(r.min + vec2(7., 4.), t, fg);
                    used.push(r.expand(3.));
                    reserved.push(r.expand(4.));
                }
            }
        }
    }
    pub fn paint(&self, mesh: &mut mesh::Mesh) {
        if !self.open || self.hide_lines {
            return;
        }
        let Some(row) = self
            .selected
            .and_then(|i| self.screened.as_ref().unwrap_or(&self.rows).get(i))
        else {
            return;
        };
        for (side, pairs, color) in [(0, &row.a, ROSE), (1, &row.b, CYAN)] {
            for p in self.shown(pairs, side) {
                if row.kind == PI {
                    mesh.sphere(p.protein, 0.12, Vec3::splat(0.6));
                    mesh.sphere(p.ligand, 0.12, color);
                } else {
                    let protein = if row.kind == EXTRA {
                        p.protein_atoms.as_str()
                    } else {
                        p.protein_atoms.get(..1).unwrap_or("")
                    };
                    mesh.sphere(p.protein, 0.225, mesh::atom_color(protein));
                    mesh.sphere(p.ligand, 0.28, mesh::atom_color(&p.ligand_element));
                }
                let (start, end) = if let Some(h) = &p.hydrogen_bond {
                    let (d, a) = if h.direction.starts_with("Ligand") {
                        (p.ligand, p.protein)
                    } else {
                        (p.protein, p.ligand)
                    };
                    mesh.cylinder(d, h.hydrogen, 0.065, color);
                    mesh.sphere(h.hydrogen, 0.115, Vec3::splat(0.95));
                    (h.hydrogen, a)
                } else {
                    (p.protein, p.ligand)
                };
                let n = (start.distance(end) * 2.0).ceil().clamp(1., 15.);
                for i in 0..n as usize {
                    mesh.cylinder(
                        start.lerp(end, i as f32 / n),
                        start.lerp(end, (i as f32 + 0.52) / n),
                        0.058,
                        color,
                    );
                }
            }
        }
    }
    fn export(&self) -> J {
        let id = |e: &Evidence| json!({"label":e.label,"atomIdentity":e.identity,"origin":e.origin,"chemicalRoles":e.roles,"donorHydrogens":e.donors});
        json!({"schema":"oxiranyl-contact-difference/2","screenVersion":2,"exportedBy":crate::provenance::record(),"frame":self.frame,"rules":RULES,"geometryRules":GEOMETRY,
            "interpretation":"All pairs in the receptor frame, grouped by residue and contact class. Nearby pairs may be correlated. Counts are not bond counts or energies. Distances in angstroms. Angles in degrees. Ligand slots from 1.",
            "A":id(&self.a),"B":id(&self.b),"rows":self.rows})
    }
    pub fn show(&mut self, ui: &mut Ui, status: &mut String) {
        if self.key.is_empty() {
            small(
                ui,
                "Pin a ligand in Overlays. Choose a compatible pose in the same pocket.",
            );
            return;
        }
        if self.error {
            ui.label("Pair limit exceeded. Comparison withheld.");
            return;
        }
        ui.label(format!("A · Rose bonds   {}", self.a.summary()));
        ui.label(format!("B · Cyan bonds   {}", self.b.summary()));
        if self.a.label == self.b.label && self.a.origin == self.b.origin {
            small(ui, "Choose a different pose below to update B.");
        }
        let total = |state: &str| {
            self.rows
                .iter()
                .filter(|r| r.kind != EXTRA && r.change == state)
                .count()
        };
        small(
            ui,
            &format!(
                "{} conserved   ·   {} shifted   ·   {} gained   ·   {} lost",
                total("Conserved"),
                total("Shifted"),
                total("Gained"),
                total("Lost")
            ),
        );
        if total("Unassessed") > 0 {
            small(
                ui,
                &format!(
                    "{} unassessed · atom mapping or chemistry differs",
                    total("Unassessed")
                ),
            );
        }
        if !self.a.roles.is_object() || !self.b.roles.is_object() {
            small(ui, "Limited chemistry · ionic and ring changes unassessed.");
        }
        for (row, titles) in [
            ["Protein", "Changes"],
            ["Short pairs", "Water / ion"],
            ["H geometry", "Shifted"],
        ]
        .iter()
        .enumerate()
        {
            ui.horizontal(|ui| {
                let width = (ui.available_width() - ui.spacing().item_spacing.x) / 2.;
                for (col, title) in titles.iter().enumerate() {
                    let i = row * 2 + col;
                    if ui
                        .add_sized(
                            [width, 29.],
                            egui::Button::new(*title)
                                .selected(self.filter == i)
                                .stroke(egui::Stroke::NONE)
                                .corner_radius(appearance::CONTROL_RADIUS),
                        )
                        .clicked()
                    {
                        self.set_filter(i);
                    }
                }
            });
        }
        if self.filter == 3 {
            small(ui,"Deposited sites · may be excluded from docking. These are proximity measurements only.");
        }
        ui.collapsing("How are contacts classified?",|ui| {
            small(ui,GEOMETRY);
            small(ui,"Several lines to one residue can describe the same interaction. Count residues separately from atom pairs. Mixed contacts alone cannot identify C–H···O geometry.");
        });
        let mut selected_filter = self.filter;
        let title = self
            .filter
            .checked_sub(6)
            .and_then(|i| screens::LABELS.get(i))
            .copied()
            .unwrap_or("Interaction filters");
        appearance::dropdown(
            ui,
            "interaction filter",
            ui.available_width(),
            title,
            |ui| {
                ui.selectable_value(&mut selected_filter, 0, "All protein pairs");
                for (i, name) in screens::LABELS.iter().enumerate() {
                    ui.selectable_value(&mut selected_filter, 6 + i, *name);
                }
            },
        );
        if selected_filter != self.filter {
            self.set_filter(selected_filter);
        }
        ui.horizontal_wrapped(|ui| {
            let mut visible = !self.hide_lines;
            if ui.checkbox(&mut visible, "Show lines").changed() {
                self.hide_lines = !visible;
                self.revision += 1;
            }
            if ui.checkbox(&mut self.group, "By residue").changed() {
                self.residue = None;
                self.selected = None;
                self.revision += 1;
            }
        });
        let rows = self.screened.as_ref().unwrap_or(&self.rows);
        if self.screened.is_some() {
            small(
                ui,
                "Filtered pairs · change labels refer to the complete class.",
            );
        }
        if self.group {
            let mut summary = BTreeMap::<&str, [usize; 2]>::new();
            for r in rows.iter().filter(|r| matches_filter(r, self.filter)) {
                let counts = summary.entry(&r.residue).or_default();
                counts[0] += r.a.len();
                counts[1] += r.b.len();
            }
            let title = self
                .residue
                .clone()
                .unwrap_or_else(|| format!("{} residues · pair counts", summary.len()));
            appearance::dropdown(ui, "by residue", ui.available_width(), title, |ui| {
                if ui
                    .selectable_label(self.residue.is_none(), "All residues")
                    .clicked()
                {
                    self.residue = None;
                    self.selected = None;
                    self.revision += 1;
                }
                for (name, [a, b]) in summary {
                    if ui
                        .selectable_label(
                            self.residue.as_deref() == Some(name),
                            format!("{name} · A {a} / B {b}"),
                        )
                        .clicked()
                    {
                        self.residue = Some(name.to_owned());
                        self.selected = None;
                        self.revision += 1;
                    }
                }
            });
        }
        self.pair_list(ui,status);
    }

    fn pair_list(&mut self,ui:&mut Ui,status:&mut String) {
        let rows=self.screened.as_ref().unwrap_or(&self.rows);
        let ids: Vec<_> = rows
            .iter()
            .enumerate()
            .filter(|(_, r)| {
                matches_filter(r, self.filter)
                    && self.residue.as_ref().is_none_or(|id| id == &r.residue)
            })
            .map(|(i, _)| i)
            .collect();
        if ids.is_empty() {
            small(
                ui,
                if self.filter == 4 {
                    "No supported H positions for these pairs."
                } else {
                    "No matching contacts."
                },
            );
        }
        if let Some(row) = self
            .selected
            .and_then(|i| self.screened.as_ref().unwrap_or(&self.rows).get(i))
        {
            ui.strong(format!("{} · {} · {}", row.residue, row.kind, row.change));
            if let Some(n) = row
                .shared_pairs
                .filter(|_| row.a.len() > 1 || row.b.len() > 1)
            {
                small(
                    ui,
                    &format!(
                        "{} shared pairs · {} in A · {} in B",
                        n,
                        row.a.len(),
                        row.b.len()
                    ),
                );
            }
            if matches!(row.kind, "Close contact" | "Carbon contact") {
                small(ui,"Nearby atoms can belong to one packing contact. Pair counts do not measure bond count or strength.");
            }
            if row.a.len().max(row.b.len()) > 1 {
                if row.a.len().max(row.b.len()) <= 64
                    && ui.checkbox(&mut self.all_pairs, "Draw all pairs").changed()
                {
                    self.revision += 1;
                }
                small(ui, "Closest first · arrows inspect each pair");
            }
            for (side, pairs) in [&row.a, &row.b].iter().enumerate() {
                let tag = if side == 0 { "A" } else { "B" };
                let Some(p) = pairs.get(self.pair_slot[side]) else {
                    small(ui, &format!("{tag} · no pair recorded"));
                    continue;
                };
                let ids = p
                    .ligand_atoms
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let plane = p.angle.map(|x| format!(" · {x:.1}°")).unwrap_or_default();
                if pairs.len() > 1 {
                    ui.push_id(("inspect", side), |ui| {
                        ui.horizontal(|ui| {
                            let slot = &mut self.pair_slot[side];
                            if ui
                                .add_enabled(*slot > 0, egui::Button::new("‹"))
                                .on_hover_text("Previous atom pair")
                                .clicked()
                            {
                                *slot -= 1;
                                self.revision += 1;
                            }
                            ui.label(format!("{tag} · pair {} of {}", *slot + 1, pairs.len()));
                            if ui
                                .add_enabled(*slot + 1 < pairs.len(), egui::Button::new("›"))
                                .on_hover_text("Next atom pair")
                                .clicked()
                            {
                                *slot += 1;
                                self.revision += 1;
                            }
                        })
                    });
                }
                ui.label(format!(
                    "{tag}   {} ↔ {}{}   {:.2} Å{plane}",
                    p.protein_atoms,
                    mesh::symbol(&p.ligand_element),
                    ids,
                    p.distance
                ));
                let label = p.screen.label;
                if let Some(offset) = p.screen.offset {
                    small(ui, &format!("{label} · lateral offset {offset:.2} Å"));
                } else if label == "Clash risk" {
                    small(
                        ui,
                        &format!("Clash risk · {:.2} Å overlap", p.screen.overlap.unwrap()),
                    );
                } else if label == "H-bond candidate" {
                    small(ui, label);
                } else if !matches!(label, "Proximity" | "Deposited site") {
                    small(ui, &format!("{label} · geometric candidate"));
                }
                if let Some(h) = &p.hydrogen_bond {
                    small(ui, &format!("{} · {}", h.direction, h.source));
                    small(
                        ui,
                        &format!(
                            "H···A {:.2} Å  ·  {:.1}°  ·  {}",
                            h.h_acceptor,
                            h.dha_degrees,
                            if h.passes {
                                "Meets limits"
                            } else {
                                "Outside limits"
                            }
                        ),
                    );
                } else if matches!(row.kind, POLAR | ION) {
                    small(ui, "H geometry unassessed");
                }
            }
            let mut labels = !self.hide_atom_names;
            if ui
                .checkbox(&mut labels, "Contact atom labels")
                .changed()
            {
                self.hide_atom_names = !labels;
            }
        }
        let distance = |v: &[Pair]| {
            v.first()
                .map(|p| format!("{:.2}", p.distance))
                .unwrap_or_else(|| "—".into())
        };
        egui::ScrollArea::vertical()
            .id_salt(("pairs", self.filter))
            .max_height(201. + 3. * ui.spacing().item_spacing.y)
            .show_rows(ui, 50., ids.len(), |ui, range| {
                for i in range {
                    let k = ids[i];
                    let row = &rows[k];
                    let (rect, response) = ui.allocate_exact_size(
                        egui::vec2(ui.available_width(), 50.),
                        egui::Sense::click(),
                    );
                    let paint = ui.painter_at(rect);
                    let dark = ui.visuals().dark_mode;
                    let alpha = if self.selected == Some(k) {
                        32
                    } else if response.hovered() {
                        21
                    } else {
                        11
                    };
                    let fill = if dark {
                        Color32::from_white_alpha(alpha)
                    } else {
                        Color32::from_black_alpha(alpha)
                    };
                    paint.rect_filled(rect, 8., fill);
                    let h = rect.height() * 0.21;
                    let left = rect.left() + 9.;
                    let right = rect.right() - 9.;
                    let fg = ui.visuals().text_color();
                    let muted = appearance::muted(dark);
                    let bot = rect.center().y + h;
                    let top = rect.center().y - h;
                    let small = egui::FontId::proportional(12.);
                    let put = |x, y, alignment, text: &str, font, color| {
                        paint.text(egui::pos2(x, y), alignment, text, font, color)
                    };
                    let tag = put(
                        right,
                        top,
                        egui::Align2::RIGHT_CENTER,
                        row.change,
                        small.clone(),
                        fg,
                    );
                    let limits =
                        egui::Rect::from_min_max(rect.min, egui::pos2(tag.left() - 5., rect.max.y));
                    paint
                        .with_clip_rect(paint.clip_rect().intersect(limits))
                        .text(
                            egui::pos2(left, top),
                            egui::Align2::LEFT_CENTER,
                            &row.residue,
                            egui::FontId::proportional(14.),
                            fg,
                        );
                    put(
                        left,
                        bot,
                        egui::Align2::LEFT_CENTER,
                        row.kind,
                        small.clone(),
                        muted,
                    );
                    put(
                        right,
                        bot,
                        egui::Align2::RIGHT_CENTER,
                        &format!("A {}   B {} Å", distance(&row.a), distance(&row.b)),
                        small,
                        muted,
                    );
                    if response
                        .on_hover_text(format!(
                            "{} · {} · {} / {} pairs",
                            row.residue,
                            row.kind,
                            row.a.len(),
                            row.b.len()
                        ))
                        .clicked()
                    {
                        self.pair_slot = [0; 2];
                        self.all_pairs = false;
                        self.selected = if self.selected == Some(k) {
                            None
                        } else {
                            Some(k)
                        };
                        self.revision += 1;
                    }
                }
            });
        ui.collapsing("How to read contacts",|ui|{
            small(ui,"Atom spheres show elements. Carbon is gray, nitrogen blue, oxygen red and sulfur yellow. Dashes connect measured positions. Nearby pairs may share atoms and are not independent bonds.");
            small(ui,RULES);
            small(ui,GEOMETRY);
            small(ui,"Atom numbers start at 1. Water and ion sites may be display-only. A dash shows a measured pair.");
        });
        if ui.button("Export contacts…").clicked() {
            *status = save(
                "contact-comparison.json",
                &serde_json::to_vec_pretty(&self.export()).unwrap(),
            );
        }
        ui.separator();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn catalog() -> Catalog {
        Catalog {
            hash: "test".into(),
            rows: vec![Residue {
                id: "A ASP 4".into(),
                extra: false,
                atoms: vec![
                    Atom {
                        name: "OD1".into(),
                        xyz: Vec3::ZERO,
                    },
                    Atom {
                        name: "OD2".into(),
                        xyz: Vec3::Y,
                    },
                ],
            }],
        }
    }
    #[test]
    fn second_atom_direction_and_missing_metadata() {
        let c = catalog();
        let m = Molecule {
            xyz: vec![Vec3::X * 3.],
            symbols: vec!["N".into()],
            ..Default::default()
        };
        let rich = Evidence {
            roles: json!({"charges":[0]}),
            donors: json!([[0, [2., 0., 0.]]]),
            ..Default::default()
        };
        let rows = build(&c, &m, &rich, &m, &Evidence::default()).unwrap();
        assert_eq!(rows[0].change, "Unassessed");
        let h = rows[0].a[0].hydrogen_bond.as_ref().unwrap();
        assert!(h.passes && h.dha_degrees > 179.);
        assert_eq!(rows[0].b.len(), 2);
        assert!(rows[0].b[0].hydrogen_bond.is_none());
        let mut panel = Panel::default();
        panel.update("fixture".into(), &c, &m, &rich, &m, Evidence::default());
        let original = panel.export();
        panel.set_filter(6);
        let visible = &panel.screened.as_ref().unwrap()[0];
        assert_eq!(visible.a[0].screen.label, "H-bond candidate");
        assert!(visible.b.is_empty());
        assert_eq!(visible.change, "Unassessed");
        panel.set_filter(10);
        assert!(panel.screened.as_ref().unwrap().is_empty());
        panel.group = true;
        panel.hide_lines = true;
        assert_eq!(panel.export(), original);
    }
    #[test]
    fn comparison_keeps_all_pairs_and_uses_the_original_frame() {
        let m = Molecule {
            xyz: vec![Vec3::X * 3.],
            symbols: vec!["N".into()],
            ..Default::default()
        };
        let mut b = m.clone();
        b.xyz[0] += 3. * Vec3::X;
        let mut p = Panel::default();
        let e = Evidence::default();
        p.update("key".into(), &catalog(), &m, &e, &b, e.clone());
        let report = p.export();
        assert_eq!(report["rows"][0]["change"], "Lost");
        assert_eq!(list(&report["rows"][0]["a"]).len(), 2);
        assert_eq!(report["rows"][0]["a"][0]["distance"], 3.);
        assert_eq!(b.xyz[0], 6. * Vec3::X);
        p.selected = Some(0);
        let closest = p.shown(&p.rows[0].a, 0);
        assert_eq!(closest.len(), 1);
        assert_eq!(closest[0].distance, 3.);
        assert!(p.shown(&p.rows[0].b, 1).is_empty());
        p.pair_slot[0] = 1;
        assert_eq!(
            p.shown(&p.rows[0].a, 0)[0].distance,
            p.rows[0].a[1].distance
        );
        p.all_pairs = true;
        assert_eq!(p.shown(&p.rows[0].a, 0).len(), 2);
        assert_eq!(p.export(), report);
        p.clear();
        assert!(p.rows.is_empty());
    }
    #[test]
    fn classifications_cover_pair_sets_order_and_correspondence() {
        let c = catalog();
        let e = Evidence {
            identity: "fixture".into(),
            ..Default::default()
        };
        let m = |x, y| Molecule {
            xyz: vec![Vec3::new(x, y, 0.)],
            symbols: vec!["N".into()],
            ..Default::default()
        };
        let active = m(3., 0.);
        let flipped = m(3., 1.);
        let partial = m(3.46, 0.);
        let absent = m(9., 1.);
        let rows = |a: &Molecule, b: &Molecule| build(&c, a, &e, b, &e).unwrap();
        let kept = rows(&active, &flipped);
        assert_ne!(kept[0].a[0].protein_atoms, kept[0].b[0].protein_atoms);
        assert_eq!(kept[0].change, "Conserved");
        assert_eq!(kept[0].shared_pairs, Some(2));
        let shifted = rows(&active, &partial);
        let r = shifted.iter().find(|r| r.kind == POLAR).unwrap();
        assert_eq!(r.change, "Shifted");
        assert_eq!(r.shared_pairs, Some(1));
        assert!(matches_filter(r, 1) && matches_filter(r, 5));
        assert_eq!(rows(&absent, &active)[0].change, "Gained");
        assert_eq!(rows(&active, &absent)[0].change, "Lost");
        let other = Evidence {
            identity: "distinct ligand".into(),
            ..e.clone()
        };
        let unknown = build(&c, &active, &e, &active, &other).unwrap();
        assert_eq!(unknown[0].change, "Unassessed");
        assert_eq!(unknown[0].shared_pairs, None);
        let mut mismatched = active.clone();
        mismatched.symbols[0] = "O".into();
        assert_eq!(rows(&active, &mismatched)[0].change, "Unassessed");
    }
    #[test]
    fn saved_imatinib_contact_export_and_controls() {
        let d = Data::new();
        let catalog = &d.catalogs[1];
        let v = &d.abl["results"];
        let pose = |i: usize| Molecule::from(v, &v["runs"][0]["poses"][i]["xyz"]);
        let a = pose(0);
        let b = pose(1);
        let before = b.xyz.clone();
        let ev = |n| Evidence::builtin(format!("pose {n}"), 2, 0);
        let mut panel = Panel {
            open: true,
            ..Default::default()
        };
        panel.update("1iep".into(), catalog, &a, &ev(1), &b, ev(2));
        let report = panel.export();
        let asp = list(&report["rows"])
            .iter()
            .find(|r| r["residue"] == "A ASP 381" && r["kind"] == POLAR)
            .unwrap();
        assert_eq!(report["schema"], "oxiranyl-contact-difference/2");
        assert_eq!(asp["change"], "Shifted");
        assert_eq!(asp["shared_pairs"], 0);
        assert_eq!(asp["a"][0]["protein_atoms"], "N");
        assert_eq!(asp["a"][0]["ligand_atoms"], json!([8]));
        assert_eq!(asp["b"][0]["protein_atoms"], "O");
        assert_eq!(asp["b"][0]["ligand_atoms"], json!([6]));
        assert_eq!(asp["a"][0]["hydrogen_bond"]["source"], "Modeled backbone H");
        assert_eq!(asp["b"][0]["hydrogen_bond"]["source"], "Modeled amide H");
        for (side, d, ha, angle) in [("a", 2.92, 2.00, 150.2), ("b", 3.02, 2.09, 152.1)] {
            let p = &asp[side][0];
            let g = &p["hydrogen_bond"];
            assert!((p["distance"].as_f64().unwrap() - d).abs() < 0.01);
            assert!((g["h_acceptor"].as_f64().unwrap() - ha).abs() < 0.01);
            assert!((g["dha_degrees"].as_f64().unwrap() - angle).abs() < 0.1);
            assert_eq!(g["passes"], true);
        }
        let mut status = String::new();
        let mut ui = crate::ui_test::Panel::new(298.);
        ui.click("H geometry", |ui| panel.show(ui, &mut status));
        ui.click("A ASP 381", |ui| panel.show(ui, &mut status));
        assert_eq!(panel.selected_residue(), Some("A ASP 381"));
        assert_eq!(report, panel.export());
        assert_eq!(before, b.xyz);
        ui.click("Shifted", |ui| panel.show(ui, &mut status));
        assert_eq!(panel.filter, 5);
        assert!(panel.selected.is_none());
    }
    #[test]
    fn aromatic_and_ionic_evidence_require_specific_roles() {
        let m = Molecule {
            xyz: vec![3. * Vec3::X],
            symbols: vec!["N".into()],
            ..Default::default()
        };
        let rich = Evidence {
            identity: "synthetic".into(),
            roles: json!({"charges":[1]}),
            ..Default::default()
        };
        let r = build(&catalog(), &m, &rich, &m, &rich).unwrap();
        assert_eq!(r[0].kind, ION);
        assert_eq!(r[0].change, "Conserved");
        assert!(plane(&[Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y]).is_some());
        assert!(plane(&[Vec3::ZERO; 5]).is_none());
    }
}

#[test]
fn two_line_contact_rows_survive_narrow_inspectors() {
    use crate::ui_test::Panel as Screen;
    let c = Catalog {
        hash: "frame".into(),
        rows: vec![Residue {
            id: "A ASP 381".into(),
            extra: false,
            atoms: vec![Atom {
                name: "OD1".into(),
                xyz: Vec3::ZERO,
            }],
        }],
    };
    let m = Molecule {
        xyz: vec![Vec3::X * 3.],
        symbols: vec!["N".into()],
        ..Default::default()
    };
    let mut p = Panel {
        open: true,
        ..Default::default()
    };
    p.update(
        "demo".into(),
        &c,
        &m,
        &Evidence::default(),
        &m,
        Evidence::default(),
    );
    let mut status = String::new();
    for width in [260., 320., 420.] {
        let mut ui = Screen::new(width);
        ui.show(|ui| p.show(ui, &mut status));
        let distance = ui.label("A 3.00   B 3.00 Å");
        let atom = ui.label("A ASP 381");
        let kind = ui.label("Polar pair");
        assert!(distance.top() > atom.top() && kind.right() < distance.left());
        assert!((kind.center().y - distance.center().y).abs() < 1.5);
        ui.click_at(atom.center(), |ui| p.show(ui, &mut status));
        assert_eq!(p.selected, Some(0));
        ui.click("Changes", |ui| p.show(ui, &mut status));
        assert!(p.selected.is_none());
        p.filter = 0;
    }
}

#[test]
fn selected_pair_labels_fit_and_do_not_modify_the_comparison() {
    let catalog = Catalog {
        hash: "synthetic".into(),
        rows: vec![Residue {
            id: "A ASP 1".into(),
            extra: false,
            atoms: vec![Atom {
                name: "OD1".into(),
                xyz: Vec3::ZERO,
            }],
        }],
    };
    let m = Molecule {
        xyz: vec![Vec3::X * 3.],
        symbols: vec!["N".into()],
        ..Default::default()
    };
    let mut panel = Panel {
        open: true,
        ..Default::default()
    };
    let e = Evidence::default();
    panel.update("pair".into(), &catalog, &m, &e, &m, e.clone());
    panel.selected = Some(0);
    let old = panel.export();
    let camera = render::Camera {
        rot: glam::Quat::IDENTITY,
        ..Default::default()
    };
    for width in [330., 640., 980.] {
        let mut screen = crate::ui_test::Panel::new(width);
        for hidden in [false, true, false] {
            panel.hide_atom_names = hidden;
            screen.show(|ui| {
                let mut used = vec![];
                let frame = Rect::from_min_size(pos2(10., 10.), vec2(width - 24., 350.));
                panel.paint_atom_labels(ui, frame, &camera, Vec3::ZERO, 8., [&m, &m], &mut used);
                assert_eq!(used.len(), if hidden { 0 } else { 3 });
                for (i, r) in used.iter().enumerate() {
                    assert!(used[..i]
                        .iter()
                        .all(|q| !r.shrink(4.).intersects(q.shrink(4.))));
                }
            });
            assert_eq!(panel.export(), old);
            assert_eq!(panel.selected_residue(), Some("A ASP 1"));
        }
    }
}

#[test]
fn mixed_contact_and_cation_projection_keep_independent_limits(){
    assert_eq!(pair_type("CD","NA",4.,false),screens::LABELS[6]);
    assert_eq!(pair_type("OG","C",3.6,false),screens::LABELS[6]);
    assert_ne!(pair_type("OG","C",4.01,false),screens::LABELS[6]);
    let test=|p|cation(p,Vec3::ZERO,Vec3::Z,"NZ".into(),vec![1,2,3],true);
    assert!(test(Vec3::new(0.,0.,4.)).is_some());
    assert!(test(Vec3::new(0.,0.,2.4)).is_none());
    assert!(test(Vec3::new(2.1,0.,4.)).is_none());
    assert!(test(Vec3::new(0.,0.,6.1)).is_none());
}
