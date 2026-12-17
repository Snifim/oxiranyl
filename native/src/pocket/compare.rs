//! Contact evidence for two poses in a single, unchanged receptor frame.
use super::*;
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Clone, Default)]
pub struct Evidence {
    pub label: String,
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
            roles: r["review"]["ligandRoles"].clone(),
            donors: p["donorH"].clone(),
            origin: json!({"output":r["outputSHA256"],"archive":r["archiveSHA256"],"index":index,
                "pose":p["id"],"family":family,"support":support,"completed":a["completed"],
                "planned":a["planned"],"cutoff":a["cutoff"],"ligand":r["ligandSHA256"]}),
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
}
#[derive(Default, serde::Serialize)]
struct Row {
    residue: String,
    kind: &'static str,
    change: &'static str,
    a: Vec<Pair>,
    b: Vec<Pair>,
}
type Rows = BTreeMap<(usize, &'static str), Row>;
const HB: &str = "Donor geometry";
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
fn residue_name(r: &Residue) -> &str {
    r.id.split_whitespace().rev().nth(1).unwrap_or("")
}

fn donor_angle(hs: &J, j: usize, d: Vec3, a: Vec3) -> Option<f32> {
    list(hs)
        .iter()
        .filter(|h| h[0] == j && list(&h[1]).len() == 3 && list(&h[1]).iter().all(J::is_number))
        .filter_map(|h| {
            let point = mesh::vec3(&h[1]);
            let angle = (d - point).angle_between(a - point).to_degrees();
            (point.distance(a) <= 2.5 && angle >= 120.).then_some(angle)
        })
        .max_by(f32::total_cmp)
}

fn collect(c: &Catalog, m: &Molecule, e: &Evidence, first: bool, rows: &mut Rows) -> bool {
    let mut count = 0;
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
            for (j, (&l, element)) in m.xyz.iter().zip(&m.symbols).enumerate() {
                if a.xyz.distance_squared(l) > 16. || matches!(element.as_str(), "HD" | "HS" | "H")
                {
                    continue;
                }
                let distance = a.xyz.distance(l);
                let name = a.name.as_str();
                let mut angle = None;
                let charge = e.roles["charges"][j].as_i64().unwrap_or(0);
                let negative =
                    matches!((res, name), ("ASP", "OD1" | "OD2") | ("GLU", "OE1" | "OE2"));
                let positive = matches!((res, name), ("LYS", "NZ") | ("ARG", "NH1" | "NH2" | "NE"));
                if !r.extra
                    && distance <= 3.5
                    && (name == "O"
                        || negative
                        || matches!((res, name), ("ASN", "OD1") | ("GLN", "OE1")))
                {
                    angle = donor_angle(&e.donors, j, l, a.xyz);
                }
                let kind = if r.extra {
                    EXTRA
                } else if distance < 2. {
                    SHORT
                } else if angle.is_some() {
                    HB
                } else if (negative && charge > 0) || (positive && charge < 0) {
                    ION
                } else {
                    pair_type(name, element, distance, false)
                };
                if !add(
                    kind,
                    Pair {
                        protein_atoms: a.name.clone(),
                        ligand_atoms: vec![j + 1],
                        protein: a.xyz,
                        ligand: l,
                        distance,
                        angle,
                    },
                ) {
                    return false;
                }
            }
        }
        if !lig_rings.is_empty() {
            if let Some((names, center, n)) = ring(r) {
                for (ids, pt, n2) in &lig_rings {
                    let distance = center.distance(*pt);
                    if distance <= 5.5
                        && !add(
                            PI,
                            Pair {
                                protein_atoms: names.join(" "),
                                ligand_atoms: ids.iter().map(|i| i + 1).collect(),
                                protein: center,
                                ligand: *pt,
                                distance,
                                angle: Some(n.dot(*n2).abs().min(1.).acos().to_degrees()),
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
    let complete = a.roles.is_object() && b.roles.is_object();
    for r in &mut rows {
        for group in [&mut r.a, &mut r.b] {
            group.sort_by(|x, y| x.distance.total_cmp(&y.distance));
        }
        r.change = if !r.a.is_empty() && !r.b.is_empty() {
            "Both"
        } else if (!complete && matches!(r.kind, PI | HB | ION))
            || a.roles.is_object() != b.roles.is_object()
        {
            "Unassessed"
        } else if r.a.is_empty() {
            "Gained"
        } else {
            "Lost"
        };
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

const RULES:&str="Nearest shown per residue and type. All heavy pairs ≤4 Å retained. Short <2 Å. Polar N/O ≤3.5 Å. Donor geometry requires a mapped ligand H, H···O ≤2.5 Å, D···O ≤3.5 Å and D–H···O ≥120°. Ionic candidates assume conventional Asp/Glu and Lys/Arg charges. Aromatic plane centers ≤5.5 Å. Distances describe geometry only.";
#[derive(Default)]
pub struct Panel {
    pub open: bool,
    pub slot: usize,
    key: String,
    rows: Vec<Row>,
    selected: Option<usize>,
    filter: usize,
    pub a: Evidence,
    pub b: Evidence,
    error: bool,
    pub revision: u64,
    frame: String,
}
impl Panel {
    pub(crate) fn check_selection(&mut self) {
        assert!(!self.rows.is_empty());
        self.selected = self.rows.iter().position(|r| r.kind != EXTRA);
        self.revision += 1;
    }
    pub fn clear(&mut self) {
        if !self.key.is_empty() {
            self.key.clear();
            self.rows.clear();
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
        self.frame = c.hash.clone();
        self.selected = None;
        self.a = a.clone();
        self.b = b;
        let result = build(c, ma, a, mb, &self.b);
        self.error = result.is_none();
        self.rows = result.unwrap_or_default();
        self.revision += 1;
    }
    pub fn paint(&self, mesh: &mut mesh::Mesh) {
        if !self.open {
            return;
        }
        let Some(row) = self.selected.and_then(|i| self.rows.get(i)) else {
            return;
        };
        for (pairs, color) in [
            (&row.a, Vec3::new(0.94, 0.28, 0.56)),
            (&row.b, Vec3::new(0.08, 0.78, 0.62)),
        ] {
            for p in pairs {
                mesh.sphere(p.protein, 0.19, color);
                mesh.sphere(p.ligand, 0.21, color);
                if p.distance > 0.001 {
                    mesh.dash(p.protein, p.ligand);
                }
            }
        }
    }
    fn export(&self) -> J {
        let id = |e: &Evidence| json!({"label":e.label,"origin":e.origin,"chemicalRoles":e.roles,"donorHydrogens":e.donors});
        json!({"schema":"oxiranyl-contact-difference/1","frame":self.frame,"rules":RULES,
            "interpretation":"Residue and contact class in the receptor frame. Distances in angstroms. Angles in degrees. Ligand slots from 1. No affinities.",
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
        ui.label(format!("A   {}", self.a.summary()));
        ui.label(format!("B   {}", self.b.summary()));
        if self.a.label == self.b.label && self.a.origin == self.b.origin {
            small(ui, "Choose a different pose below to update B.");
        }
        let total = |state: &str| {
            self.rows
                .iter()
                .filter(|r| r.kind != EXTRA && r.change == state)
                .count()
        };
        let mut counts = format!(
            "{} gained   ·   {} lost   ·   {} in both",
            total("Gained"),
            total("Lost"),
            total("Both")
        );
        if total("Unassessed") > 0 {
            counts.push_str(&format!("   ·   {} unassessed", total("Unassessed")));
        }
        small(ui, &counts);
        if !self.a.roles.is_object() || !self.b.roles.is_object() {
            small(
                ui,
                "Limited chemistry · directional, ionic and ring changes unassessed.",
            );
        }
        for (row, titles) in [["Protein", "Changes"], ["Short pairs", "Water / ion"]]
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
                        self.filter = i;
                        self.selected = None;
                        self.revision += 1;
                    }
                }
            });
        }
        if self.filter == 3 {
            small(ui,"Deposited sites · may be excluded from docking. These are proximity measurements only.");
        }
        let ids: Vec<_> = self
            .rows
            .iter()
            .enumerate()
            .filter(|(_, r)| match self.filter {
                1 => r.kind != EXTRA && matches!(r.change, "Gained" | "Lost"),
                2 => r.kind == SHORT,
                3 => r.kind == EXTRA,
                _ => r.kind != EXTRA,
            })
            .map(|(i, _)| i)
            .collect();
        if ids.is_empty() {
            small(ui, "No matching contacts.");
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
                    let row = &self.rows[k];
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
                        self.selected = if self.selected == Some(k) {
                            None
                        } else {
                            Some(k)
                        };
                        self.revision += 1;
                    }
                }
            });
        if let Some(row) = self.selected.and_then(|i| self.rows.get(i)) {
            ui.strong(format!("{} · {}", row.residue, row.kind));
            egui::ScrollArea::vertical()
                .id_salt(("detail", self.selected))
                .max_height(116.)
                .show(ui, |ui| {
                    for (side, pairs) in [("A · rose", &row.a), ("B · mint", &row.b)] {
                        if pairs.is_empty() {
                            small(ui, &format!("{side} · no pair recorded"));
                            continue;
                        }
                        for p in pairs {
                            let angle = p.angle.map(|v| format!(" · {v:.1}°")).unwrap_or_default();
                            small(
                                ui,
                                &format!(
                                    "{side}   {} ↔ {:?}   {:.2} Å{angle}",
                                    p.protein_atoms, p.ligand_atoms, p.distance
                                ),
                            );
                        }
                    }
                });
        }
        ui.collapsing("How to read contacts",|ui|{
            small(ui,RULES);
            small(ui,"Both means the same residue and class. Ligand atom numbers are local to each pose, starting at 1. A water or ion marker may be display-only. A short pair needs review.");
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
            roles: json!({"charges":[1]}),
            donors: json!([[0, [2., 0., 0.]]]),
            ..Default::default()
        };
        let plain = Evidence::default();
        let rows = build(&c, &m, &rich, &m, &plain).unwrap();
        let dir = rows.iter().find(|r| r.kind == HB).unwrap();
        assert_eq!(dir.change, "Unassessed");
        assert!(dir.a[0].angle.unwrap() > 179.);
        assert_eq!(
            rows.iter()
                .find(|r| r.kind == "Polar pair")
                .unwrap()
                .b
                .len(),
            2
        );
        assert_eq!(
            donor_angle(&json!([[0, [4., 0., 0.]]]), 0, m.xyz[0], Vec3::ZERO),
            None
        );
        assert_eq!(donor_angle(&J::Null, 0, m.xyz[0], Vec3::ZERO), None);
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
        p.clear();
        assert!(p.rows.is_empty());
    }
    #[test]
    fn aromatic_and_ionic_evidence_require_specific_roles() {
        let m = Molecule {
            xyz: vec![3. * Vec3::X],
            symbols: vec!["N".into()],
            ..Default::default()
        };
        let rich = Evidence {
            roles: json!({"charges":[1]}),
            ..Default::default()
        };
        let r = build(&catalog(), &m, &rich, &m, &rich).unwrap();
        assert_eq!(r[0].kind, ION);
        assert_eq!(r[0].change, "Both");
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
