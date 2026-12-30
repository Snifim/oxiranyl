//! The visible shell includes whole residues. Bonds use canonical names and
//! a length guard. We never join chains, water, ions or arbitrary close atoms.
use super::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub struct Wire {
    pub radius: f32,
    pub width: f32,
    pub extras: bool,
    pub focus: bool,
    pub count: usize,
    pub limited: bool,
}
impl Default for Wire {
    fn default() -> Self {
        Self {
            radius: 8.,
            width: 0.026,
            extras: false,
            focus: false,
            count: 0,
            limited: false,
        }
    }
}

const GREEN: Vec3 = Vec3::new(0.21, 0.95, 0.30);
pub fn ligand(mesh: &mut mesh::Mesh, m: &Molecule, guides:bool) {
    let colors = m
        .symbols
        .iter()
        .map(|s| mesh::element(s, GREEN))
        .collect::<Vec<_>>();
    m.draw_sticks(mesh, &colors, 0.165, guides, true);
}
fn bonds(res: &str) -> Option<&'static str> {
    Some(match res {
        "GLY" => "",
        "ALA" => "CA-CB",
        "CYS" => "CA-CB-SG",
        "SER" => "CA-CB-OG",
        "THR" => "CA-CB-OG1 CB-CG2",
        "LEU" => "CA-CB-CG-CD1 CG-CD2",
        "ILE" => "CA-CB-CG1-CD1 CB-CG2",
        "VAL" => "CA-CB-CG1 CB-CG2",
        "PRO" => "CA-CB-CG-CD-N",
        "MET" => "CA-CB-CG-SD-CE",
        "ASP" => "CA-CB-CG-OD1 CG-OD2",
        "ASN" => "CA-CB-CG-OD1 CG-ND2",
        "GLU" => "CA-CB-CG-CD-OE1 CD-OE2",
        "GLN" => "CA-CB-CG-CD-OE1 CD-NE2",
        "LYS" => "CA-CB-CG-CD-CE-NZ",
        "ARG" => "CA-CB-CG-CD-NE-CZ-NH1 CZ-NH2",
        "HIS" => "CA-CB-CG-ND1-CE1-NE2-CD2-CG",
        "TYR" => "CA-CB-CG-CD1-CE1-CZ-CE2-CD2-CG CZ-OH",
        "PHE" => "CA-CB-CG-CD1-CE1-CZ-CE2-CD2-CG",
        "TRP" => "CA-CB-CG-CD1-NE1-CE2-CD2-CG CE2-CZ2-CH2-CZ3-CE3-CD2",
        _ => return None,
    })
}
fn color(name: &str, highlight: bool, light: bool) -> Vec3 {
    let base = if highlight {
        Vec3::new(1., 0.70, 0.16)
    } else if light {
        Vec3::new(0.31, 0.35, 0.39)
    } else {
        Vec3::new(0.69, 0.72, 0.76)
    };
    mesh::element(name.get(0..1).unwrap_or(""), base)
}
fn consecutive(a: &str, b: &str) -> bool {
    let number = |s: &str| s.split_whitespace().last()?.parse::<i32>().ok();
    a.split_whitespace().next() == b.split_whitespace().next()
        && number(a)
            .and_then(|v| v.checked_add(1))
            .is_some_and(|v| Some(v) == number(b))
}
fn connect(
    mesh: &mut mesh::Mesh,
    a: &Atom,
    b: &Atom,
    width: f32,
    selected: bool,
    light: bool,
) -> bool {
    let max = if a.name.starts_with('S') || b.name.starts_with('S') {
        2.06
    } else {
        1.81
    };
    if !(0.95..=max).contains(&a.xyz.distance(b.xyz)) {
        return false;
    }
    let mid = (a.xyz + b.xyz) * 0.5;
    for atom in [a, b] {
        let start = mesh.v.len();
        mesh.cylinder(atom.xyz, mid, width, color(&atom.name, selected, light));
        if !selected && atom.name.starts_with('C') { mesh.mark_wire_carbon(start); }
    }
    true
}
fn main_chain(name: &str) -> bool {
    matches!(name, "N" | "CA" | "C" | "O" | "OXT")
}

impl Wire {
    pub fn controls(&mut self, ui: &mut Ui, selected: bool) {
        ui.label("Whole residues around the ligand or pose pair");
        ui.add(
            egui::Slider::new(&mut self.radius, 3.0..=10.0)
                .step_by(0.5)
                .suffix(" Å")
                .text("Radius"),
        );
        ui.horizontal_wrapped(|ui| {
            if ui.selectable_label(self.width < 0.075, "Thin wires").clicked() { self.width = 0.026; }
            if ui.selectable_label(self.width >= 0.075, "Sticks").clicked() { self.width = 0.11; }
        });
        ui.add(
            egui::Slider::new(&mut self.width, 0.015..=0.14)
                .fixed_decimals(3)
                .text("Bond width"),
        );
        ui.checkbox(&mut self.extras, "Water and ion sites")
            .on_hover_text("Display only waters and ions present in the saved structure");
        if selected {
            ui.checkbox(&mut self.focus, "Selected residue only");
        }else{
            small(ui, "Choose a row in Compare contacts to isolate a residue.");
        }
        ui.collapsing("Wire legend", |ui| {
            ui.label("Carbon is adjustable. Nitrogen is blue, oxygen red and sulfur yellow. Amber bonds mark the selection.");
            ui.label("Only saved water and ion sites can appear.");
        });
        if self.limited {
            small(ui, "Showing the nearest 240 sites.");
        }
    }
    pub fn stamp(&self, p: &Pocket, light: bool) -> String {
        format!(
            "wire/{}/{}/{}/{}/{}/{}/{}/{}/{}/{:?}",
            self.radius,
            self.width,
            self.extras,
            self.focus,
            light,
            p.hide_all,
            p.backbone,
            p.side,
            format_args!("{}/{}", p.source, p.key),
            p.hidden
        )
    }

    pub fn draw(
        &mut self,
        mesh: &mut mesh::Mesh,
        c: &Catalog,
        p: &Pocket,
        m: &Molecule,
        pinned: Option<&Molecule>,
        selected: Option<&str>,
        light: bool,
    ) {
        self.count = 0;
        self.limited = false;
        if p.hide_all || m.xyz.is_empty() {
            return;
        }
        let mut candidates = BTreeMap::new();
        for mol in std::iter::once(m).chain(pinned) {
            for contact in nearby(c, mol) {
                if contact.distance > self.radius {
                    break;
                }
                let r = &c.rows[contact.row];
                if (r.extra && !self.extras) || p.hidden.contains(&r.id) {
                    continue;
                }
                candidates
                    .entry(contact.row)
                    .and_modify(|v: &mut f32| *v = v.min(contact.distance))
                    .or_insert(contact.distance);
            }
        }
        if let Some(id) = selected {
            if let Some(i) = c
                .rows
                .iter()
                .position(|r| r.id == id && !p.hidden.contains(&r.id))
            {
                candidates.insert(i, 0.);
            }
            if self.focus {
                candidates.retain(|i, _| c.rows[*i].id == id);
            }
        }
        if candidates.len() > 240 {
            self.limited = true;
            let mut sorted = candidates.into_iter().collect::<Vec<_>>();
            sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
            candidates = sorted.into_iter().take(240).collect();
        }
        for &i in candidates.keys() {
            let r = &c.rows[i];
            let highlighted = Some(r.id.as_str()) == selected;
            if r.extra {
                if let Some(atom) = r.atoms.first() {
                    mesh.sphere(
                        atom.xyz,
                        0.19,
                        if atom.name == "O" {
                            Vec3::new(0.91, 0.25, 0.20)
                        } else {
                            mesh::VIOLET
                        },
                    );
                    self.count += 1;
                }
                continue;
            }
            let width = if highlighted {
                self.width.max(0.095)
            } else {
                self.width
            };
            let mut connected = BTreeSet::new();
            let visible = |a: &&Atom| {
                if main_chain(&a.name) {
                    p.backbone
                } else {
                    p.side
                }
            };
            let atom = |name: &str| r.atoms.iter().filter(visible).find(|a| a.name == name);
            if let Some(side) = bonds(compare::residue_name(r)) {
                for path in ["N-CA-C-O", "C-OXT"]
                    .into_iter()
                    .chain(side.split_whitespace())
                {
                    let mut names = path.split('-');
                    let mut last = names.next().unwrap();
                    for next in names {
                        if let (Some(a), Some(b)) = (atom(last), atom(next)) {
                            if connect(mesh, a, b, width, highlighted, light) {
                                connected.insert(last);
                                connected.insert(next);
                            }
                        }
                        last = next;
                    }
                }
                if i > 0 && candidates.contains_key(&(i - 1)) {
                    let prev = &c.rows[i - 1];
                    if !prev.extra
                        && consecutive(&prev.id, &r.id)
                        && bonds(compare::residue_name(prev)).is_some()
                    {
                        if let (Some(a), Some(b)) =
                            (prev.atoms.iter().find(|a| a.name == "C"), atom("N"))
                        {
                            if (1.15..=1.55).contains(&a.xyz.distance(b.xyz)) {
                                connect(mesh, a, b, self.width, false, light);
                            }
                        }
                    }
                }
            }
            for a in r.atoms.iter().filter(visible).take(64) {
                if highlighted || self.width >= 0.075 || !connected.contains(a.name.as_str()) {
                    let start = mesh.v.len();
                    mesh.sphere(
                        a.xyz,
                        self.width.max(if highlighted { 0.135 } else { 0.085 }),
                        // Emphasize residue bonds while keeping the atom itself element-colored.
                        color(&a.name, false, light),
                    );
                    if a.name.starts_with('C') { mesh.mark_wire_carbon(start); }
                }
            }
            self.count += 1;
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_chain_break_or_false_bond() {
        assert!(!consecutive("B GLY 4", "A VAL 5"));
        assert!(!consecutive("A GLY 4", "A VAL 6"));
        assert!(consecutive("A GLY 4", "A VAL 5"));
        let a = Atom {
            name: "CA".into(),
            xyz: Vec3::ZERO,
        };
        let b = Atom {
            name: "CB".into(),
            xyz: Vec3::X * 3.,
        };
        let mut mesh = mesh::Mesh::default();
        assert!(!connect(&mut mesh, &a, &b, 0.02, false, false));
        assert!(mesh.idx.is_empty());
        assert!(bonds("UNK").is_none());
    }
    #[test]
    fn both_frames_and_selection_respect_hiding() {
        let mut wire = Wire {
            radius: 4.,
            ..Default::default()
        };
        let mut p = Pocket::default();
        let c = Catalog {
            hash: "frame".into(),
            rows: [0., 10.]
                .into_iter()
                .enumerate()
                .map(|(i, x)| Residue {
                    id: format!("A GLY {i}"),
                    extra: false,
                    atoms: vec![
                        Atom {
                            name: "CA".into(),
                            xyz: Vec3::X * x,
                        },
                        Atom {
                            name: "C".into(),
                            xyz: Vec3::X * (x + 1.5),
                        },
                    ],
                })
                .collect(),
        };
        let a = Molecule {
            xyz: vec![Vec3::ZERO],
            symbols: vec!["C".into()],
            ..Default::default()
        };
        let mut b = a.clone();
        b.xyz[0] = Vec3::X * 10.;
        let draw = |wire: &mut Wire, p: &Pocket| {
            let mut mesh = mesh::Mesh::default();
            wire.draw(&mut mesh, &c, p, &a, Some(&b), Some("A GLY 1"), false);
            mesh.idx.len()
        };
        let both = draw(&mut wire, &p);
        assert_eq!(wire.count, 2);
        wire.focus = true;
        assert!(draw(&mut wire, &p) < both);
        assert_eq!(wire.count, 1);
        p.hidden.insert("A GLY 1".into());
        assert_eq!(draw(&mut wire, &p), 0);
        p.hide_all = true;
        wire.focus = false;
        assert_eq!(draw(&mut wire, &p), 0);
    }
}

// Copy exactly the selected pose into a display-only configuration. Never infer
// a simulation topology from a wire or docking atom type.
impl Catalog {
    pub(crate) fn pose_snapshot(&self, m:&Molecule, title:&str)->Result<J,String>{
        use serde_json::json;
        let mut xyz=Vec::new();
        let mut atoms=Vec::new();
        let mut edges=Vec::new();
        let mut previous:Option<(&str,usize)>=None;
        for r in &self.rows {
            if xyz.len()+r.atoms.len()+m.xyz.len()>150000{return Err("Use a smaller assembly for refinement (150,000 display atoms).".into())}
            let mut fields=r.id.split_whitespace();
            let (Some(chain),Some(res),Some(num))=(fields.next(),fields.next(),fields.next()) else {return Err("Missing residue identity.".into())};
            let mut by_name=BTreeMap::new();
            for atom in &r.atoms {
                let k=xyz.len();
                by_name.insert(atom.name.as_str(),k);
                let element=if r.extra && res!="HOH" {res.to_owned()}else{atom.name.chars().find(char::is_ascii_alphabetic).unwrap_or('?').to_string()};
                atoms.push(json!({"id":format!("{chain}:{num}:{}",atom.name),"residue":res,"element":element,"extra":r.extra}));
                xyz.push(atom.xyz);
            }
            if !r.extra{
                for path in ["N-CA-C-O C-OXT",bonds(res).unwrap_or("")] {
                    for branch in path.split_whitespace(){
                        for ab in branch.split('-').collect::<Vec<_>>().windows(2){
                            if let (Some(&a),Some(&b))=(by_name.get(ab[0]),by_name.get(ab[1])){
                                if xyz[a].distance(xyz[b])<2.15 {edges.push([a,b,1]);}
                            }
                        }
                    }
                }
                if let (Some((name,c)),Some(&n))=(previous,by_name.get("N")){
                    if consecutive(name,&r.id)&&xyz[c].distance(xyz[n])<1.75{edges.push([c,n,1]);}
                }
                previous=by_name.get("C").map(|&i|(r.id.as_str(),i));
            }
        }
        let split=xyz.len();
        if split==0 || m.xyz.is_empty() || m.xyz.len()!=m.symbols.len() || m.xyz.len()>1024{
            return Err("Select one protein and a complete ligand.".into())
        }
        for (i,(p,el)) in m.xyz.iter().zip(&m.symbols).enumerate(){
            let sym=mesh::symbol(el);
            atoms.push(json!({"id":format!("Lig:1:{sym}{}",i+1),"residue":"LIG","element":sym}));
            xyz.push(*p);
        }
        for (i,&[a,b]) in m.bonds.iter().enumerate(){
            if a>=m.xyz.len()||b>=m.xyz.len(){return Err("Invalid pose graph.".into())}
            let order=match m.topology.orders.get(i){
                Some(crate::chemistry::Order::Double)=>2,
                Some(crate::chemistry::Order::Triple)=>3,_=>1};
            edges.push([a+split,b+split,order]);
        }
        Ok(json!({"topology":{"kind":"pose","assembly":title,"source":self.hash,"atoms":atoms,
                 "bonds":edges,"split":split,"units":"angstrom","connectivityOnly":true},"xyz":xyz}))
    }
}
