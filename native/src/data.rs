use crate::mesh::*;
use glam::Vec3 as V;
use serde_json::Value as J;
use std::sync::Arc;
pub fn json(s: &str) -> J {
    serde_json::from_str(s).expect("invalid bundled evidence")
}
pub struct Data {
    pub tv: J,
    pub cp: J,
    pub cf: J,
    pub abl: J,
    pub abl_labels: Option<Vec<String>>,
    pub abl_sha: J,
    pub bbb: J,
    pub sar: J,
    pub catalogs: [crate::pocket::Catalog; 2],
    pub structures: [Arc<Protein>; 2],
}
impl Data {
    pub fn new() -> Self {
        let display = json(include_str!("../../chemflow/web/protein-display.json"));
        let tv = json(include_str!("../../chemflow/web/tv20s.json"));
        let cp = json(include_str!("../../chemflow/web/tv-results.json"));
        let cf = json(include_str!(concat!(env!("OUT_DIR"), "/cfz.json")));
        let mut abl = json(include_str!("../data/docking.json"));
        abl["results"]["ligandDisplay"] = json(include_str!("../../chemflow/imatinib-graph.json"));
        let bbb = json(include_str!("../data/bbb.json"));
        let sar = json(
            include_str!("../../chemflow/web/sar-data.js")
                .trim()
                .trim_end_matches(';')
                .split_once('=')
                .unwrap()
                .1,
        );
        let model = &display["8p0t"];
        let receptor = json(include_str!("../data/abl.json"));
        assert_eq!(model["sha256"], tv["sha256"]);
        assert_eq!(tv["sha256"], cp["sha256"]);
        assert_eq!(tv["sha256"], cf["source"]["sha256"]);
        let structures = [
            Arc::new(Protein::read(&model["rows"], &model["ranges"])),
            Arc::new(Protein::read(&receptor["rows"], &display["1iep"]["ranges"])),
        ];
        Self {
            tv,
            cp,
            cf,
            abl,
            abl_labels: crate::sterics::labels(&receptor["rows"]),
            abl_sha: receptor["sha256"].clone(),
            bbb,
            sar,
            catalogs: [crate::pocket::Catalog::read("8p0t",model),crate::pocket::Catalog::read("1iep",&receptor)],
            structures,
        }
    }
    pub fn site(&self, chain: &str) -> &J {
        list(&self.tv["sites"])
            .iter()
            .find(|s| s["chain"] == chain)
            .unwrap()
    }
    pub fn atom_id(&self, name: &str) -> usize {
        list(&self.tv["names"])
            .iter()
            .position(|a| a == name)
            .unwrap()
    }
    pub fn reference(&self, chain: &str) -> Molecule {
        let mut m = Molecule::from(&self.tv, &self.site(chain)["xyz"]);
        m.highlights = vec![
            [self.atom_id("C45"), self.atom_id("O47")],
            [self.atom_id("C54"), self.atom_id("N53")],
        ];
        m
    }
    pub fn cf_pose(&self, i: usize) -> Molecule {
        let mut m = Molecule::pose(&self.cf, i);
        let site = self.site("L");
        for (name, k) in [("O47", "ketone"), ("N53", "beta")] {
            let p = vec3(&site["xyz"][self.atom_id(name)]);
            m.guides
                .push((p, m.xyz[self.cf["warhead"][k].as_u64().unwrap() as usize]));
        }
        m
    }
}
#[derive(Default, Clone)]
pub struct Molecule {
    pub name: String,
    pub symbols: Vec<String>,
    pub xyz: Vec<V>,
    pub bonds: Vec<[usize; 2]>,
    pub topology: crate::chemistry::Topology,
    pub guides: Vec<(V, V)>,
    pub highlights: Vec<[usize; 2]>,
    pub stretch: Vec<f32>,
    pub axes: Vec<Option<V>>,
    pub modeled: Vec<(usize,V)>,
    pub marker: Option<(V, V)>,
}
fn bonds(obj: &J) -> Vec<[usize; 2]> {
    list(&obj["bonds"])
        .iter()
        .map(|p| {
            [
                p[0].as_u64().unwrap() as usize,
                p[1].as_u64().unwrap() as usize,
            ]
        })
        .collect()
}
impl Molecule {
    pub fn from(obj: &J, xyz: &J) -> Self {
        let mut mol = Self {
            xyz: list(xyz).iter().map(vec3).collect(),
            symbols: list(&obj["atoms"])
                .iter()
                .map(|v| v.as_str().unwrap().to_string())
                .collect(),
            bonds: bonds(obj),
            ..Default::default()
        };
        // Only a labelled document has ordered bonds. The 1IEP legacy
        // four-column table contains [i,j,k,r0] rather than orders.
        mol.topology = crate::chemistry::Topology::read(if obj["ligandDisplay"].is_object() {&obj["ligandDisplay"]} else {obj}, &mol.symbols, &mol.bonds);
        mol
    }
    pub fn pose(obj: &J, i: usize) -> Self {
        let atoms = list(&obj["poses"][i]["atoms"]);
        let mut mol = Self {
            xyz: atoms.iter().map(|a| vec3(&a[1])).collect(),
            symbols: atoms
                .iter()
                .map(|a| a[0].as_str().unwrap().into())
                .collect(),
            bonds: bonds(obj),
            ..Default::default()
        };
        let review = &obj["review"];
        mol.topology =
            crate::chemistry::Topology::read(&review["ligandDisplay"], &mol.symbols, &mol.bonds);
        // Older plans stored charges and some aromatic ring memberships in
        // pose order, without complete edge orders. Never fill in the gaps.
        if review.get("ligandDisplay").is_none() {
            let roles = &review["ligandRoles"];
            let charges = list(&roles["charges"]);
            if charges.len() == mol.symbols.len()
                && charges.iter().all(J::is_i64)
                && review["bonds"] == obj["bonds"]
            {
                mol.topology.labels = charges
                    .iter()
                    .map(|q| serde_json::json!({"charge":q}))
                    .collect();
                for ring in list(&roles["rings"]) {
                    for id in list(ring).iter().filter_map(J::as_u64) {
                        if let Some(a) = mol.topology.labels.get_mut(id as usize) {
                            a["aromatic"] = J::Bool(true);
                        }
                    }
                }
            }
        }
        mol
    }
    // Center the visible silhouette without changing any source coordinates.
    pub fn display_bounds(&self, rotation: glam::Quat) -> (V, f32) {
        if self.xyz.is_empty() {
            return (V::ZERO, 1.);
        }
        let (min, max) = self
            .xyz
            .iter()
            .map(|p| rotation * *p)
            .fold((V::splat(f32::MAX), V::splat(f32::MIN)), |(min, max), p| {
                (min.min(p), max.max(p))
            });
        let center = rotation.inverse() * ((min + max) * 0.5);
        let radius = self
            .xyz
            .iter()
            .map(|p| p.distance(center))
            .fold(0., f32::max);
        (center, (radius * 1.13 + 0.55).max(1.))
    }

    pub fn bounds(&self) -> (V, f32) {
        let c = self.xyz.iter().sum::<V>() / self.xyz.len() as f32;
        (
            c,
            self.xyz.iter().map(|p| c.distance(*p)).fold(0., f32::max) + 1.,
        )
    }
    pub fn stretch_penalties(&self, params: &J) -> Vec<f32> {
        self.bonds
            .iter()
            .zip(list(params))
            .map(|(&[a, b], p)| {
                let delta = self.xyz[a].distance(self.xyz[b]) - p[3].as_f64().unwrap() as f32;
                0.5 * 143.9325
                    * p[2].as_f64().unwrap() as f32
                    * delta
                    * delta
                    * (1. - 2. * delta + 7. * delta * delta / 3.)
            })
            .collect()
    }
    /// Color the bond cylinders by pose, leaving atom spheres element-specific.
    pub fn draw_pose(&self, m: &mut Mesh, overlay: bool, color: V, guides: bool) {
        self.draw_bonds(
            m,
            &self.xyz,
            &[],
            if overlay { 0.105 } else { 0.16 },
            Some(color),
            !overlay,
        );
        for (p, atom) in self.xyz.iter().zip(&self.symbols) {
            m.sphere(*p, if overlay { 0.183 } else { 0.247 }, atom_color(atom));
        }
        self.draw_marks(m, guides);
    }
    pub fn draw_tinted(&self, m: &mut Mesh, overlay: bool, show_guides: bool, tint: Option<V>) {
        let colors = self
            .symbols
            .iter()
            .map(|s| tint.unwrap_or_else(|| if overlay { TEAL } else { element(s, GOLD) }))
            .collect::<Vec<_>>();
        self.draw_sticks(m, &colors, if overlay { 0.105 } else { 0.17 }, show_guides, !overlay && tint.is_none());
    }
    pub fn draw_sticks(&self, m: &mut Mesh, colors: &[V], radius: f32, show_guides: bool, ordinary: bool) {
        for (i, (&p, &c)) in self.xyz.iter().zip(colors).enumerate() {
            let start = m.v.len();
            m.sphere(p, radius * 1.34, c);
            if ordinary && crate::mesh::symbol(&self.symbols[i]) == "C" { m.mark_carbon(start); }
        }
        self.draw_bond_colors(m, &self.xyz, colors, radius, None, true, ordinary);
        self.draw_marks(m, show_guides);
    }
    fn draw_marks(&self, m: &mut Mesh, show_guides: bool) {
        if let Some((a, b)) = self.marker {
            let pink = V::new(1., 0.06, 0.55);
            m.sphere(a, 0.34, pink);
            m.sphere(b, 0.34, pink);
            m.cylinder(a, b, 0.09, pink);
        }
        if show_guides {
            for &(a, b) in &self.guides {
                m.sphere(a, 0.32, TEAL);
                m.dash(a, b)
            }
            if self.highlights.is_empty() {
                return;
            }
            let layout = crate::chemistry::BondLayout::from_topology(
                self.xyz.len(), &self.bonds, &self.topology,
            );
            for &[a, b] in &self.highlights {
                if let Some(id) = self
                    .bonds
                    .iter()
                    .position(|edge| *edge == [a, b] || *edge == [b, a])
                {
                    let order = self.topology.order(id);
                    let perp = layout.offset(&self.xyz, [a, b], order);
                    crate::chemistry::bond(
                        m,
                        [self.xyz[a], self.xyz[b]],
                        [VIOLET; 2],
                        0.22,
                        order,
                        perp,
                        16,
                    );
                } else {
                    m.dash(self.xyz[a], self.xyz[b]);
                }
                m.sphere(self.xyz[b], 0.29, TEAL)
            }
        }
    }
}
pub fn read_mols(raw: &str) -> Result<Vec<Molecule>, String> {
    let mut records = vec![];
    // A blank first line is a real title field, including after an SDF delimiter.
    // Normalize the display copy only. Keep the original text for inspection/export.
    let normalized = raw
        .trim_start_matches('\u{feff}')
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    let mut remaining = normalized.trim_end().lines().peekable();
    while remaining.peek().is_some() {
        let mut lines = remaining.by_ref().take_while(|line| line.trim() != "$$$$");
        let title = lines.next().ok_or("Empty record before SDF separator.")?;
        let name = if title.trim().is_empty() {
            format!("Untitled {}", records.len() + 1)
        } else {
            title.to_string()
        };
        let counts = lines.nth(2).ok_or("Missing counts")?;
        if counts.contains("V3000") {
            return Err("V3000 preview is unavailable. Keep the original. Only use a V2000 copy if it preserves your structure.".into());
        }
        if !counts.contains("V2000") {
            return Err("Use V2000 MOL/SDF for coordinate previews.".into());
        }
        let index = |line: &str, i| {
            line.get(i..i + 3)
                .and_then(|s| s.trim().parse::<usize>().ok())
                .ok_or("Invalid counts or bond")
        };
        let (n, b) = (index(counts, 0)?, index(counts, 3)?);
        if n == 0 || n > 999 || b > 999 {
            return Err("Invalid V2000 counts".into());
        }
        let mut mol = Molecule {
            name,
            ..Default::default()
        };
        for _ in 0..n {
            let l = lines.next().ok_or("Missing atom")?;
            let num = |i| {
                l.get(i..i + 10)
                    .and_then(|t| t.trim().parse::<f32>().ok())
                    .filter(|x| x.is_finite() && x.abs() < 100000.)
                    .ok_or("Invalid coordinate")
            };
            mol.xyz.push(V::new(num(0)?, num(10)?, num(20)?));
            let symbol = l
                .get(31..)
                .and_then(|s| s.get(..s.len().min(3)))
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or("Missing element")?;
            mol.symbols.push(symbol.to_string());
            let charge = match index(l, 36).ok() {
                Some(n @ (1..=3 | 5..=7)) => Some(4 - n as i32),
                Some(0 | 4) => Some(0),
                _ => None,
            };
            let parity = index(l, 39).unwrap_or(0);
            let stereo = if parity == 0 {
                String::new()
            } else {
                format!("MDL parity {parity}")
            };
            mol.topology
                .labels
                .push(serde_json::json!({"charge":charge,"stereo":stereo}));
        }
        for _ in 0..b {
            let l = lines.next().ok_or("Missing bond")?;
            let (a, b) = (index(l, 0)?, index(l, 3)?);
            if a == 0 || b == 0 || a > n || b > n || a == b {
                return Err("Invalid bond endpoints".into());
            }
            mol.bonds.push([a - 1, b - 1]);
            mol.topology
                .orders
                .push(crate::chemistry::Order::mdl(index(l, 6)?));
            let stereo = index(l, 9).unwrap_or(0);
            mol.topology.stereo.push([
                if stereo == 0 {
                    String::new()
                } else {
                    format!("MDL stereo {stereo}")
                },
                String::new(),
            ]);
        }
        let mut ended = false;
        let mut has_charges = false;
        for line in lines.by_ref() {
            if line.trim() == "M  END" {
                ended = true;
                break;
            }
            if line.starts_with("M  CHG") || line.starts_with("M  ISO") {
                let mut fields = line.split_whitespace().skip(2);
                let n = fields
                    .next()
                    .and_then(|s| s.parse::<usize>().ok())
                    .filter(|v| *v <= 8)
                    .ok_or("Invalid atom annotation")?;
                let key = if line.starts_with("M  CHG") {
                    "charge"
                } else {
                    "isotope"
                };
                if key == "charge" && !has_charges {
                    for label in &mut mol.topology.labels {
                        label[key] = J::from(0);
                    }
                    has_charges = true;
                }
                for _ in 0..n {
                    let atom = fields
                        .next()
                        .and_then(|s| s.parse::<usize>().ok())
                        .filter(|i| *i > 0 && *i <= mol.xyz.len())
                        .ok_or("Invalid atom annotation")?;
                    let value = fields
                        .next()
                        .and_then(|s| s.parse::<i32>().ok())
                        .ok_or("Invalid atom annotation")?;
                    mol.topology.labels[atom - 1][key] = J::from(value);
                }
                if fields.next().is_some() {
                    return Err("Invalid atom annotation".into());
                }
            }
        }
        if !ended {
            return Err("Missing M  END".into());
        }
        // Consume the remaining SDF properties up to the next delimiter.
        lines.for_each(drop);
        records.push(mol);
    }
    if records.is_empty() {
        return Err("No structures".into());
    }
    Ok(records)
}

#[test]
fn chemdraw_blank_title_and_line_endings() {
    let raw = include_str!("../../examples/synthetic.mol").replace("\r\n", "\n")
        .replacen("Synthetic\n  ChemFlow", "\n  ChemDraw          2D", 1);
    for ending in ["\n", "\r\n", "\r"] {
        for bom in ["", "\u{feff}"] {
            let text = format!("{bom}{}", raw.replace('\n', ending));
            let records = read_mols(&text).unwrap();
            assert_eq!(records.len(), 1);
            assert_eq!(records[0].symbols, ["C", "O"]);
            assert_eq!(records[0].bonds, [[0, 1]]);
            assert_eq!(records[0].xyz[1], V::new(1.4, 0., 0.));
        }
    }
    let sdf = format!("{raw}>  <ID>\ntext $$$$ inside\n\n$$$$\n{raw}$$$$\n\n");
    let records = read_mols(&sdf).unwrap();
    assert_eq!(records.len(), 2);
    assert_eq!(records[1].name, "Untitled 2");
    assert!(read_mols(&raw.replace("V2000", "V3000")).err().unwrap().contains("V3000"));
    assert!(read_mols(&raw.replace("M  END", "")).is_err());
    assert!(read_mols(&format!("{sdf}incomplete")).is_err());
}
#[test]
fn public_inputs() {
    let d = Data::new();
    assert_eq!(d.structures[0].atoms.len(), 47550);
    assert_eq!(d.structures[1].atoms.len(), 2229);
    assert_eq!(d.abl_labels.as_ref().unwrap().len(), 2229);
    let p = d.cf_pose(0);
    assert_eq!(p.xyz.len(), 52);
    assert!((p.guides[0].0.distance(p.guides[0].1) - 11.963).abs() < 0.001);
    assert_eq!(d.reference("L").xyz.len(), 57);
    assert_eq!(
        read_mols(include_str!("../../examples/pair.sdf"))
            .unwrap()
            .len(),
        2
    );
    assert!(read_mols(include_str!("../../examples/invalid.mol")).is_err());
}
#[test]
fn all_saved_poses_draw_with_valid_indices() {
    let d = Data::new();
    let check = |m: Molecule| {
        let mut mesh = Mesh::default();
        m.draw_tinted(&mut mesh, false, true, None);
        assert!(!mesh.idx.is_empty() && mesh.idx.iter().all(|&i| (i as usize) < mesh.v.len()));
    };
    for c in ["L", "Z", "I", "W"] {
        check(d.reference(c))
    }
    for i in 0..5 {
        check(d.cf_pose(i))
    }
    for variant in d.cp["variants"].as_object().unwrap().values() {
        for p in list(&variant["runs"]) {
            check(Molecule::from(variant, &p["xyz"]))
        }
    }
    let v = &d.abl["results"];
    for run in list(&v["runs"]) {
        for pose in list(&run["poses"]) {
            let mut m = Molecule::from(v, &pose["xyz"]);
            m.stretch = m.stretch_penalties(&v["bonds"]);
            assert!(m.stretch.iter().all(|&x| x.is_finite() && x >= 0.));
            check(m)
        }
    }
}
