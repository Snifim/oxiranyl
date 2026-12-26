//! Display-only annotations. No orders are inferred from distances or MMFF parameters.
use crate::{
    data::Molecule,
    mesh::{self, list, Mesh},
    J,
};
use glam::Vec3 as V;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Order {
    #[default]
    Unknown,
    Single,
    Double,
    Triple,
    Aromatic,
}

impl Order {
    pub fn mdl(code: usize) -> Self {
        match code {
            1 => Self::Single,
            2 => Self::Double,
            3 => Self::Triple,
            4 => Self::Aromatic,
            _ => Self::Unknown,
        }
    }
    pub fn value(v: &J) -> Self {
        match v.as_f64() {
            Some(1.) => Self::Single,
            Some(2.) => Self::Double,
            Some(3.) => Self::Triple,
            Some(1.5) => Self::Aromatic,
            _ => Self::Unknown,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Single => "single",
            Self::Double => "double",
            Self::Triple => "triple",
            Self::Aromatic => "aromatic",
            Self::Unknown => "order unavailable",
        }
    }
}

/// Raw stereo tags retain the source graph's neighbor ordering. They are
/// never interpreted as absolute R/S assignments.
#[derive(Default, Clone, Debug, PartialEq)]
pub struct Topology {
    pub orders: Vec<Order>,
    pub labels: Vec<J>,
    pub stereo: Vec<[String; 2]>,
}

impl Topology {
    pub fn read(graph: &J, symbols: &[String], edges: &[[usize; 2]]) -> Self {
        let atoms = list(&graph["atoms"]);
        let labels = list(&graph["labels"]);
        let bonds = list(&graph["bonds"]);
        if atoms.len() != symbols.len()
            || labels.len() != symbols.len()
            || bonds.len() != edges.len()
            || atoms
                .iter()
                .zip(symbols)
                .any(|(a, s)| a.as_str() != Some(mesh::symbol(s)))
            || bonds.iter().zip(edges).any(|(b, &[i, j])| {
                list(b).len() != 5
                    || b[0] != i
                    || b[1] != j
                    || !b[3].is_string()
                    || !b[4].is_string()
            })
        {
            return Self::default();
        }
        Self {
            orders: bonds.iter().map(|b| Order::value(&b[2])).collect(),
            labels: labels.to_vec(),
            stereo: bonds
                .iter()
                .map(|b| {
                    [
                        b[3].as_str().unwrap().to_owned(),
                        b[4].as_str().unwrap().to_owned(),
                    ]
                })
                .collect(),
        }
    }
    pub fn order(&self, i: usize) -> Order {
        self.orders.get(i).copied().unwrap_or_default()
    }
    pub fn atom(&self, i: usize) -> String {
        let Some(a) = self.labels.get(i) else {
            return "Hybridization unavailable".into();
        };
        let h = match a["hybridization"].as_str() {
            Some("SP") => "sp",
            Some("SP2") => "sp²",
            Some("SP3") => "sp³",
            _ => "Hybridization unavailable",
        };
        let mut tags = vec![h.to_string()];
        if a["aromatic"] == true {
            tags.push("aromatic".into());
        }
        if let Some(c) = a["charge"].as_i64().filter(|&c| c != 0) {
            tags.push(format!("charge {c:+}"));
        }
        if let Some(n) = a["isotope"].as_u64().filter(|&n| n > 0) {
            tags.push(format!("isotope {n}"));
        }
        if let Some(s) = a["stereo"]
            .as_str()
            .filter(|&s| s != "CHI_UNSPECIFIED" && !s.is_empty())
        {
            tags.push(s.into());
        }
        tags.join(" · ")
    }
}

pub fn stretch_color(penalty: f32) -> V {
    let t = (penalty / 3.).clamp(0., 1.);
    if t < 0.5 {
        mesh::TEAL.lerp(mesh::VIOLET, 2. * t)
    } else {
        mesh::VIOLET.lerp(V::new(1., 0.24, 0.12), t * 2. - 1.)
    }
}

// Offset each lane in the local bond plane. For isolated or linear edges
// the XY perpendicular keeps flat MOL drawings legible. No atoms move.
pub fn perpendicular(points: &[V], edge: [usize; 2], neighbors: &[Vec<usize>]) -> V {
    let [i, j] = edge;
    let axis = (points[j] - points[i]).normalize_or_zero();
    for (u, v) in [(i, j), (j, i)] {
        for &other in &neighbors[u] {
            if other == v {
                continue;
            }
            let d = points[other] - points[u];
            let perp = d - axis * axis.dot(d);
            if perp.length_squared() > 1e-5 {
                return perp.normalize();
            }
        }
    }
    V::Z.cross(axis).try_normalize().unwrap_or(V::X)
}
pub fn adjacency(n: usize, bonds: &[[usize; 2]]) -> Vec<Vec<usize>> {
    let mut out = vec![vec![]; n];
    for &[a, b] in bonds {
        out[a].push(b);
        out[b].push(a);
    }
    out
}

// Aromatic bonds have one solid lane and one short dashed lane. A thin
// connector means connectivity only when the source omitted the order.
pub fn bond(
    m: &mut Mesh,
    [a, b]: [V; 2],
    colors: [V; 2],
    r: f32,
    order: Order,
    offset: V,
    sides: u32,
) {
    let mut segment = |shift: f32, width: f32, lo: f32, hi: f32| {
        let delta = offset * (shift * r);
        for (from, to, c) in [(lo, hi.min(0.5), colors[0]), (lo.max(0.5), hi, colors[1])] {
            if to > from {
                m.tube(
                    a.lerp(b, from) + delta,
                    a.lerp(b, to) + delta,
                    r * width,
                    c,
                    sides,
                );
            }
        }
    };
    match order {
        Order::Single => segment(0., 1., 0., 1.),
        Order::Unknown => segment(0., 0.70, 0., 1.),
        Order::Double => {
            for s in [-0.67, 0.67] {
                segment(s, 0.46, 0., 1.);
            }
        }
        Order::Triple => {
            for s in [-0.91, 0., 0.91] {
                segment(s, 0.32, 0., 1.);
            }
        }
        Order::Aromatic => {
            segment(-0.57, 0.52, 0., 1.);
            for idx in 0..3 {
                let start = 0.16 + idx as f32 * 0.26;
                segment(0.67, 0.35, start, start + 0.16);
            }
        }
    }
}

impl Molecule {
    pub fn draw_bonds(
        &self,
        m: &mut Mesh,
        xyz: &[V],
        colors: &[V],
        r: f32,
        tint: Option<V>,
        stretch: bool,
    ) {
        if stretch {
            for &(i,h) in &self.modeled {
                let color=V::splat(0.92);
                m.cylinder(xyz[i],h,0.065,color);
                m.sphere(h,0.13,color);
            }
        }
        let neighbors = if self.topology.orders.is_empty() {
            vec![]
        } else {
            adjacency(xyz.len(), &self.bonds)
        };
        for (id, &edge @ [i, j]) in self.bonds.iter().enumerate() {
            let order = self.topology.order(id);
            let penalty = self
                .stretch
                .get(id)
                .copied()
                .filter(|p| stretch && p.is_finite());
            let ink = penalty
                .map(stretch_color)
                .or_else(|| self.axes.get(id).copied().flatten().filter(|_|stretch))
                .or(tint)
                .map(|c| [c, c])
                .unwrap_or_else(|| [colors[i], colors[j]]);
            let offset = if matches!(order, Order::Single | Order::Unknown) {
                V::ZERO
            } else {
                perpendicular(xyz, edge, &neighbors)
            };
            bond(
                m,
                [xyz[i], xyz[j]],
                ink,
                if penalty.is_some() { 0.188 } else { r },
                order,
                offset,
                16,
            );
        }
    }
    pub fn inspect_topology(&self, ui: &mut eframe::egui::Ui) {
        crate::small(ui, self.topology_note());
        ui.collapsing("Atom labels and bond orders",|ui|{
            crate::small(ui,"Source atom numbers start at 1. Stereo tags refer to the source graph. Hybridization requires a checked assignment.");
            for (i,a) in self.symbols.iter().enumerate(){
                ui.label(format!("{} {}   ·   {}",i+1,mesh::symbol(a),self.topology.atom(i)));
            }
            for (id,&[a,b]) in self.bonds.iter().enumerate(){
                let mut text=format!("{} – {}   ·   {}",a+1,b+1,self.topology.order(id).name());
                if let Some(pair)=self.topology.stereo.get(id) {
                    for flag in pair {
                        if !matches!(flag.as_str(),""|"STEREONONE"|"NONE"){
                            text.push_str("   ·   ");
                            text.push_str(flag);
                        }
                    }
                }
                ui.label(text);
            }
        });
    }
    pub fn topology_note(&self) -> &'static str {
        if self.bonds.is_empty() {
            "No supplied bonds"
        } else if self.topology.orders.len() != self.bonds.len()
            || self.topology.orders.contains(&Order::Unknown)
        {
            "Thin links show connectivity only · some bond orders unavailable"
        } else if self.topology.orders.contains(&Order::Aromatic) {
            "Supplied bond orders · solid and dashed pairs are aromatic"
        } else {
            "Supplied bond orders"
        }
    }
}
