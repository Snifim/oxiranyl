//! Display-only annotations. No orders are inferred from distances or MMFF parameters.
use crate::{
    data::Molecule,
    mesh::{self, list, Mesh},
    J,
};
use glam::Vec3 as V;
use std::collections::{BTreeMap, VecDeque};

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

/// Keep display adjacency separate from source neighbor and stereo order.
pub struct BondLayout {
    neighbors: Vec<Vec<usize>>,
    aromatic: BTreeMap<usize, Vec<usize>>,
}

impl BondLayout {
    pub fn new(n: usize, edges: impl IntoIterator<Item = ([usize; 2], Order)>) -> Self {
        let mut neighbors = vec![vec![]; n];
        let mut aromatic = BTreeMap::<usize, Vec<usize>>::new();
        for ([a, b], order) in edges {
            for (u, v) in [(a, b), (b, a)] {
                if u >= n || v >= n { continue; }
                neighbors[u].push(v);
                if order == Order::Aromatic {
                    aromatic.entry(u).or_default().push(v);
                }
            }
        }
        for adjacent in aromatic.values_mut() {
            adjacent.sort_unstable();
        }
        Self { neighbors, aromatic }
    }

    pub fn from_topology(n: usize, bonds: &[[usize; 2]], topology: &Topology) -> Self {
        let edges = bonds.iter().enumerate().map(|(id, &edge)| (edge, topology.order(id)));
        Self::new(n, edges)
    }

    // Find the shortest aromatic return path excluding the bond being drawn.
    // Canonical endpoints and sorted neighbors break ties on fused rings.
    // Only the small aromatic component is visited, even in a full complex.
    fn inward(&self, points: &[V], [a, b]: [usize; 2]) -> Option<V> {
        let (start, end) = (a.min(b), a.max(b));
        let axis = (points[end] - points[start]).try_normalize()?;
        let mut queue = VecDeque::from([start]);
        let mut parent = BTreeMap::from([(start, start)]);
        while let Some(u) = queue.pop_front() {
            for &v in self.aromatic.get(&u)? {
                if (u == start && v == end) || v >= points.len() || parent.contains_key(&v) {
                    continue;
                }
                if v == end {
                    // Sum relative coordinates to avoid cancellation at large
                    // world offsets. Endpoints project to zero on this axis.
                    let mut delta = V::ZERO;
                    let mut k = u;
                    while k != start {
                        delta += points[k] - points[start];
                        k = parent[&k];
                    }
                    let side = delta.reject_from_normalized(axis);
                    return (side.length_squared() > 1e-6).then(|| side.normalize());
                }
                parent.insert(v, u);
                queue.push_back(v);
            }
        }
        None
    }

    pub fn offset(&self, points: &[V], edge @ [i, j]: [usize; 2], order: Order) -> V {
        if i >= points.len().min(self.neighbors.len()) || j >= points.len().min(self.neighbors.len()) { return V::ZERO; }
        match order {
            Order::Single | Order::Unknown => return V::ZERO,
            Order::Aromatic => return self.inward(points, edge).unwrap_or(V::ZERO),
            Order::Double | Order::Triple => {}
        }
        // Double and triple lanes are symmetric about the atom axis.
        let axis = (points[j] - points[i]).normalize_or_zero();
        for (u, v) in [(i, j), (j, i)] {
            for &other in &self.neighbors[u] {
                if other == v || other >= points.len() {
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
    bond_lanes(m,[a,b],colors,r,order,offset,sides,[false;2]);
}

// Mark each half independently even for dashed and multiple bonds.
// The tag does not depend on the user's current color or camera.
fn bond_lanes(m: &mut Mesh, [a,b]: [V;2], colors:[V;2], r:f32, order:Order,
              offset:V, sides:u32, carbon:[bool;2]) {
    let mut segment = |shift: f32, width: f32, lo: f32, hi: f32| {
        let delta = offset * (shift * r);
        for (half, (from, to, c)) in [(lo, hi.min(0.5), colors[0]), (lo.max(0.5), hi, colors[1])].into_iter().enumerate() {
            if to > from {
                let start = m.v.len();
                m.tube(
                    a.lerp(b, from) + delta,
                    a.lerp(b, to) + delta,
                    r * width,
                    c,
                    sides,
                );
                if carbon[half] { m.mark_carbon(start); }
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
            segment(0., 0.52, 0., 1.);
            // An incomplete or collapsed cycle has no reliable inner side.
            if offset == V::ZERO {
                return;
            }
            for idx in 0..3 {
                let start = 0.16 + idx as f32 * 0.26;
                segment(1.24, 0.35, start, start + 0.16);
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
        self.draw_bond_colors(m,xyz,colors,r,tint,stretch,false);
    }
    pub(crate) fn draw_bond_colors(&self, m: &mut Mesh, xyz:&[V], colors:&[V],
        r:f32, tint:Option<V>, stretch:bool, ordinary:bool) {
        if stretch {
            for &(i,h) in &self.modeled {
                let color=V::splat(0.92);
                m.cylinder(xyz[i],h,0.065,color);
                m.sphere(h,0.13,color);
            }
        }
        let layout = (!self.topology.orders.is_empty()).then(||
            BondLayout::from_topology(xyz.len(), &self.bonds, &self.topology)
        );
        for (id, &edge @ [i, j]) in self.bonds.iter().enumerate() {
            let order = self.topology.order(id);
            let penalty = self
                .stretch
                .get(id)
                .copied()
                .filter(|p| stretch && p.is_finite());
            let override_color = penalty
                .map(stretch_color)
                .or_else(|| self.axes.get(id).copied().flatten().filter(|_|stretch))
                .or(tint);
            let carbon = edge.map(|k| ordinary && override_color.is_none() && mesh::symbol(&self.symbols[k]) == "C");
            let ink = override_color.map(|c| [c,c])
                .unwrap_or_else(|| [colors[i], colors[j]]);
            let offset = layout.as_ref().map_or(V::ZERO, |l| l.offset(xyz, edge, order));
            bond_lanes(
                m,
                [xyz[i], xyz[j]],
                ink,
                if penalty.is_some() { 0.188 } else { r },
                order,
                offset,
                16,
                carbon,
            );
        }
    }
    pub fn inspect_topology(&self, ui: &mut eframe::egui::Ui) {
        crate::small(ui, self.topology_note());
        ui.collapsing("Atom labels and bond orders",|ui|{
            crate::small(ui,"Displayed atom numbers start at 1. Stereo tags refer to the source graph. Hybridization requires a checked assignment.");
            if self.topology.orders.contains(&Order::Aromatic) {
                crate::small(ui,"Aromatic dashes face the ring interior. An incomplete or collapsed ring can show only its central link.");
            }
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

#[test]
fn shared_aromatic_edge_uses_a_stable_cycle_and_needs_complete_coordinates() {
    let xyz = [V::ZERO,V::X,V::X+V::Y,V::Y,V::X-V::Y,-V::Y];
    let edges = [[0,1],[1,4],[4,5],[5,0],[1,2],[2,3],[3,0]];
    let a = BondLayout::new(6,edges.map(|e|(e,Order::Aromatic)));
    let b = BondLayout::new(6,edges.into_iter().rev().map(|[u,v]|([v,u],Order::Aromatic)));
    assert_eq!(a.offset(&xyz,[0,1],Order::Aromatic),V::Y);
    assert_eq!(b.offset(&xyz,[1,0],Order::Aromatic),V::Y);
    for n in 0..4 {
        assert_eq!(a.offset(&xyz[..n],[0,1],Order::Aromatic),V::ZERO);
    }
    assert_eq!(a.offset(&[V::ZERO;6],[0,1],Order::Aromatic),V::ZERO);
}
