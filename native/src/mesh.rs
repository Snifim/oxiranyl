use crate::compute::Engine;
use glam::Vec3 as V;
use serde_json::Value;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Zeroable, bytemuck::Pod)]
pub struct Vertex {
    p: V,
    n: V,
    c: V,
    layer: f32,
    occlusion: f32,
}
#[derive(Default)]
pub struct Mesh {
    pub v: Vec<Vertex>,
    pub idx: Vec<u32>,
}
// A compact copy of the display envelope. The front plane can be sampled on
// the GPU while rotating or scrolling, without rebuilding the surface mesh.
const SURFACE_ISO: f32 = 0.31640625; // (3/4)^4
pub struct Envelope {
    pub center: V,
    pub side: f32,
    pub n: usize,
    pub texels: Vec<u8>,
}
impl Envelope {
    fn new(grid: &[f32], center: V, h: f32, n: usize) -> Self {
        debug_assert_eq!(grid.len(), n * n * n);
        // Half intensity is the same isovalue used by surface_nets.
        let texels = grid
            .iter()
            .map(|v| (v * (127.5 / SURFACE_ISO)).round() as u8)
            .collect();
        Self {
            center,
            side: (n - 1) as f32 * h,
            n,
            texels,
        }
    }
}
pub const GOLD: V = V::new(1., 0.59, 0.095);
pub const TEAL: V = V::new(0.04, 0.71, 0.63);
pub const VIOLET: V = V::new(0.59, 0.32, 1.);
/// AutoDock atom types in the pose files and ordinary element symbols.
pub fn symbol(atom_type:&str)->&str{
    match atom_type {
        "A"=>"C", "NA"|"NS"=>"N", "OA"|"OS"=>"O", "SA"=>"S", "HD"|"HS"=>"H",
        other=>other,
    }
}
pub fn atom_color(atom_type:&str)->V{
    match symbol(atom_type){
        "C"=>V::new(0.59,0.63,0.69),
        "P"=>V::new(1.,0.5,0.03),
        "Br"=>V::new(0.68,0.21,0.08),
        "I"=>V::new(0.56,0.26,0.87),
        s=>element(s,VIOLET)
    }
}
#[test]
fn carbon_and_heteroatom_color_do_not_depend_on_pose(){
    for (a,b) in [("A","C"),("OA","O"),("NA","N"),("SA","S"),("HD","H")]{
        assert_eq!(atom_color(a),atom_color(b));
    }
    assert_ne!(atom_color("O"),atom_color("N"));
    assert_ne!(atom_color("C"),atom_color("O"));
}
#[test]
fn only_ordinary_ligand_carbons_carry_the_custom_color_flag() {
    use crate::data::Molecule;
    let mut mol=Molecule{ symbols: vec!["A".into(),"OA".into()],xyz:vec![V::ZERO, V::X*2.],
        bonds:vec![[0,1]],..Default::default()};
    let mut plain=Mesh::default();
    mol.draw_tinted(&mut plain,false,false,None);
    let tagged=|v:&Vertex|v.occlusion>0.5;
    assert!(plain.v.iter().any(|v|tagged(v)&&v.p.x>=0.99));
    assert!(plain.v.iter().all(|v|if v.p.x<0.99{tagged(v)}else{v.p.x<=1.01 || !tagged(v)}));
    let mut tint=Mesh::default();
    mol.draw_tinted(&mut tint,false,false,Some(V::Y));
    assert_eq!(tint.idx,plain.idx);
    assert!(tint.v.iter().zip(&plain.v).all(|(a,b)|a.p==b.p&&!tagged(a)));
    mol.draw_tinted(&mut tint,true,false,None);
    mol.draw_pose(&mut tint,false,V::X,true);
    assert!(!tint.v.iter().any(tagged));
    for penalty in [f32::NAN,1.] {
        mol.stretch=vec![penalty];
        mol.axes=vec![Some(V::Y)];
        let mut marked=Mesh::default();
        mol.draw_tinted(&mut marked,false,false,None);
        assert!(marked.v.iter().filter(|v|tagged(v)).all(|v|v.p.x<0.3));
    }
}

pub fn element(sym: &str, base: V) -> V {
    match sym {
        "N" | "NA" => V::new(0.23, 0.42, 1.),
        "O" | "OA" => V::new(1., 0.19, 0.2),
        "S" | "SA" => V::new(1., 0.82, 0.1),
        "F" => V::new(0.48, 0.91, 0.70),
        "Cl" => V::new(0.3, 0.83, 0.38),
        "Br" => V::new(0.68, 0.21, 0.08),
        "I" => V::new(0.56, 0.26, 0.87),
        "P" => V::new(1., 0.5, 0.03),
        "H" => V::splat(0.94),
        _ => base,
    }
}
pub fn vec3(a: &Value) -> V {
    V::from_array(std::array::from_fn(|i| a[i].as_f64().unwrap() as f32))
}
pub fn list(a: &Value) -> &[Value] {
    a.as_array().map(Vec::as_slice).unwrap_or_default()
}
impl Mesh {
    // The receptor wires have their own depth pass and opacity uniform.
    pub fn mark_wire_carbon(&mut self, from: usize) {
        // Wires use the same flag as ligand carbon, in a separate draw layer.
        self.mark_carbon(from);
    }
    pub(crate) fn mark_carbon(&mut self, from: usize) {
        for v in &mut self.v[from..] { v.occlusion = 1.; }
    }
    pub fn mark_wires(&mut self) {
        for v in &mut self.v {
            v.layer = 2.;
        }
    }
    fn point(&mut self, p: V, n: V, c: V, layer: f32) -> u32 {
        let id = self.v.len() as u32;
        self.v.push(Vertex {
            p,
            n,
            c,
            layer,
            occlusion: 0.,
        });
        id
    }
    fn quad(&mut self, a: u32, b: u32, c: u32, d: u32) {
        self.idx.extend([a, b, c, a, c, d])
    }
    pub fn sphere(&mut self, p: V, r: f32, c: V) {
        self.ball(p,r,c,14,20)
    }
    pub fn ball(&mut self,p: V,r:f32,c:V,rings:u32,segments:u32) {
        let mut prev = 0;
        for j in 0..=rings {
            let (s, t) = (std::f32::consts::PI * j as f32 / rings as f32).sin_cos();
            for i in 0..=segments {
                let (a, b) = (std::f32::consts::TAU * i as f32 / segments as f32).sin_cos();
                let n = V::new(s * a, s * b, t);
                let k = self.point(p + n * r, n, c, 1.);
                if i > 0 && j > 0 {
                    self.quad(k - segments - 1, prev - segments - 1, prev, k)
                }
                prev = k;
            }
        }
    }
    pub fn cylinder(&mut self, a: V, b: V, r: f32, c: V) {
        self.tube(a,b,r,c,16);
    }
    pub fn tube(&mut self, a: V, b: V, r: f32, c: V, sides: u32) {
        if a.distance_squared(b) < 1e-9 {
            return;
        }
        let axis = (a - b).normalize();
        let (u, v) = axis.any_orthonormal_pair();
        for j in 0..=sides {
            let (s, t) = (std::f32::consts::TAU * j as f32 / sides as f32).sin_cos();
            let normal = u * s + v * t;
            let k = self.point(a + normal * r, normal, c, 1.);
            self.point(b + normal * r, normal, c, 1.);
            if j > 0 {
                self.quad(k - 2, k - 1, k + 1, k)
            }
        }
    }
    pub fn dash(&mut self, a: V, b: V) {
        self.dash_tint(a,b,VIOLET)
    }
    pub fn dash_tint(&mut self, a: V, b: V, color:V) {
        let n = (a.distance(b) * 1.4).ceil().max(1.);
        for i in 0..n as usize {
            self.cylinder(
                a.lerp(b, i as f32 / n),
                a.lerp(b, (i as f32 + 0.55) / n),
                0.074,
                color,
            )
        }
    }
}
#[derive(Default)]
pub struct Protein {
    pub atoms: Vec<(V, f32)>,
    pub(crate) chain: Vec<(V, V, char, usize)>,
    pub center: V,
    pub extent: f32,
}
impl Protein {
    pub fn read(rows: &Value, ranges: &Value) -> Self {
        let mut s = Self::default();
        let mut prev = ("", -999);
        let mut segment = 0;
        let (mut low, mut high) = (V::splat(f32::MAX), V::splat(f32::MIN));
        for row in list(rows) {
            let aa = list(row);
            let chain = aa[0].as_str().unwrap();
            let num = aa[1].as_i64().unwrap();
            let xyz = |i: usize| {
                V::from_array(std::array::from_fn(|k| {
                    aa[i * 3 + k + 3].as_f64().unwrap() as f32 * 0.001
                }))
            };
            let mut kind = 'L';
            for r in list(ranges) {
                if r[0] == chain && r[1].as_i64().unwrap() <= num && r[2].as_i64().unwrap() >= num {
                    kind = r[3].as_str().unwrap().chars().next().unwrap();
                    break;
                }
            }
            if prev != (chain, num - 1)
                || s.chain.last().is_some_and(|a| a.0.distance(xyz(1)) > 4.4)
            {
                segment += 1
            }
            prev = (chain, num);
            s.chain.push((xyz(1), xyz(3) - xyz(2), kind, segment));
            let imported;
            let symbols = if let Some(s) = aa[2].as_str() {
                s
            } else {
                imported = list(&aa[2])
                    .iter()
                    .map(|a| a.as_str().unwrap().chars().next().unwrap())
                    .collect::<String>();
                &imported
            };
            for (i, sym) in symbols.chars().enumerate() {
                let p = xyz(i);
                low = low.min(p);
                high = high.max(p);
                s.atoms
                    .push((p, crate::sterics::display_radius(sym).unwrap_or(1.70)));
            }
        }
        s.center = (high + low) * 0.5;
        s.extent = s
            .atoms
            .iter()
            .map(|a| s.center.distance(a.0))
            .fold(0., f32::max)
            + 5.;
        s
    }
    pub fn ribbon(&self, center: V, full: bool) -> Mesh {
        self.backbone(center, full, false)
    }
    pub fn backbone(&self, center: V, full: bool, tubes: bool) -> Mesh {
        let sides = if tubes { 12u32 } else { 6 };
        let mut transported = V::ZERO;
        let mut m = Mesh::default();
        let mut last_dir = V::ZERO;
        let mut joined = false;
        for i in 0..self.chain.len().saturating_sub(1) {
            let (p, o, kind, id) = self.chain[i];
            let q = self.chain[i + 1].0;
            if self.chain[i + 1].3 != id || (!full && p.distance(center) > 25.) {
                joined = false;
                last_dir = V::ZERO;
                continue;
            }
            let at = |d: isize| {
                self.chain
                    .get(i.wrapping_add_signed(d))
                    .filter(|r| r.3 == id)
                    .map(|r| r.0)
                    .unwrap_or(if d < 0 { p } else { q })
            };
            let mut dir = if kind == 'H' {
                at(2) - at(-2) + (q - at(-1)) * 0.35
            } else {
                o
            }
            .normalize_or_zero();
            if last_dir.dot(dir) < 0. {
                dir = -dir
            }
            if last_dir == V::ZERO {
                last_dir = dir
            }
            let color = [
                V::new(0.35, 0.63, 0.91),
                V::new(0.40, 0.76, 0.73),
                V::new(0.63, 0.58, 0.87),
                V::new(0.49, 0.68, 0.78),
            ][id % 4];
            let steps = if full { 5 } else { 10 };
            for j in 0..steps {
                let t = j as f32 / steps as f32;
                let b = 1. - t;
                let a = at(-1);
                let d = at(2);
                let point = (b * b * b * a
                    + (4. - 6. * t * t + 3. * t * t * t) * p
                    + (4. - 6. * b * b + 3. * b * b * b) * q
                    + t * t * t * d)
                    / 6.;
                let tangent = (-3. * b * b * a
                    + (-12. * t + 9. * t * t) * p
                    + (12. * b - 9. * b * b) * q
                    + 3. * t * t * d)
                    .normalize_or_zero();
                if tangent == V::ZERO {
                    joined = false;
                    continue;
                }
                // Parallel-transport the previous radial axis along the Cα spline.
                // The tube must stay round even when carbonyls align with the path.
                let guide = if tubes && joined { transported } else { last_dir.lerp(dir, t) };
                let cross = tangent.cross(guide);
                let normal = if cross.length_squared() < 1e-10 {
                    tangent.any_orthonormal_vector()
                } else { cross.normalize() };
                let across = normal.cross(tangent);
                transported = across;
                let width = if tubes { 0.34 } else { match kind {
                    'E' if self.chain[i + 1].2 != 'E' => 1.75 * b + 0.05,
                    'H' => 1.16,
                    'E' => 1.,
                    _ => 0.17,
                }};
                let height = if tubes { width } else { 0.15 };
                for side in 0..=sides {
                    let (s, c) = (std::f32::consts::TAU * side as f32 / sides as f32).sin_cos();
                    let k = m.point(
                        point + width * c * across + s * height * normal,
                        (normal * s * width + across * c * height).normalize_or_zero(),
                        color,
                        0.1,
                    );
                    if joined && side > 0 {
                        m.quad(k - sides - 2, k - sides - 1, k, k - 1)
                    }
                }
                joined = true;
            }
            last_dir = dir;
        }
        m
    }
    pub fn surface(&self, center: V, full: bool, gpu: Option<&Engine>) -> (Mesh, Envelope, String) {
        let n = if full { 160usize } else { 112 };
        let h = if full {
            2. * self.extent / (n - 1) as f32
        } else {
            0.38
        };
        let origin = center - V::splat((n - 1) as f32 * h * 0.5);
        let atoms: Vec<_> = self
            .atoms
            .iter()
            .filter(|a| full || a.0.distance(center) < 19.)
            .map(|(p, r)| ((*p - origin) / h).extend(*r).to_array())
            .collect();
        let build = |grid: &[f32], label| {
            let mut mesh = surface_nets(grid, origin, h, n);
            shade_surface(&mut mesh, grid, origin, h, n);
            (mesh, Envelope::new(grid, center, h, n), label)
        };
        let label = match gpu.map(|g| g.density(&atoms, n as u32, h)) {
            Some(Ok(grid)) => return build(&grid, crate::compute::BACKEND.into()),
            Some(Err(e)) => format!("CPU fallback · {e}"),
            _ => "CPU".into(),
        };
        build(&density_cpu(&atoms, n, h), label)
    }
}
fn density_cpu(a: &[[f32; 4]], n: usize, h: f32) -> Vec<f32> {
    let mut g = vec![0.; n * n * n];
    for &[x, y, z, r] in a {
        let r = 2. * r / h;
        let span = |q: f32| ((q - r) as usize)..=((q + r) as usize).min(n - 1);
        for k in span(z) {
            for j in span(y) {
                for i in span(x) {
                    let d = V::new(i as f32 - x, j as f32 - y, k as f32 - z);
                    let w = (1. - d.length_squared() / (r * r)).max(0.);
                    g[i + n * (j + n * k)] += w * w * w * w;
                }
            }
        }
    }
    g
}
// One vertex per crossed cell. Join the four incident cells for each crossed edge.
pub fn probe_mesh(grid: &[f32], center: V, cutoff: f32) -> Mesh {
    if grid.len() != 55 * 55 * 55 {
        return Mesh::default();
    }
    let f: Vec<_> = grid
        .iter()
        .map(|&value| SURFACE_ISO + cutoff - value)
        .collect();
    let mut mesh = surface_nets(&f, center - V::splat(27. * 0.375), 0.375, 55);
    for v in &mut mesh.v {
        v.c = V::new(0.10, 0.80, 0.73);
        v.layer = 0.3;
    }
    mesh
}
// Smooth only normals across shared edges. Never move vertices or change
// the isovalue. Estimate local ambient occlusion from the same display grid.
fn shade_surface(mesh: &mut Mesh, field: &[f32], origin: V, h: f32, n: usize) {
    let mut normals: Vec<_> = mesh.v.iter().map(|v| v.n * 3.).collect();
    for tri in mesh.idx.chunks_exact(3) {
        for j in 0..3 {
            let (a, b) = (tri[j] as usize, tri[(j + 1) % 3] as usize);
            if mesh.v[a].n.dot(mesh.v[b].n) > 0.35 {
                normals[a] += mesh.v[b].n;
                normals[b] += mesh.v[a].n;
            }
        }
    }
    let directions: [V; 24] = std::array::from_fn(|i| {
        let z = (i as f32 + 0.5) / 12. - 1.;
        let (sin, cos) = (i as f32 * 2.3999631).sin_cos();
        let r = (1. - z * z).sqrt();
        V::new(r * cos, r * sin, z)
    });
    for (v, normal) in mesh.v.iter_mut().zip(normals) {
        v.n = normal.normalize_or_zero();
        let mut total = 0.;
        let mut blocked = 0.;
        for dir in directions {
            let weight = v.n.dot(dir);
            if weight <= 0. {
                continue;
            }
            total += weight;
            for distance in [2.4, 4.8] {
                let q = ((v.p - origin + distance * dir) / h).round();
                if q.min_element() >= 0. && q.max_element() < n as f32 {
                    let [x, y, z] = q.as_uvec3().to_array().map(|v| v as usize);
                    let density = field[x + n * (y + n * z)];
                    blocked += weight * 0.5 * (density / SURFACE_ISO).clamp(0., 1.);
                }
            }
        }
        v.occlusion = (blocked / total.max(0.001)).clamp(0., 1.);
    }
}

#[test]
fn surface_shading_only_changes_normals_and_ambient_shadow() {
    let grid = density_cpu(&[[11., 16., 16., 1.7], [21., 16., 16., 1.7]], 32, 0.4);
    let mut mesh = surface_nets(&grid, V::ZERO, 0.4, 32);
    let before: Vec<_> = mesh.v.iter().map(|v| v.p).collect();
    shade_surface(&mut mesh, &grid, V::ZERO, 0.4, 32);
    assert!(mesh
        .v
        .iter()
        .zip(before)
        .all(|(v, p)| v.p == p && v.n.is_finite() && (0.0..=1.).contains(&v.occlusion)));
    assert!(mesh.v.iter().any(|v| v.occlusion > 0.1));
    assert!(mesh.v.iter().any(|v| v.occlusion < 0.01));
}
fn surface_nets(field: &[f32], origin: V, h: f32, n: usize) -> Mesh {
    let mut m = Mesh::default();
    let mut ids = vec![u32::MAX; field.len()];
    let step = [1, n, n * n];
    let offsets = [0, 1, n, n + 1, n * n, n * n + 1, n * n + n, n * n + n + 1];
    let iso = SURFACE_ISO;
    for z in 0..n - 1 {
        for y in 0..n - 1 {
            for x in 0..n - 1 {
                let i = x + n * (y + n * z);
                let a = offsets.map(|s| field[i + s] - iso);
                if a.iter().all(|&v| v >= 0.) || a.iter().all(|&v| v < 0.) {
                    continue;
                }
                let mut p = V::ZERO;
                let mut count = 0.;
                let mut normal = V::ZERO;
                for k in 0..3 {
                    let bit = 1 << k;
                    for j in 0..8 {
                        if j & bit != 0 {
                            continue;
                        }
                        let (u, v) = (a[j], a[j + bit]);
                        normal[k] += u - v;
                        if (u >= 0.) != (v >= 0.) {
                            p += V::new(
                                (j & 1) as f32,
                                ((j >> 1) & 1) as f32,
                                ((j >> 2) & 1) as f32,
                            );
                            p[k] += u / (u - v);
                            count += 1.;
                        }
                    }
                }
                let world = origin + (V::new(x as f32, y as f32, z as f32) + p / count) * h;
                ids[i] = m.point(
                    world,
                    normal.normalize_or_zero(),
                    V::new(0.79, 0.84, 0.91),
                    0.,
                );
                if x * y * z > 0 {
                    for k in 0..3 {
                        if (a[0] >= 0.) == (a[1 << k] >= 0.) {
                            continue;
                        }
                        let (u, v) = (step[(k + 1) % 3], step[(k + 2) % 3]);
                        m.quad(ids[i], ids[i - u], ids[i - u - v], ids[i - v]);
                    }
                }
            }
        }
    }
    m
}
#[test]
fn cut_face_matches_shell_threshold_and_world_bounds() {
    let n = 25;
    let h = 0.25;
    let center = V::new(2., 5., -1.);
    let grid = density_cpu(&[[12., 12., 12., 1.75]], n, h);
    let envelope = Envelope::new(&grid, center, h, n);
    assert_eq!(envelope.side, 6.);
    assert_eq!(envelope.center, center);
    assert_eq!(envelope.texels.len(), grid.len());
    for (value, byte) in grid.iter().zip(envelope.texels) {
        assert_eq!(*value >= SURFACE_ISO, byte >= 128);
    }
}

#[test]
fn single_atom_surface() {
    let n = 24;
    let g = density_cpu(&[[12., 12., 12., 1.7]], n, 0.25);
    let m = surface_nets(&g, V::splat(-3.), 0.25, n);
    assert!(m.idx.len() > 1000 && m.idx.iter().all(|&i| (i as usize) < m.v.len()));
    assert!(m
        .v
        .iter()
        .all(|v| (v.p.length() - 1.7).abs() < 0.05 && v.n.dot(v.p) > 1.5));
}

#[test]
#[ignore = "requires a hardware compute device"]
pub(crate) fn gpu_density_matches_cpu() {
    let positions: Vec<_> = (0..4096)
        .map(|i| {
            [
                (i % 16) as f32 * 3.3 - 1.2,
                ((i / 16) % 16) as f32 * 3.4,
                (i / 256) as f32 * 3.7 + 0.1,
                if i % 2 == 0 { 1.7 } else { 1.52 },
            ]
        })
        .collect();
    let cpu = density_cpu(&positions, 56, 0.38);
    let engine = Engine::new().unwrap();
    let gpu = engine.density(&positions, 56, 0.38).unwrap();
    let mut err = 0f32;
    for (x, y) in cpu.iter().zip(gpu.iter()) {
        assert!(y.is_finite());
        err = err.max((x - y).abs());
    }
    println!("Max absolute field error {err} across {} points", gpu.len());
    assert!(err < 0.0001);
}

#[cfg(test)]
mod display_tests {
    use super::*;
    use crate::{
        chemistry::{self, Order},
        data::{read_mols, Molecule},
    };
    use serde_json::json;

    #[test]
    fn imatinib_aromatic_dashes_face_inward_in_the_docking_mesh() {
        // Inspect the rendered vertices of the saved drawing, including the
        // methyl-substituted edge (1, 2). No preparation or docking.
        let mut saved = crate::data::json(include_str!("../data/docking.json"));
        let graph = crate::data::json(include_str!("../../chemflow/imatinib-graph.json"));
        saved["results"]["ligandDisplay"] = graph;
        let xyz = &saved["results"]["runs"][0]["poses"][0]["xyz"];
        let mol = Molecule::from(&saved["results"], xyz);
        for ring in [
            [1, 2, 3, 4, 22, 23],
            [8, 9, 10, 11, 20, 21],
            [25, 26, 27, 28, 29, 36],
            [30, 31, 32, 33, 34, 35],
        ] {
            let center = ring.iter().map(|&i| mol.xyz[i]).sum::<V>() / 6.;
            let mut mesh = Mesh::default();
            mol.draw_bonds(&mut mesh, &mol.xyz, &[], 0.165, Some(GOLD), false);
            let mut checked = 0;
            // Each tube has two vertices per side including the closing seam.
            let mut tubes = mesh.v.chunks_exact(2 * (16 + 1));
            for (id, &[i, j]) in mol.bonds.iter().enumerate() {
                let order = mol.topology.order(id);
                let count = match order {
                    Order::Single | Order::Unknown => 2,
                    Order::Double => 4,
                    Order::Triple | Order::Aromatic => 6,
                };
                let parts = tubes.by_ref().take(count).collect::<Vec<_>>();
                assert_eq!(parts.len(), count);
                if order == Order::Aromatic && ring.contains(&i) && ring.contains(&j) {
                    let a = mol.xyz[i];
                    let axis = (mol.xyz[j] - a).normalize();
                    let inward = (center - a).reject_from_normalized(axis).normalize();
                    for p in parts[2..].iter().flat_map(|part| part.iter()) {
                        assert!((p.p - a).dot(inward) > 0., "outside edge {i}–{j}");
                    }
                    checked += 1;
                }
            }
            assert_eq!(checked, 6);
            assert!(tubes.next().is_none());
            assert!(tubes.remainder().is_empty());
        }
    }

    #[test]
    fn lane_geometry_is_distinct_and_stays_in_the_drawing_plane() {
        let a = V::ZERO;
        let b = V::X * 1.5;
        let mut sizes = vec![];
        for order in [Order::Single, Order::Double, Order::Triple, Order::Aromatic] {
            let mut mesh = Mesh::default();
            chemistry::bond(&mut mesh, [a, b], [GOLD, TEAL], 0.16, order, V::Y, 16);
            assert!(mesh
                .v
                .iter()
                .all(|p| p.p.is_finite() && p.p.z.abs() <= 0.161));
            assert!(mesh.v.iter().any(|p| p.c == TEAL) && mesh.v.iter().any(|p| p.c == GOLD));
            assert!(mesh.idx.iter().all(|&i| (i as usize) < mesh.v.len()));
            sizes.push(mesh.idx.len());
        }
        assert_eq!(sizes, [96 * 2, 96 * 4, 96 * 6, 96 * 6]);
        let mut aromatic = Mesh::default();
        chemistry::bond(
            &mut aromatic,
            [a, b],
            [GOLD; 2],
            0.16,
            Order::Aromatic,
            V::Y,
            16,
        );
        assert!(aromatic
            .v
            .iter()
            .any(|p| p.p.y > 0. && p.p.x > 0.2 && p.p.x < 0.3));
    }

    #[test]
    fn mmff_is_an_overlay_not_an_order_and_keeps_marks_across_styles() {
        let source =
            json!({"atoms":["C","N","O","C"],"bonds":[[0,1,2.0,1.4],[1,2,3.0,1.3],[2,3,1.5,1.2]]});
        let points = json!([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]]);
        let mut mol = Molecule::from(&source, &points);
        assert!(mol.topology.orders.is_empty());
        // Fixed display values only. Never call a force field.
        mol.stretch = vec![0., 1.5, 3.];
        mol.marker = Some((V::X, V::Y));
        mol.guides.push((V::ZERO, V::Z));
        let original = mol.clone();
        for mode in 0..4 {
            let mut mesh = Mesh::default();
            match mode {
                0 => mol.draw_tinted(&mut mesh, false, true, None),
                1 => crate::pocket::wire::ligand(&mut mesh, &mol, true),
                2 => mol.draw_pose(&mut mesh, false, V::X, true),
                _ => mol.draw_tinted(&mut mesh, false, true, Some(V::Y)),
            }
            for value in &original.stretch {
                let color = chemistry::stretch_color(*value);
                assert!(mesh.v.iter().any(|p| p.c == color));
            }
            assert!(mesh.v.iter().any(|p| p.c == V::new(1., 0.06, 0.55)));
            assert_eq!(mol.xyz, original.xyz);
            assert_eq!(mol.topology, original.topology);
            assert_eq!(mol.bonds, original.bonds);
            assert_eq!(mol.stretch, original.stretch);
            assert_eq!(mol.marker, original.marker);
            assert_eq!(mol.guides, original.guides);
        }
    }

    #[test]
    fn mdl_chemical_tags_and_orders_survive_redrawing() {
        let raw = include_str!("../../examples/tutorial/Bond-orders.mol")
            .replace("  7  9  1  0", "  7  9  1  1")
            .replace("M  END", "M  CHG  1  10   1\nM  ISO  1   1  13\nM  END");
        let mol = read_mols(&raw).unwrap().remove(0);
        assert_eq!(
            mol.topology.orders,
            [Order::Aromatic; 6]
                .into_iter()
                .chain([Order::Single, Order::Double, Order::Single, Order::Triple])
                .collect::<Vec<_>>()
        );
        assert_eq!(mol.topology.stereo[8][0], "MDL stereo 1");
        assert_eq!(mol.topology.labels[9]["charge"], 1);
        assert_eq!(mol.topology.labels[0]["isotope"], 13);
        let before = mol.clone();
        let mut sizes = vec![];
        for mode in 0..3 {
            let mut mesh = Mesh::default();
            match mode {
                0 => mol.draw_tinted(&mut mesh, false, true, None),
                1 => crate::pocket::wire::ligand(&mut mesh, &mol, true),
                _ => mol.draw_pose(&mut mesh, true, V::X, false),
            }
            sizes.push(mesh.idx.len());
            assert_eq!(mol.xyz, before.xyz);
            assert_eq!(mol.topology, before.topology);
            assert_eq!(mol.bonds, before.bonds);
        }
        assert!(sizes[0] > 0 && sizes.windows(2).all(|s| s[0] == s[1]));
        assert_eq!(Order::mdl(8), Order::Unknown);
    }

    #[test]
    fn mapped_annotations_require_matching_atoms_and_endpoints() {
        let g = json!({"atoms":["O","C"],"labels":[{"charge":-1,"hybridization":"SP2"},{"charge":0}],
            "bonds":[[0,1,2.0,"STEREOE","NONE"]]});
        let mut data = json!({"review":{"ligandDisplay":g},"bonds":[[0,1]],
            "poses":[{"atoms":[["OA",[0,0,0]],["C",[1,0,0]]]}]});
        let mol = Molecule::pose(&data, 0);
        assert_eq!(mol.topology.orders, [Order::Double]);
        assert_eq!(mol.topology.atom(0), "sp² · charge -1");
        assert_eq!(mol.topology.stereo[0][0], "STEREOE");
        data["bonds"] = json!([[1, 0]]);
        assert!(Molecule::pose(&data, 0).topology.orders.is_empty());
        data["bonds"] = json!([[0, 1]]);
        data["review"]["ligandDisplay"]["atoms"][0] = json!("N");
        assert!(Molecule::pose(&data, 0).topology.labels.is_empty());
    }
}

#[test]
fn round_backbone_respects_breaks_and_parallel_guides() {
    let mut protein = Protein::default();
    for (x, segment) in [(0.,1),(3.7,1),(50.,2),(53.7,2)] {
        protein.chain.push((V::X*x, V::X, 'L', segment));
    }
    let m = protein.backbone(V::ZERO, true, true);
    assert_eq!(m.v.len(), 2*5*13);
    assert_eq!(m.idx.len(), 2*4*12*6);
    for vertex in &m.v {
        assert!(vertex.n.is_normalized() && vertex.p.is_finite());
        assert!(((vertex.p - V::X*vertex.p.x).length()-0.34).abs()<1e-5);
    }
    for tri in m.idx.chunks_exact(3) {
        let x = |k: u32| m.v[k as usize].p.x;
        assert!(tri.iter().all(|&k| (x(k)-x(tri[0])).abs()<4.));
    }
    for s in ["Br","I","F","Cl","P"] {
        assert_eq!(element(s,GOLD),atom_color(s));
        assert_ne!(element(s,GOLD),GOLD);
    }
}
