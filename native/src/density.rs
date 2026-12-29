// Display-only spatial overlap, in the unchanged receptor frame. Matches poseDensity in pocket.js.
use crate::orientations::{coordinates, limits, Comparison, Scope};
use glam::Vec3;

pub struct Volume {
    pub center: Vec3,
    pub side: f32,
    pub n: usize,
    // Interleaved occupancy and score sum, each divided by the number of poses.
    pub samples: Vec<[f32; 2]>,
}

impl Comparison<'_> {
    pub fn density_key(&self) -> u64 {
        use std::hash::{Hash,Hasher};
        let mut h=std::collections::hash_map::DefaultHasher::new();
        (self.scope as u8).hash(&mut h);
        if self.scope==Scope::Single {self.selected.hash(&mut h);}
        self.rows.hash(&mut h);
        h.finish()
    }
    pub fn volume(&self) -> Option<Volume> {
        let (low, high) = limits(&self.rows)?;
        let mut poses = Vec::new();
        for (i, row) in self.rows.iter().enumerate() {
            for (j, p) in row.iter().enumerate() {
                let include = match self.scope {
                    Scope::All => true,
                    Scope::Leaders => j == 0,
                    Scope::Single => (i, j) == self.selected,
                };
                if include {
                    let score = p["score"].as_f64()?;
                    let t = if high == low {
                        0.
                    } else {
                        (score - low) / (high - low)
                    };
                    poses.push((coordinates(p), t as f32));
                }
            }
        }
        Volume::from_poses(&poses)
    }
}

impl Volume {
    fn from_poses(poses: &[(Vec<Vec3>, f32)]) -> Option<Self> {
        const SIGMA: f32 = 0.8;
        const CUT: f32 = 3. * SIGMA;
        let points = poses.iter().flat_map(|(xyz, _)| xyz.iter().copied());
        let lo = points.clone().reduce(Vec3::min)?;
        let hi = points.reduce(Vec3::max)?;
        let center = (lo + hi) * 0.5;
        let side = (hi - lo).max_element() + 2. * CUT;
        let n = (2 * (side / 0.8).ceil() as usize + 1).min(81);
        let spacing = side / (n - 1) as f32;
        let reach = CUT / spacing;
        let mut samples = vec![[0.; 2]; n.pow(3)];
        let mut nearest = vec![0.0f32; samples.len()];
        let mut touched = Vec::new();
        for (xyz, score) in poses {
            for &point in xyz {
                let p = (point - center) / spacing + Vec3::splat((n / 2) as f32);
                let range =
                    |v: f32| (v - reach).ceil() as usize..=((v + reach) as usize).min(n - 1);
                for z in range(p.z) {
                    for y in range(p.y) {
                        for x in range(p.x) {
                            let r2 = p.distance_squared(Vec3::new(x as f32, y as f32, z as f32));
                            if r2 > reach * reach {
                                continue;
                            }
                            let i = (z * n + y) * n + x;
                            if nearest[i] == 0. {
                                touched.push(i);
                            }
                            let w = (-0.5 * r2 * (spacing / SIGMA).powi(2)).exp();
                            nearest[i] = nearest[i].max(w);
                        }
                    }
                }
            }
            // A single pose contributes once even at coincident atoms.
            for i in touched.drain(..) {
                let weight = nearest[i] / poses.len() as f32;
                samples[i][0] += weight;
                samples[i][1] += weight * score;
                nearest[i] = 0.;
            }
        }
        Some(Self {
            center,
            side,
            n,
            samples,
        })
    }

    // Two 16-bit quantities packed into filterable RGBA8. Linear decoding
    // commutes with hardware trilinear interpolation.
    pub fn texels(&self) -> Vec<u8> {
        self.samples
            .iter()
            .flatten()
            .flat_map(|v| ((v.clamp(0., 1.) * 65535.).round() as u16).to_be_bytes())
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::list;
    use serde_json::json;
    use wgpu::naga;

    #[test]
    fn validate_volume_shader() {
        let module = naga::front::wgsl::parse_str(include_str!("density.wgsl")).unwrap();
        let info = naga::valid::Validator::new(
            naga::valid::ValidationFlags::all(),
            naga::valid::Capabilities::empty(),
        )
        .validate(&module)
        .unwrap();
        assert_eq!(module.entry_points.len(), 2);
        #[cfg(target_os = "macos")]
        check_metal(&module, &info);
        #[cfg(not(target_os = "macos"))]
        let _ = info;
    }

    // Exercise Metal translation even on a build host without a graphics adapter.
    #[cfg(target_os = "macos")]
    fn check_metal(module: &naga::Module, info: &naga::valid::ModuleInfo) {
        use naga::back::msl;
        let mut options = msl::Options {
            lang_version: (2, 3),
            fake_missing_bindings: false,
            ..Default::default()
        };
        let mut resources = msl::EntryPointResources::default();
        for binding in 0..4 {
            let mut target = msl::BindTarget::default();
            match binding {
                0 | 1 => target.buffer = Some(binding as u8),
                2 => target.texture = Some(0),
                _ => target.sampler = Some(msl::BindSamplerTarget::Resource(0)),
            }
            resources
                .resources
                .insert(naga::ResourceBinding { group: 0, binding }, target);
        }
        for entry in &module.entry_points {
            options
                .per_entry_point_map
                .insert(entry.name.clone(), resources.clone());
        }
        let (source, translation) =
            msl::write_string(module, info, &options, &Default::default()).unwrap();
        for name in translation.entry_point_names {
            name.expect("missing density shader binding");
        }
        if let Some(path) = std::env::var_os("OXIRANYL_DENSITY_MSL") {
            std::fs::write(path, source).unwrap();
        }
    }

    #[test]
    fn overlap_counts_each_pose_once_and_preserves_mean() {
        let a = Vec3::new(1., 2., 3.);
        let v = Volume::from_poses(&[(vec![a, a], 0.), (vec![a], 1.)]).unwrap();
        assert_eq!(v.center, a);
        assert_eq!(v.samples[v.samples.len() / 2], [1., 0.5]);
        assert_eq!(v.samples[0], [0., 0.]);
        assert_eq!(v.texels().len(), v.n.pow(3) * 4);
    }

    #[test]
    fn leader_cloud_excludes_selected_outlier() {
        let r = json!([{"score":-10,"xyz":[[0,0,0]]},{"score":-6,"xyz":[[10,0,0]]}]);
        let mut c = Comparison {
            rows: vec![list(&r)],
            selected: (0, 1),
            scope: Scope::Leaders,
            cloud: true,
            selected_visible: true,
            opacity: 0.58,
        };
        let key = c.density_key();
        c.opacity = 0.3;
        c.selected = (0, 0);
        assert_eq!(key, c.density_key());
        c.scope = Scope::Single;
        let first = c.density_key();
        assert_ne!(key, first);
        c.selected = (0, 1);
        assert_ne!(first, c.density_key());
        c.scope = Scope::Leaders;
        let leaders = c.volume().unwrap();
        assert_eq!(leaders.center, Vec3::ZERO);
        assert_eq!(leaders.samples[leaders.samples.len() / 2], [1., 0.]);
        c.scope = Scope::Single;
        let single = c.volume().unwrap();
        assert_eq!(single.samples[single.samples.len() / 2], [1., 1.]);
    }
}

#[test]
fn direct_gaussian_reference() {
    let poses = [
        (vec![Vec3::new(-0.71,0.2,1.5), Vec3::new(1.1,1.8,-0.3)], 0.25),
        (vec![Vec3::new(0.7,-0.8,0.1)], 0.875),
    ];
    let v = Volume::from_poses(&poses).unwrap();
    let bytes = v.texels();
    let mut peak = 0.0_f64;
    let mut boundary = 0;
    for (i, sample) in v.samples.iter().enumerate() {
        let mut reference = [0.0; 2];
        let mut edge = false;
        for (atoms, score) in &poses {
            let mut d = f64::INFINITY;
            for a in atoms {
                let mut d2 = 0.;
                for k in 0..3 {
                    let index = i / v.n.pow(k as u32) % v.n;
                    let x = v.center[k] as f64 + v.side as f64 * (index as f64 / (v.n-1) as f64 - 0.5);
                    d2 += (x - a[k] as f64).powi(2);
                }
                d = d.min(d2.sqrt());
            }
            edge |= (d-2.4).abs() < 1e-5;
            if d <= 2.4 {
                let w = (-(d*d)/1.28).exp() / 2.;
                reference[0] += w;
                reference[1] += w * *score as f64;
            }
        }
        assert!(sample[1] >= 0. && sample[1] <= sample[0] && sample[0] <= 1.);
        if edge { boundary += 1; }
        for k in 0..2 {
            let j = i*4 + k*2;
            let packed = u16::from_be_bytes([bytes[j],bytes[j+1]]) as f64 / 65535.;
            assert!((packed - sample[k] as f64).abs() < 8e-6);
            if !edge { peak = peak.max((reference[k] - sample[k] as f64).abs()); }
        }
    }
    println!("Cloud validation: {} voxels, {boundary} boundary, peak error {peak}", v.samples.len());
    assert!(peak <= 1e-5 && boundary < v.samples.len()/10);
}
