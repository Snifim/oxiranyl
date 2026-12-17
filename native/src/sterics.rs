//! Descriptive heavy-atom geometry for the saved, noncovalent 1IEP model.
use crate::{data::{Data, Molecule}, jobs::save, mesh::list, small};
use eframe::egui::{self, Ui};
use glam::Vec3;
use serde_json::{json, Value};

struct Pair {
    ligand: usize,
    receptor: usize,
    distance: f32,
    overlap: f32,
}

pub(crate) fn radius(element: &str) -> Option<f32> {
    if element.len() != 1 {
        return None;
    }
    display_radius(element.chars().next()?)
}

pub(crate) fn display_radius(element: char) -> Option<f32> {
    match element {
        'C' => Some(1.70),
        'N' => Some(1.55),
        'O' => Some(1.52),
        'S' => Some(1.80),
        _ => None,
    }
}

fn measure(ligand: &Molecule, protein: &[(Vec3, f32)]) -> Option<Vec<Pair>> {
    if ligand.xyz.is_empty() || ligand.xyz.len() != ligand.symbols.len() || protein.is_empty() {
        return None;
    }
    let mut pairs = Vec::new();
    for (i, (&p, element)) in ligand.xyz.iter().zip(&ligand.symbols).enumerate() {
        let r = radius(element)?;
        for (j, &(q, other)) in protein.iter().enumerate() {
            let distance = p.distance(q);
            if !distance.is_finite() || !other.is_finite() || other <= 0. {
                return None;
            }
            let overlap = r + other - distance;
            if overlap > 0. {
                pairs.push(Pair { ligand: i, receptor: j, distance, overlap });
            }
        }
    }
    pairs.sort_by(|a, b| b.overlap.total_cmp(&a.overlap));
    Some(pairs)
}

// Labels use the exact flattening order in Protein::read. The source omits PDB atom names.
pub fn labels(rows: &Value) -> Option<Vec<String>> {
    let mut labels = Vec::new();
    for row in rows.as_array()? {
        let chain = row[0].as_str()?;
        let residue = row[1].as_i64()?;
        let elements = row[2].as_str()?;
        if list(row).len() != 3 + 3 * elements.len() {
            return None;
        }
        for (i, element) in elements.chars().enumerate() {
            display_radius(element)?;
            labels.push(format!("{chain}{residue} · {element} #{}", i + 1));
        }
    }
    Some(labels)
}

struct Snapshot {
    key: (usize, usize),
    ligand: Molecule,
    pairs: Vec<Pair>,
    reference: Vec<Pair>,
}

#[derive(Default)]
pub struct Inspector {
    cache: Option<Snapshot>,
    selected: Option<usize>,
    minimum: f32,
}

impl Inspector {
    pub fn clear_selection(&mut self) {
        self.selected = None;
    }

    pub fn marker(&self, key: (usize, usize), data: &Data) -> Option<(Vec3, Vec3)> {
        let snapshot = self.cache.as_ref().filter(|s| s.key == key)?;
        let pair = snapshot.pairs.get(self.selected?)?;
        Some((snapshot.ligand.xyz[pair.ligand], data.structures[1].atoms[pair.receptor].0))
    }

    pub fn show(&mut self, ui: &mut Ui, data: &Data, key: (usize, usize), status: &mut String) {
        self.selected = self.selected.filter(|_| self.cache.as_ref().is_some_and(|s| s.key == key));
        let response = ui.collapsing("Steric overlap · 1IEP", |ui| {
            let protein = &data.structures[1].atoms;
            let Some(labels) = data.abl_labels.as_ref().filter(|l| l.len() == protein.len()) else {
                ui.label("Receptor atom labels unavailable.");
                return;
            };
            if self.cache.as_ref().map(|s| s.key) != Some(key) {
                let v = &data.abl["results"];
                let ligand = Molecule::from(v, &v["runs"][key.0]["poses"][key.1]["xyz"]);
                let crystal = Molecule::from(v, &v["reference"]);
                let (Some(pairs), Some(reference)) = (measure(&ligand, protein), measure(&crystal, protein)) else {
                    ui.label("Unsupported atoms or coordinates. No comparison available.");
                    return;
                };
                self.cache = Some(Snapshot { key, ligand, pairs, reference });
            }
            let s = self.cache.as_ref().unwrap();
            if ui.add(egui::Slider::new(&mut self.minimum, 0.0..=2.0)
                .step_by(0.05).suffix(" Å").text("Minimum")).changed() {
                self.selected = None;
            }
            let count = s.pairs.partition_point(|p| p.overlap >= self.minimum);
            let reference = s.reference.partition_point(|p| p.overlap >= self.minimum);
            ui.strong(format!("Pose   {count} pairs     ·     Crystal   {reference}"));
            if count == 0 {
                ui.label("No positive overlaps at this setting.");
            }
            small(ui, "Positive radius sum minus distance. Polar contacts can overlap. This display filter cannot establish a clash or affinity.");
            small(ui, "Select a pair to mark it in pink. # is the atom position within the ligand or residue, starting at 1.");
            let name = |p: &Pair| format!("{} #{}  ↔  {}", s.ligand.symbols[p.ligand], p.ligand + 1, labels[p.receptor]);
            egui::ScrollArea::vertical().id_salt("overlaps").max_height(180.).show(ui, |ui| {
                for (i, pair) in s.pairs[..count].iter().enumerate() {
                    let active = self.selected == Some(i);
                    if ui.selectable_label(active, format!("{}   +{:.3} Å", name(pair), pair.overlap)).clicked() {
                        self.selected = (!active).then_some(i);
                    }
                }
            });
            if let Some(i) = self.selected {
                ui.label(format!("{}   ·   {:.3} Å apart", name(&s.pairs[i]), s.pairs[i].distance));
            }
            if ui.button("Save overlap report").clicked() {
                let rows = |pairs: &[Pair]| pairs.iter().filter(|p| p.overlap >= self.minimum)
                    .map(|p| json!({"pair":name(p), "ligand_index_1":p.ligand + 1, "receptor_index_1":p.receptor + 1,
                        "distance_A":p.distance, "overlap_A":p.overlap})).collect::<Vec<_>>();
                let report = json!({
                    "study":"1IEP", "run":data.abl["run"], "trial_1":key.0+1, "pose_1":key.1+1,
                    "receptor_sha256":data.abl_sha, "minimum_A":self.minimum,
                    "method":"Positive heavy-atom radius sum minus distance. Geometry only. # is a one-based ordinal within ligand or residue.",
                    "radii_A":{"C":radius("C"),"N":radius("N"),"O":radius("O"),"S":radius("S")},
                    "pose":rows(&s.pairs), "crystal":rows(&s.reference)
                });
                *status = save("1iep-overlap.json", &crate::provenance::export(&report));
            }
        });
        if response.body_returned.is_none() {
            self.selected = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn synthetic_overlap_sorted_and_excludes_touching() {
        let mut m = Molecule::default();
        m.xyz.push(Vec3::ZERO);
        m.symbols.push("C".into());
        let pairs = measure(&m, &[(Vec3::X * 3.4, 1.7), (Vec3::Y * 3., 1.7),
            (Vec3::Z * 2., 1.52), (Vec3::X * 5., 1.8)]).unwrap();
        assert_eq!(pairs.len(), 2);
        assert_eq!(pairs[0].receptor, 2);
        assert!((pairs[0].overlap - 1.22).abs() < 1e-5);
        assert_eq!(pairs[1].ligand, 0);
        assert!(measure(&m, &[(Vec3::NAN, 1.7)]).is_none());
        m.symbols[0] = "X".into();
        assert!(measure(&m, &[(Vec3::X, 1.7)]).is_none());
    }
    #[test]
    fn residue_ordinals_and_unknowns() {
        let rows = json!([["A", 3, "NC", 0,0,0, 1,1,1], ["B", 4, "O", 2,2,2]]);
        assert_eq!(labels(&rows).unwrap(), ["A3 · N #1","A3 · C #2","B4 · O #1"]);
        assert!(labels(&json!([["A", 3, "X", 0,0,0]])).is_none());
        assert!(labels(&json!([["A", 3, "NC", 0,0,0]])).is_none());
    }
}

#[test]
fn rigid_transform_preserves_overlap() {
    for (p, delta) in [(Vec3::ZERO, Vec3::X), (Vec3::new(33., -1., 7.), Vec3::Y)] {
        let ligand = Molecule { xyz: vec![p], symbols: vec!["O".into()], ..Default::default() };
        let pairs = measure(&ligand, &[(p+delta*2.9,1.55)]).unwrap();
        assert_eq!(pairs.len(), 1);
        assert!((pairs[0].overlap - 0.17).abs() < 1e-5);
    }
}
