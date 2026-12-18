//! Read-only geometric comparisons, always in the original receptor frame.
use super::*;
use crate::sterics;
fn distances(doc: &J, x: &[Vec3]) -> Option<(f32, f32)> {
    let source = &doc["topology"]["poseEvidence"];
    let reference = list(&source["reference"]);
    if reference.is_empty() {
        return None;
    }
    let orig = xyz(doc);
    let atoms = list(&doc["topology"]["atoms"]);
    let mut mapping: Vec<_> = (split(doc)..atoms.len())
        .filter(|&i| atoms[i]["element"] != "H")
        .collect();
    if mapping.len() != reference.len() {
        return None;
    }
    if doc["topology"]["kind"] == "amber" {
        if mapping.iter().any(|&i| !atoms[i]["poseIndex"].is_u64()) {
            return None;
        }
        mapping.sort_by_key(|&i| atoms[i]["poseIndex"].as_u64());
    }
    let maps = list(&source["maps"]);
    let measure = |order: &[J]| -> Option<(f32, f32)> {
        let n = mapping.len();
        if !order.is_empty() && order.len() != n {
            return None;
        }
        let (mut a, mut b) = (0., 0.);
        for (k, &i) in mapping.iter().enumerate() {
            let j = if order.is_empty() {
                k
            } else {
                order[k].as_u64()? as usize
            };
            let r = reference.get(j)?;
            if list(r).len() != 3 || !list(r).iter().all(|p| p.is_number()) {
                return None;
            }
            let p = vec3(r);
            a += orig[i].distance_squared(p);
            b += x[i].distance_squared(p);
        }
        Some(((a / n as f32).sqrt(), (b / n as f32).sqrt()))
    };
    if maps.is_empty() {
        return measure(&[]);
    }
    let mut best = (f32::INFINITY, f32::INFINITY);
    for perm in maps {
        let (a, b) = measure(list(perm))?;
        best = (best.0.min(a), best.1.min(b));
    }
    Some(best)
}
pub(super) fn show(
    ui: &mut Ui,
    d: &J,
    x: &[Vec3],
    atoms: &[J],
    hits: &std::collections::BTreeMap<String, complex::Hit>,
) {
    let mut overlaps = vec![];
    for h in hits.values() {
        let radius = |i: usize| sterics::radius(atoms[i]["element"].as_str()?);
        if let (Some(a), Some(b)) = (radius(h.i), radius(h.j)) {
            if a + b > h.dist {
                overlaps.push(a + b - h.dist);
            }
        }
    }
    if let Some(v) = d["topology"]["poseEvidence"]["score"].as_f64() {
        small(
            ui,
            &format!("Source Vina score   {v:.3} kcal/mol · original only"),
        );
    }
    if let Some((start, end)) = distances(d, x) {
        small(ui,&format!("Ligand RMSD to reference   {start:.2} → {end:.2} Å\nProtein frame · no refitting · {}",
            if list(&d["topology"]["poseEvidence"]["maps"]).is_empty(){"fixed atom order"}else{"saved symmetry maps"}));
    }
    small(ui,&format!("Nearest-pair overlaps   {} · maximum {:.2} Å\nRadius sum minus distance. A geometric screen only.",
        overlaps.len(),overlaps.into_iter().fold(0f32,f32::max)));
}
#[test]
fn symmetry_and_reference_are_kept_separate_from_score() {
    let mut doc = json!({"topology":{"poseEvidence":{"reference":[[1,0,0],[4,0,0]],"maps":[[0,1],[1,0]]},
        "split":1,"atoms":[{"element":"C"},{"element":"O"},{"element":"O"}]},"xyz":[[0,0,0],[4,0,0],[1,0,0]]});
    let x = vec![Vec3::ZERO, Vec3::X * 5., Vec3::X * 2.];
    assert_eq!(distances(&doc, &x), Some((0., 1.)));
    doc["topology"]["poseEvidence"]["reference"] = J::Null;
    assert_eq!(distances(&doc, &x), None);
}
