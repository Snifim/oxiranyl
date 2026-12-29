//! Re-evaluate one pose in the fixed receptor frame. No fitting or remapping by distance.
use super::*;
use glam::DVec3;

struct Delta {
    shift: f64,
    centered: f64,
    kept: Vec<String>,
    lost: Vec<String>,
    gained: Vec<String>,
}

fn point(v: &J) -> Option<DVec3> {
    let p = DVec3::new(v[0].as_f64()?, v[1].as_f64()?, v[2].as_f64()?);
    (list(v).len() == 3 && p.is_finite()).then_some(p)
}

fn delta(r: &J, index: usize) -> Option<Delta> {
    let pose = &r["poses"][index];
    let row = &r["analysis"]["rows"][index];
    let review = &r["review"];
    let model = &r["model"];
    let mobile = list(&pose["atoms"])
        .iter()
        .map(|a| point(&a[1]))
        .collect::<Option<Vec<_>>>()?;
    let fixed = list(&review["reference"]["xyz"])
        .iter()
        .map(point)
        .collect::<Option<Vec<_>>>()?;
    let n = mobile.len();
    if !(1..=200).contains(&n)
        || n != fixed.len()
        || pose["id"].as_str()? != row["id"].as_str()?
        || list(&model["rows"]).is_empty()
        || list(&model["rows"]).len() != list(&model["labels"]).len()
    {
        return None;
    }
    let shift =
        (mobile.iter().copied().sum::<DVec3>() - fixed.iter().copied().sum::<DVec3>()) / n as f64;
    let mut best = f64::INFINITY;
    for map in list(&review["permutations"]) {
        if list(map).len() != n {
            return None;
        }
        let mut seen = vec![false; n];
        let mut ms = 0.;
        for (i, p) in mobile.iter().enumerate() {
            let j = usize::try_from(map[i].as_u64()?).ok()?;
            if *seen.get(j)? {
                return None;
            }
            seen[j] = true;
            ms += p.distance_squared(fixed[j] + shift);
        }
        best = best.min(ms / n as f64);
    }
    if !best.is_finite()
        || ((best + shift.length_squared()).sqrt() - row["rmsd"].as_f64()?).abs() > 1e-5
    {
        return None;
    }
    let mut d = Delta {
        shift: shift.length(),
        centered: best.sqrt(),
        kept: vec![],
        lost: vec![],
        gained: vec![],
    };
    let mut low = DVec3::splat(f64::INFINITY);
    let mut high = -low;
    for p in mobile.iter().chain(&fixed) {
        low = low.min(*p - DVec3::splat(4.));
        high = high.max(*p + DVec3::splat(4.));
    }
    for (i, res) in list(&model["rows"]).iter().enumerate() {
        let (mut a, mut b) = (false, false);
        for (j, e) in list(&res[2]).iter().enumerate() {
            if matches!(e.as_str()?, "H" | "D" | "T") {
                continue;
            }
            let k = 3 + 3 * j;
            let p =
                DVec3::new(res[k].as_f64()?, res[k + 1].as_f64()?, res[k + 2].as_f64()?) * 0.001;
            if p.cmplt(low).any() || p.cmpgt(high).any() {
                continue;
            }
            a |= fixed.iter().any(|v| p.distance_squared(*v) <= 16.);
            b |= mobile.iter().any(|v| p.distance_squared(*v) <= 16.);
            if a && b {
                break;
            }
        }
        let bucket = match (a, b) {
            (true, true) => &mut d.kept,
            (true, false) => &mut d.lost,
            (false, true) => &mut d.gained,
            _ => continue,
        };
        bucket.push(format!(
            "{}:{} {}",
            res[0].as_str()?,
            res[1].as_i64()?,
            model["labels"][i][0].as_str()?
        ));
    }
    Some(d)
}

pub(super) fn show(ui: &mut Ui, r: &J, index: usize) {
    if let Some(d) = delta(r, index) {
        let p = &r["poses"][index];
        ui.strong(format!("Selected · run {} · rank {}", p["run"], p["rank"]));
        ui.label(format!("Centroid shift  {:.2} Å", d.shift));
        ui.label(format!("Centered RMSD  {:.2} Å", d.centered));
        small(ui,"Centering removes translation. Rotation and internal changes remain. The two squared distances add to the squared reference RMSD.");
        ui.label(format!(
            "{} of {} reference neighbors retained",
            d.kept.len(),
            d.kept.len() + d.lost.len()
        ));
        small(ui,"Any heavy-atom pair ≤4 Å in the retained receptor. The specific atom pair may differ. Proximity alone cannot identify an interaction.");
        for (title, items) in [("Lost", d.lost), ("Gained", d.gained), ("Kept", d.kept)] {
            if !items.is_empty() {
                ui.collapsing(format!("{title} · {}", items.len()), |ui| {
                    ui.label(items.join("  ·  "));
                });
            }
        }
    } else {
        small(
            ui,
            "Selected-pose breakdown unavailable. Check atom mapping and reference coordinates.",
        );
    }
}

#[test]
fn symmetry_translation_contacts_and_corruption() {
    let mut r = json!({"poses":[{"id":"1.1","atoms":[["C",[7,0,0]],["C",[5,0,0]]]}],
        "review":{"reference":{"xyz":[[0,0,0],[2,0,0]]},"permutations":[[0,1],[1,0]]},
        "analysis":{"rows":[{"id":"1.1","rmsd":5}]},
        "model":{"rows":[["A",1,["C"],-4000,0,0],["A",2,["N"],3000,0,0],["B",2,["C"],11000,0,0]],
        "labels":[["GLY"],["MET"],["GLY"]]}});
    let d = delta(&r, 0).unwrap();
    assert_eq!((d.shift, d.centered), (5., 0.));
    assert_eq!(d.kept, ["A:2 MET"]);
    assert_eq!(d.lost, ["A:1 GLY"]);
    assert_eq!(d.gained, ["B:2 GLY"]);
    r["poses"][0]["atoms"][0][1] = json!([5, 2, 0]);
    r["analysis"]["rows"][0]["rmsd"] = json!(19.0f64.sqrt());
    let d = delta(&r, 0).unwrap();
    assert!((d.centered - 2.0f64.sqrt()).abs() < 1e-9);
    r["review"]["permutations"][0] = json!([1, 1]);
    assert!(delta(&r, 0).is_none());
}
