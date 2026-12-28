//! Summaries use complete production grids. Displayed playback frames can be subsampled.
use super::*;
use std::collections::BTreeMap;

#[derive(Default)]
struct Summary {
    groups: Vec<(usize, BTreeMap<usize, f64>)>,
    paired: Vec<(usize, f64)>,
    flagged: usize,
    pending: usize,
}

fn occupancy(r: &J, key: &str, bit: u8, n: usize) -> Option<f64> {
    let Some(record) = r["fp"].as_object()?.get(key) else {
        return Some(0.); // sparse fingerprint, a residue absent for the full run
    };
    let bins = record["bins"].as_array()?;
    if n == 0 || bins.len() != n {
        return None;
    }
    let mut hits = 0;
    for v in bins {
        let mask = v.as_u64()?;
        if mask > 15 || (mask != 0 && mask & 1 == 0) {
            return None;
        }
        hits += usize::from(mask & u64::from(bit) != 0);
    }
    Some(100. * hits as f64 / n as f64)
}

pub(super) fn valid_records(d: &J) -> bool {
    let p = &d["plan"];
    let (Some(schedule), Some(runs), Some(keys)) = (
        evidence::schedule(p),
        d["runs"].as_array(),
        d["residues"].as_array(),
    ) else {
        return false;
    };
    if runs.is_empty() || runs.len() > schedule.len() || d["leg"] != runs.len() {
        return false;
    }
    let Some(n) = count(&p["intervals"]).checked_add(1) else {
        return false;
    };
    runs.iter().zip(schedule).all(|(r, (t, s))| {
        r["temperature"] == t
            && r["seed"] == s
            && evidence::samples(p, r)
            && r["fp"].as_object().is_some_and(|map| {
                map.keys().all(|k| {
                    keys.iter().any(|v| v.as_str() == Some(k.as_str()))
                        && occupancy(r, k, 1, n).is_some()
                })
            })
    })
}

fn summarize(d: &J, key: &str, bit: u8) -> Option<Summary> {
    let p = &d["plan"];
    let schedule = evidence::schedule(p)?;
    let runs = d["runs"].as_array()?;
    if !matches!(bit, 1 | 2 | 4 | 8)
        || runs.is_empty()
        || runs.len() > schedule.len()
        || d["leg"] != runs.len()
        || !list(&d["residues"]).iter().any(|v| v == key)
    {
        return None;
    }
    let mut out = Summary {
        pending: schedule.len() - runs.len(),
        ..Default::default()
    };
    for (r, (temp, seed)) in runs.iter().zip(schedule) {
        if r["temperature"] != temp || r["seed"] != seed || !evidence::samples(p, r) {
            return None;
        }
        let v = occupancy(r, key, bit, count(&p["intervals"]) + 1)?;
        let diag = &r["diagnostics"];
        if !evidence::diagnosed(diag) || !list(&diag["flags"]).is_empty() {
            out.flagged += 1;
        }
        if out.groups.last().is_none_or(|(t, _)| *t != temp) {
            out.groups.push((temp, BTreeMap::new()));
        }
        if out.groups.last_mut()?.1.insert(seed, v).is_some() {
            return None;
        }
    }
    if let [(_, a), (_, b)] = &out.groups[..] {
        out.paired = a
            .iter()
            .filter_map(|(s, x)| b.get(s).map(|y| (*s, y - x)))
            .collect();
    }
    Some(out)
}

pub(super) fn show(ui: &mut Ui, d: &J, key: &str, bit: u8) -> bool {
    let Some(out) = summarize(d, key, bit) else {
        ui.label("Occupancy unavailable · check the saved schedule, traces and contact masks.");
        return false;
    };
    ui.group(|ui| {
        ui.strong("Replicate occupancy");
        for (t, seeds) in &out.groups {
            let v = seeds.values().copied();
            let mean = v.clone().sum::<f64>() / seeds.len() as f64;
            let span = if seeds.len() > 1 {
                format!("range {:.1}–{:.1}%", v.clone().reduce(f64::min).unwrap(), v.reduce(f64::max).unwrap())
            } else { "one run".into() };
            ui.label(format!("{t} K    {mean:.1}%   ·   {span}   ·   n = {}",seeds.len()));
        }
        if !out.paired.is_empty() {
            let mean = out.paired.iter().map(|p|p.1).sum::<f64>() / out.paired.len() as f64;
            let pairs = out.paired.iter().map(|(s,v)| format!("seed {s}  {v:+.1}")).collect::<Vec<_>>();
            ui.label(format!("{} − {} K    {mean:+.1} percentage points",
                             out.groups[1].0, out.groups[0].0));
            muted(ui, format!("Matched seeds only   ·   {}",pairs.join("   ·   ")));
        }
        if out.flagged + out.pending > 0 {
            ui.strong(format!("Diagnostics to review {}   ·   Pending {}",out.flagged,out.pending));
        }
        muted(ui, "Each completed run has equal weight. Samples within a run are correlated. This comparison cannot establish a temperature effect.");
    });
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> J {
        let runs = [(350,42),(350,43),(298,42)].iter().map(|&(t,s)|
            json!({"temperature":t,"seed":s,"traces":{"ps":[0,0.02,0.04],"kelvin":[1,2,3],
                "volume":[1,2,3],"density":[1,2,3],"rmsd":[1,2,3],"bar":[1,2,3],"potential":[1,2,3]},
                "fp":if t==350 {json!({"A:12":{"bins":[1,9,9]}})} else {json!({})}})).collect::<Vec<_>>();
        json!({"leg":3,"runs":runs,"residues":["A:12"],"plan":{"temperatures":[350,298],"seed":42,
               "intervals":2,"steps":20,"timestepFs":2,"replicates":2}})
    }
    #[test]
    fn malformed_traces_do_not_reach_ranking() {
        let mut d = fixture();
        assert!(valid_records(&d));
        for bins in [
            json!([1, 1]),
            json!([1, 1, 1, 1]),
            json!([1, 2, 1]),
            json!([1, 17, 1]),
        ] {
            d["runs"][1]["fp"]["A:12"]["bins"] = bins;
            assert!(!valid_records(&d));
        }
    }
    #[test]
    fn full_trace_sparse_zero_and_matched_seed_only() {
        let d = fixture();
        let s = summarize(&d, "A:12", 8).unwrap();
        assert_eq!(
            (s.groups[0].0, s.pending, s.flagged, s.paired.len()),
            (350, 1, 3, 1)
        );
        assert!((s.paired[0].1 + 200. / 3.).abs() < 1e-9);
        assert_eq!(summarize(&d, "A:12", 1).unwrap().paired[0], (42, -100.));
        assert_eq!(summarize(&d, "A:12", 4).unwrap().paired[0], (42, 0.));
    }
    #[test]
    fn malformed_or_duplicate_cannot_mean_zero() {
        for mask in [
            json!([0]),
            json!([0, 2, 3]),
            json!([1, 17, 0]),
            json!([0, null, 0]),
        ] {
            let mut d = fixture();
            d["runs"][0]["fp"]["A:12"]["bins"] = mask;
            assert!(summarize(&d, "A:12", 2).is_none());
        }
        let mut d = fixture();
        d["runs"][1]["seed"] = 42.into();
        assert!(summarize(&d, "A:12", 8).is_none());
        let mut d = fixture();
        d["runs"][0]["traces"]["ps"][2] = 0.08.into();
        assert!(summarize(&d, "A:12", 8).is_none());
    }
}
