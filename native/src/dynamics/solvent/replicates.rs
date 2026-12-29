//! Summaries use complete production grids. Displayed playback frames can be subsampled.
use super::*;
use std::collections::{BTreeMap,BTreeSet};

#[derive(Default)]
struct Summary {
    groups: Vec<(usize, BTreeMap<usize, f64>)>,
    paired: Vec<(usize, f64)>,
    flagged: usize,
    pending: usize,
    sparse: Vec<(usize,usize)>,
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

fn hydrogen_samples(record: &J, n: usize) -> bool {
    let Some(triples) = record["triples"].as_object() else { return false };
    let mut seen = vec![false;n];
    for (key, samples) in triples {
        let indices = list(samples);
        if key.is_empty() || indices.is_empty() || !indices.iter().all(|x| x.is_u64() && count(x)<n)
            || indices.windows(2).any(|w| count(&w[0]) >= count(&w[1])) {
            return false;
        }
        for i in indices { seen[count(i)] = true; }
    }
    let bins = list(&record["bins"]);
    bins.len() == n && bins.iter().zip(seen).all(|(mask, hit)| (count(mask)&8 != 0) == hit)
}

pub(super) fn halves(bins: &[J], bit: u8) -> (f64,f64) {
    // Same grid as occupancy, including sample zero. Omit an odd middle sample.
    let half = bins.len()/2;
    let pct = |part: &[J]| 100.*part.iter().filter(|v| count(v) as u8 & bit != 0).count() as f64 / half as f64;
    (pct(&bins[..half]),pct(&bins[bins.len()-half..]))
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
    if runs.is_empty() || !evidence::valid_progress(d, schedule.len()) {
        return false;
    }
    let Some(n) = count(&p["intervals"]).checked_add(1) else {
        return false;
    };
    let known: BTreeSet<_> = keys.iter().filter_map(J::as_str).collect();
    let observed: BTreeSet<_> = runs.iter().filter_map(|r| r["fp"].as_object())
        .flat_map(|map| map.keys().map(String::as_str)).collect();
    if known.len() != keys.len() || known.contains("") || observed != known {return false;}
    runs.iter().zip(schedule).all(|(r, (t, s))| {
        r["temperature"] == t
            && r["seed"] == s
            && evidence::samples(p, r)
            && r["fp"].as_object().is_some_and(|map| {
                // The sparse format omits a residue with no hits. A deleted record
                // must not be silently converted to an observed zero.
                let mut totals = [0usize; 4];
                for (key, record) in map {
                    if !hydrogen_samples(record, n) || occupancy(r, key, 1, n).is_none() {
                        return false;
                    }
                    for mask in list(&record["bins"]) {
                        for (i, total) in totals.iter_mut().enumerate() {
                            *total += (count(mask) >> i) & 1;
                        }
                    }
                }
                ["contacts","polar","packing","hb"].iter().zip(totals).all(|(&k, total)| {
                    r["means"][k].as_f64().is_some_and(|v| (v - total as f64 / n as f64).abs() < 1e-8)
                })
            })
    })
}

fn summarize(d: &J, key: &str, bit: u8) -> Option<Summary> {
    let p = &d["plan"];
    let schedule = evidence::schedule(p)?;
    let runs = d["runs"].as_array()?;
    if !matches!(bit, 1 | 2 | 4 | 8)
        || !valid_records(d)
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
    for (slot, (r, (temp, seed))) in runs.iter().zip(schedule).enumerate() {
        if r["temperature"] != temp || r["seed"] != seed || !evidence::samples(p, r) {
            return None;
        }
        let v = occupancy(r, key, bit, count(&p["intervals"]) + 1)?;
        if r["fp"].get(key).is_none() {
            out.sparse.push((temp,seed));
        }
        if evidence::screen(d, slot) != "Recorded" {
            out.flagged += 1;
        }
        if out.groups.last().is_none_or(|(t, _)| *t != temp) {
            out.groups.push((temp, BTreeMap::new()));
        }
        if out.groups.last_mut()?.1.insert(seed, v).is_some() {
            return None;
        }
    }
    for t in list(&p["temperatures"]).iter().skip(out.groups.len()) {
        out.groups.push((count(t), BTreeMap::new()));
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
            let planned=count(&d["plan"]["replicates"]);
            let clear=list(&d["runs"]).iter().enumerate().filter(|(i,r)|
                r["temperature"]==*t && evidence::screen(d,*i)=="Recorded").count();
            ui.label(format!("{t} K   ·   {} / {planned} recorded   ·   {clear} / {planned} clear",seeds.len()));
            if clear<planned {
                muted(ui,"Occupancy summary withheld · missing or flagged runs");
                continue;
            }
            let v = seeds.values().copied();
            let mean = v.clone().sum::<f64>() / seeds.len() as f64;
            let span = if seeds.len() > 1 {
                format!("range {:.1}–{:.1}%", v.clone().reduce(f64::min).unwrap(), v.reduce(f64::max).unwrap())
            } else { "one run".into() };
            ui.label(format!("{t} K    {mean:.1}%   ·   {span}"));
        }
        if out.groups.len()==2 && out.paired.is_empty() {
            ui.label(format!("0 / {} shared seeds · difference unavailable",d["plan"]["replicates"]));
        }
        if !out.paired.is_empty() {
            let pairs = out.paired.iter().map(|(s,v)| format!("seed {s}  {v:+.1}")).collect::<Vec<_>>();
            if out.pending+out.flagged==0 {
                let mean = out.paired.iter().map(|p|p.1).sum::<f64>() / out.paired.len() as f64;
                ui.label(format!("{} − {} K    {mean:+.1} percentage points",
                             out.groups[1].0, out.groups[0].0));
            } else {
                ui.label("Differences withheld · missing or flagged runs");
            }
            if out.pending + out.flagged == 0 { muted(ui, format!("Individual differences in percentage points by seed label   ·   {}",pairs.join("   ·   "))); }
        }
        if !out.sparse.is_empty() {
            let entries=out.sparse.iter().map(|(k,s)|format!("{k} K seed {s}")).collect::<Vec<_>>();
            muted(ui,format!("Zero inferred from sparse contacts   ·   {}",entries.join("   ·   ")));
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
                "volume":[9,10,11],"density":[1,2,3],"rmsd":[1,2,3],"bar":[1,2,3],"potential":[1,2,3]},
                "means":{"contacts":usize::from(t==350),"hb":if t==350 {2./3.} else {0.},"packing":0,"polar":0},
                "fp":if t==350 {json!({"A:12":{"bins":[1,9,9],"triples":{"mock":[1,2]}}})} else {json!({})}})).collect::<Vec<_>>();
        json!({"leg":3,"step":1,"viewRevision":"a".repeat(64),"runs":runs,"residues":["A:12"],"plan":{"temperatures":[350,298],"seed":42,
               "equil":25,"intervals":2,"steps":20,"timestepFs":2,"replicates":2}})
    }
    #[test]
    fn identical_occupancy_can_hide_opposite_changes() {
        assert_eq!(halves(list(&json!([1,1,0,0,0])),1),(100.,0.));
        assert_eq!(halves(list(&json!([0,0,0,1,1])),1),(0.,100.));
        assert_eq!(halves(list(&json!([9,1,9,9])),8),(50.,100.));
        assert_eq!(halves(list(&json!([null,null,null])),2),(0.,0.));
    }
    #[test]
    fn hydrogen_union_matches_the_timeline() {
        let mut d = fixture();
        for triples in [json!({}),json!({"a":[2,1]}),json!({"a":[1,1,2]}),
            json!({"a":[1,2,3]}),json!({"a":[0,1,2]})] {
            d["runs"][0]["fp"]["A:12"]["triples"]=triples;
            assert!(!valid_records(&d));
        }
        d["runs"][0]["fp"]["A:12"]["triples"]=json!({"a":[1],"b":[1,2]});
        assert!(valid_records(&d));
        for keys in [json!(["A:12","A:12"]),json!(["A:12","A:13"]),json!([])] {
            d["residues"]=keys;
            assert!(!valid_records(&d));
        }
    }
    #[test]
    fn lost_sparse_record_and_corrupt_class_means() {
        let mut d = fixture();
        d["runs"][0]["fp"]=json!({});
        assert!(!valid_records(&d));
        for k in ["contacts","polar","packing","hb"] {
            let mut d = fixture();
            d["runs"][0]["means"][k]=json!(0.25);
            assert!(!valid_records(&d));
        }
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
        assert_eq!(s.sparse,vec![(298,42)]);
        let mut first=d.clone();
        first["leg"]=2.into();
        first["runs"].as_array_mut().unwrap().pop();
        assert!(summarize(&first,"A:12",8).unwrap().groups[1].1.is_empty());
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
