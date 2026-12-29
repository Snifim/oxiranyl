//! Descriptive full-grid diagnostics. Never resample playback frames or pool seeds.
use super::*;

const FIELDS: [(&str, &str, &str); 7] = [
    ("rmsd", "Ligand RMSD", "Å"),
    ("kelvin", "Temperature", "K"),
    ("density", "Density", "g/mL"),
    ("potential", "Box potential", "kJ/mol"),
    ("bar", "Pressure", "bar"),
    ("volume", "Box volume", "nm³"),
    ("contact", "Residue occupancy", "%"),
];

fn contact_name(bit: u8) -> Option<&'static str> {
    match bit {
        1 => Some("Any ≤4 Å"),
        2 => Some("Polar"),
        4 => Some("Packing"),
        8 => Some("H geometry"),
        _ => None,
    }
}

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}

// Estimate effective observations for a stationary mean. Positive adjacent
// pairs start at lag zero. Never extrapolate a positive tail beyond N/2.
fn stats(x: &[f64], binary: bool, screen: &str, reported: Option<f64>) -> J {
    let n = x.len();
    if !(3..=501).contains(&n) || x.iter().any(|v| !v.is_finite()) {
        return json!({"reason":"Incomplete or invalid trace"});
    }
    let avg = mean(x);
    let first = mean(&x[..n / 2]);
    let last = mean(&x[n - n / 2..]);
    if ![avg, first, last, last - first]
        .into_iter()
        .all(f64::is_finite)
    {
        return json!({"reason":"Mean outside numeric range"});
    }
    let switches = x.windows(2).filter(|w| w[0] != w[1]).count();
    let mut out = json!({"samples":n,"mean":avg,"early":first,"late":last,"shift":last-first,
                       "switches":binary.then_some(switches),"effective":null,"lagOne":null});
    let check = || -> Result<(f64, f64, usize), &'static str> {
        if !binary && reported.is_none_or(|v| !v.is_finite() || (v - avg).abs() > 1e-6) {
            return Err("Missing or inconsistent saved mean");
        }
        if screen != "Recorded" {
            return Err("Review run diagnostics first");
        }
        if n < 32 {
            return Err("Fewer than 32 saved samples");
        }
        let scale = x.iter().map(|v| v.abs()).fold(0_f64, f64::max);
        if scale == 0. {
            return Err("Constant trace");
        }
        let z = x.iter().map(|v| (v - avg) / scale).collect::<Vec<_>>();
        let den = z.iter().map(|v| v * v).sum::<f64>();
        if !den.is_finite() || den <= (n as f64) * (32. * f64::EPSILON).powi(2) {
            return Err("Constant or unresolved variance");
        }
        if binary && switches < 4 {
            return Err("Fewer than four transitions");
        }
        let corr = |lag: usize| z[lag..].iter().zip(&z).map(|(a, b)| a * b).sum::<f64>() / den;
        let mut total = 0.;
        for k in (0..n / 2).step_by(2) {
            let pair = corr(k) + corr(k + 1);
            if !pair.is_finite() {
                return Err("Invalid autocorrelation");
            }
            if pair <= 0. {
                if k == 0 {
                    return Err("Unresolved first lag pair");
                }
                let g = (2. * total - 1_f64).max(1.);
                let effective = n as f64 / g;
                if effective < 5. {
                    return Err("Fewer than five effective samples");
                }
                return Ok((effective, corr(1), k + 1));
            }
            total += pair;
        }
        Err("Correlation tail unresolved by half the trace")
    };
    match check() {
        Err(reason) => out["reason"] = reason.into(),
        Ok((ess, rho, lag)) => {
            out["effective"] = ess.into();
            out["lagOne"] = rho.into();
            out["stopLag"] = lag.into();
            out["varianceMultiplier"] = (n as f64 / ess).into();
        }
    }
    out
}

fn values(run: &J, field: &str, key: &str, bit: u8, n: usize) -> Option<Vec<f64>> {
    if field == "contact" {
        let Some(row) = run["fp"].as_object()?.get(key) else {
            return Some(vec![0.; n]);
        };
        let bins = row["bins"].as_array()?;
        return (bins.len() == n).then(|| {
            bins.iter()
                .map(|m| {
                    if count(m) & bit as usize != 0 {
                        100.
                    } else {
                        0.
                    }
                })
                .collect()
        });
    }
    let v = run["traces"][field].as_array()?;
    if v.len() != n {
        return None;
    }
    v.iter().map(J::as_f64).collect()
}

fn projection(d: &J, key: &str, bit: u8, idx: usize) -> J {
    let (field, title, unit) = FIELDS[idx];
    let p = &d["plan"];
    let mut output = json!({"field":field,"observable":title,"unit":unit,"rows":[]});
    let Some(schedule) = evidence::schedule(p) else {
        output["reason"] = "Invalid run schedule".into();
        return output;
    };
    let n = count(&p["intervals"]) + 1;
    let fs = count(&p["timestepFs"]);
    let duration = count(&p["steps"]) * fs;
    output["spacingPs"] = json!(duration as f64 / 1000. / (n - 1) as f64);
    output["durationPs"] = json!(duration as f64 / 1000.);
    let runs = list(&d["runs"]);
    let valid = evidence::valid_progress(d, schedule.len());
    let binary = field == "contact";
    let contacts_ok = !binary
        || (contact_name(bit).is_some()
            && replicates::valid_records(d)
            && list(&d["residues"]).iter().any(|v| v == key));
    if binary {
        output["residue"] = key.into();
        output["mask"] = bit.into();
        output["contact"] = json!(contact_name(bit));
    }
    let mut rows = vec![];
    for (i, (temp, seed)) in schedule.iter().enumerate() {
        let mut row = json!({"temperature":temp,"seed":seed});
        let status = if !valid {
            "Invalid batch identity or progress"
        } else if let Some(r) = runs.get(i) {
            if r["seed"] != *seed || r["temperature"] != *temp || !evidence::samples(p, r) {
                "Run or grid mismatch"
            } else if !contacts_ok {
                "Select a residue with a verified timeline in Contacts"
            } else if let Some(x) = values(r, field, key, bit, n) {
                let screen = evidence::screen(d, i);
                if binary {
                    row["timeline"] = if r["fp"].get(key).is_some() {
                        "Explicit timeline"
                    } else {
                        "Sparse zero inferred from the complete contact inventory"
                    }
                    .into();
                }
                let stats = stats(&x, binary, screen, r["means"][field].as_f64());
                let mismatch = stats["reason"] == "Missing or inconsistent saved mean";
                row["statistics"] = stats;
                if mismatch {
                    "Inconsistent saved mean"
                } else {
                    screen
                }
            } else {
                "Trace unavailable"
            }
        } else {
            "Pending"
        };
        row["status"] = status.into();
        rows.push(row);
    }
    output["groups"]=J::Array(list(&p["temperatures"]).iter().map(|temp|{
        let members=rows.iter().filter(|r|r["temperature"]==*temp).collect::<Vec<_>>();
        let means=members.iter().filter(|r|r["status"]=="Recorded")
            .filter_map(|r|r["statistics"]["mean"].as_f64()).collect::<Vec<_>>();
        let observed=members.iter().filter(|r|r["statistics"]["mean"].is_number()).count();
        let range=if means.len()>=2 && means.len()==members.len(){
            Some([means.iter().copied().fold(f64::INFINITY,f64::min),
                  means.iter().copied().fold(f64::NEG_INFINITY,f64::max)])
        } else {None};
        json!({"temperature":temp,"available":observed,"clear":means.len(),"planned":members.len(),"rangeOfMeans":range})
    }).collect());
    output["rows"] = J::Array(rows);
    output
}

// Build the visible grouped comparison from the same evidence as the run table.
// Schedule order guarantees unique, contiguous seeds starting at the same value.
pub(super) fn checked_groups(d: &J) -> Option<J> {
    if !replicates::valid_records(d) {
        return None;
    }
    fn estimate(v: &[f64]) -> Option<J> {
        let m = mean(v);
        let sd = (v.len() > 1).then(|| {
            (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
        });
        (m.is_finite() && sd.is_none_or(f64::is_finite)).then(|| json!({"mean":m,"sd":sd}))
    }
    let runs = list(&d["runs"]);
    let mut groups = vec![];
    let size = count(&d["plan"]["replicates"]);
    let p = &d["plan"];
    let all_clear = runs.len() == size * list(&p["temperatures"]).len()
        && (0..runs.len()).all(|i| evidence::screen(d, i) == "Recorded");
    for (idx, temp) in list(&p["temperatures"]).iter().enumerate() {
        let start = idx * size;
        let group = &runs[start.min(runs.len())..(start + size).min(runs.len())];
        let observed = group.iter().map(|r| count(&r["seed"])).collect::<Vec<_>>();
        let pending = (group.len()..size)
            .map(|i| count(&p["seed"]) + i)
            .collect::<Vec<_>>();
        let mut clear = vec![];
        let mut review = vec![];
        for (off, seed) in observed.iter().enumerate() {
            if evidence::screen(d, start + off) == "Recorded" {
                clear.push(*seed);
            } else {
                review.push(*seed);
            }
        }
        let mut values = json!({});
        let mut delta = json!({});
        for k in [
            "rmsd",
            "potential",
            "kelvin",
            "bar",
            "volume",
            "density",
            "contacts",
            "hb",
            "polar",
            "packing",
        ] {
            // valid_records already reconciled all four contact means with raw masks.
            let read = |r: &J| {
                if matches!(k, "contacts" | "hb" | "polar" | "packing") {
                    num(&r["means"][k])
                } else {
                    let trace = list(&r["traces"][k]);
                    trace.iter().map(num).sum::<f64>() / trace.len() as f64
                }
            };
            let series = group.iter().map(read).collect::<Vec<_>>();
            if group.iter().zip(&series).any(|(r, v)| {
                r["means"][k]
                    .as_f64()
                    .is_none_or(|saved| (saved - v).abs() > 1e-6)
            }) {
                return None;
            }
            if !series.is_empty() {
                values[k] = estimate(&series)?;
            }
            if idx > 0 && all_clear {
                let differences = series
                    .iter()
                    .zip(runs)
                    .map(|(v, first)| v - read(first))
                    .collect::<Vec<_>>();
                delta[k] = estimate(&differences)?;
            }
        }
        let paired = if idx > 0 { observed.clone() } else { vec![] };
        let mut group = json!({"temperature":temp,"n":group.len(),"planned":size,
            "observedSeeds":observed,"clearSeeds":clear,"reviewSeeds":review,"pendingSeeds":pending,
            "pairs":paired.len(),"pairedSeeds":paired,"usedForContrast":if all_clear {paired.as_slice()} else {&[]},
            "values":values,"delta":delta});
        if idx > 0 && !all_clear {
            group["contrastWithheld"] = "Missing or flagged runs".into();
        }
        groups.push(group);
    }
    Some(J::Array(groups))
}

pub(super) fn export(d: &J, key: &str, bit: u8) -> Result<Vec<u8>, String> {
    if !d.is_object() {
        return Err("No saved report available.".into());
    }
    let mut out = d.clone();
    let series = (0..FIELDS.len())
        .map(|i| projection(d, key, bit, i))
        .collect::<Vec<_>>();
    // Never leave a stale or unverified aggregate beside the reviewed export.
    let reviewed = checked_groups(d);
    out["groupReview"] = json!({"version":2, "status":if reviewed.is_some() {
        "Recomputed from production traces and contact masks"
    } else {"Withheld · inconsistent schedule, trace, or contact evidence"},
    "units":{"rmsd":"Å","potential":"kJ/mol","kelvin":"K","bar":"bar","volume":"nm³",
        "density":"g/mL","contacts":"residues/frame","hb":"residues/frame",
        "polar":"residues/frame","packing":"residues/frame"}});
    out["summary"] = json!(reviewed);
    out["samplingReview"] = json!({"schema":"oxiranyl-sampling/1","revision":d["viewRevision"],
        "method":"Full grid including sample 1. Equal halves omit odd center. Initial positive adjacent autocorrelation pairs from lag 0, common centered denominator, stop by half the trace. Variance multiplier at least 1.",
        "limits":"Stationarity assumed. Descriptive only. At least 32 samples, five effective samples, clear run screen, and four transitions for occupancy. No convergence claim.",
        "recomputedGroups":reviewed,"observables":series});
    out["exportedBy"] = crate::provenance::record();
    serde_json::to_vec_pretty(&out).map_err(|_| "Could not encode the solvent report.".into())
}

fn value(v: &J) -> String {
    v.as_f64().map_or("—".into(), |x| format!("{x:.3}"))
}
pub(super) fn show(ui: &mut Ui, d: &J, key: &str, bit: u8, idx: &mut usize) {
    ui.heading("Sampling by run");
    muted(ui,"Effective samples estimate how much information remains for a mean when adjacent observations are correlated. They assume a stationary trace. They cannot establish convergence.");
    ui.horizontal_wrapped(|ui| {
        for (i, (_, title, _)) in FIELDS.iter().enumerate() {
            ui.selectable_value(idx, i, *title);
        }
    });
    let report = projection(d, key, bit, *idx);
    if let Some(reason) = report["reason"].as_str() {
        ui.label(reason);
        return;
    }
    let (field, title, unit) = FIELDS[*idx];
    if field == "contact" {
        ui.label(format!(
            "{}    ·    {}",
            key,
            contact_name(bit).unwrap_or("Choose a contact type")
        ));
    }
    ui.label(format!(
        "{title}   ·   {unit}     /     {} ps per run    ·    {} ps spacing",
        value(&report["durationPs"]),
        value(&report["spacingPs"])
    ));
    for g in list(&report["groups"]) {
        if let [lo, hi] = list(&g["rangeOfMeans"]) {
            ui.label(format!(
                "{} K   ·   Range of seed means   {} to {} {unit}",
                g["temperature"],
                value(lo),
                value(hi)
            ));
        } else {
            muted(ui,format!("{} K   ·   {} / {} observed   ·   {} clear. Ranges require at least two seeds and a complete set with clear diagnostics.",g["temperature"],g["available"],g["planned"],g["clear"]));
        }
    }
    ui.collapsing("How to read the estimates", |ui|{
        ui.label("Early and late are equal halves of the full grid. An odd middle sample is excluded from the halves. Δ is late minus early, in percentage points for contacts.");
        ui.label("ρ₁ measures correlation between neighbors one sample apart. Positive lag pairs start at zero. Estimates require a resolved tail, 32 samples, at least five effective samples, clear diagnostics and four switches for contact data.");
        ui.label("Compare the same observable across seeds. Large shifts, few transitions or disagreement between runs require review even with a high estimate.");
    });
    for (i, row) in list(&report["rows"]).iter().enumerate() {
        ui.push_id(i, |ui| {
            ui.group(|ui| {
                ui.strong(format!("{}    ·    {}", label(row), raw(&row["status"])));
                if let Some(source) = row["timeline"].as_str() {
                    muted(ui, source);
                }
                let t = &row["statistics"];
                if !t.is_object() {
                    return;
                }
                ui.label(format!(
                    "Mean {} {unit}    ·    Early {}    ·    Late {}    ·    Δ {}",
                    value(&t["mean"]),
                    value(&t["early"]),
                    value(&t["late"]),
                    value(&t["shift"])
                ));
                if let Some(n) = t["switches"].as_u64() {
                    ui.label(format!("{n} switches"));
                }
                if let Some(reason) = t["reason"].as_str() {
                    ui.label(format!("Effective count withheld   ·   {reason}"));
                } else {
                    ui.strong(format!(
                        "≈ {:.1} effective samples from {} saved    ·    ρ₁ {}",
                        num(&t["effective"]),
                        t["samples"],
                        value(&t["lagOne"])
                    ));
                }
                ui.collapsing("Trace over time", |ui| {
                    let run = &d["runs"][i];
                    let time = list(&run["traces"]["ps"])
                        .iter()
                        .map(num)
                        .collect::<Vec<_>>();
                    if let Some(x) = values(run, field, key, bit, time.len()) {
                        let caption = format!("{title} · {unit}");
                        let mut plot = crate::chart::Trace::new(&caption, &x);
                        plot.times = Some(&time);
                        plot.show(ui);
                    }
                });
            })
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sampling_controls_fit_and_switch() {
        let d = evidence::tests::fixture();
        for width in [340., 580., 1050.] {
            for scale in [1., 2.] {
                let mut p = crate::ui_test::Panel::new(width);
                p.scale(scale);
                let mut field = 0;
                let mut draw = |ui: &mut Ui| show(ui, &d, "", 1, &mut field);
                p.show(&mut draw);
                for (_, title, _) in FIELDS {
                    p.click(title, &mut draw);
                    p.show(&mut draw);
                    for (label, rect, _) in &p.labels {
                        assert!(
                            rect.right() <= width + 1.,
                            "clipping {title} {label} at {width}"
                        );
                    }
                }
                assert_eq!(field, 6);
            }
        }
    }

    #[test]
    fn positive_pairs_scale_and_rejection_controls() {
        let x = (0..64).map(|i| [0., 0., 1., 1.][i % 4]).collect::<Vec<_>>();
        let s = stats(&x, false, "Recorded", Some(0.5));
        // rho1=1/64, rho2=-62/64. Variance multiplier = 1+2/64.
        assert!((s["effective"].as_f64().unwrap() - 64. / (1. + 2. / 64.)).abs() < 1e-10);
        let y = x.iter().map(|x| 2. * x + 9.).collect::<Vec<_>>();
        assert!(
            (num(&s["effective"]) - num(&stats(&y, false, "Recorded", Some(10.))["effective"]))
                .abs()
                < 1e-10
        );
        for t in [
            stats(&x, false, "Review flags", Some(0.5)),
            stats(&x, false, "Recorded", Some(0.6)),
            stats(&x[..14], true, "Recorded", None),
            stats(&[1.; 64], false, "Recorded", Some(1.)),
            stats(&[f64::MAX; 64], false, "Recorded", Some(1.)),
            stats(&[f64::NAN; 64], false, "Recorded", Some(1.)),
            stats(
                &[vec![0.; 32], vec![100.; 32]].concat(),
                true,
                "Recorded",
                None,
            ),
        ] {
            assert!(t["effective"].is_null() && t["reason"].is_string());
        }
        let t = stats(&[1., 2., 1000., 3., 4.], false, "Recorded", Some(202.));
        assert_eq!(t["shift"], 2.);
        assert_eq!(t["mean"], 202.);
    }
    #[test]
    fn complete_grid_identity_and_export() {
        let mut d = evidence::tests::fixture();
        d["plan"]["steps"] = 500.into();
        d["plan"]["intervals"] = 500.into();
        d["views"] = json!([{"frames":vec![0;64]}]);
        d["residues"] = json!(["A:5"]);
        for (i, r) in d["runs"].as_array_mut().unwrap().iter_mut().enumerate() {
            r["traces"]["ps"] = json!((0..501).map(|i| i as f64 / 1000.).collect::<Vec<_>>());
            for k in ["bar", "density", "rmsd", "volume", "potential"] {
                r["traces"][k] = json!(vec![1; 501]);
            }
            r["traces"]["kelvin"] = json!(vec![r["temperature"].clone(); 501]);
            r["traces"]["volume"] = json!(vec![9; 501]);
            for k in ["rmsd", "potential", "kelvin", "bar", "volume", "density"] {
                r["means"][k] = r["traces"][k][0].clone();
            }
            r["means"]["contacts"] = json!(if i == 0 { 250. / 501. } else { 0. });
            for k in ["polar", "packing", "hb"] {
                r["means"][k] = 0.into();
            }
            r["fp"] = if i == 0 {
                json!({"A:5":{"triples":{},"bins":(0..501).map(|j|j%2).collect::<Vec<_>>()}})
            } else {
                json!({})
            };
        }
        d["summary"] = json!([{"values":{"rmsd":{"mean":999}}}]);
        let groups = checked_groups(&d).unwrap();
        assert_eq!(groups[0]["values"]["rmsd"]["mean"], 1.);
        assert_eq!(groups[1]["pairs"], 2);
        assert_eq!(groups[1]["delta"].as_object().unwrap().len(), 10);
        assert_eq!(groups[0]["values"]["volume"]["mean"], 9.);
        let mut mismatch = d.clone();
        mismatch["runs"][0]["means"]
            .as_object_mut()
            .unwrap()
            .remove("potential");
        assert!(checked_groups(&mismatch).is_none());
        mismatch = d.clone();
        mismatch["runs"][0]["means"]["density"] = json!(3.);
        assert!(checked_groups(&mismatch).is_none());
        assert!((num(&groups[1]["delta"]["contacts"]["mean"]) + 125. / 501.).abs() < 1e-10);
        for (k, v) in [
            ("volume", 8.),
            ("rmsd", -1.),
            ("kelvin", 1000.),
            ("density", 0.),
        ] {
            let mut bad = d.clone();
            bad["runs"][0]["traces"][k][0] = json!(v);
            assert!(checked_groups(&bad).is_none());
            assert!(projection(&bad, "", 1, 0)["rows"][0]["statistics"].is_null());
        }
        for (k, v) in [("step", json!(1)), ("viewRevision", J::Null)] {
            let mut bad = d.clone();
            bad[k] = v;
            assert!(!replicates::valid_records(&bad));
            assert!(checked_groups(&bad).is_none());
            assert!(projection(&bad, "", 1, 0)["rows"][0]["statistics"].is_null());
        }
        let mut pending = d.clone();
        pending["runs"].as_array_mut().unwrap().truncate(2);
        pending["leg"] = 2.into();
        let planned = checked_groups(&pending).unwrap();
        assert_eq!(planned[1]["n"], 0);
        assert_eq!(planned[1]["pendingSeeds"], json!([42, 43]));
        assert!(planned[1]["delta"]["rmsd"].is_null());
        let mut incomplete = d.clone();
        incomplete["runs"].as_array_mut().unwrap().pop();
        incomplete["leg"] = 3.into();
        let group = &checked_groups(&incomplete).unwrap()[1];
        assert_eq!(group["pairedSeeds"], json!([42]));
        assert!(group["contrastWithheld"].is_string());
        incomplete["runs"][0]["diagnostics"]["flags"] = json!(["Review"]);
        let groups = checked_groups(&incomplete).unwrap();
        assert_eq!(groups[1]["pairedSeeds"], json!([42]));
        assert_eq!(groups[1]["usedForContrast"], json!([]));
        assert_eq!(groups[0]["reviewSeeds"], json!([42]));
        let mut bad = d.clone();
        bad["runs"][0]["diagnostics"]["flags"] = json!(["Review"]);
        let check = checked_groups(&bad).unwrap();
        assert_eq!(check[0]["reviewSeeds"], json!([42]));
        assert_eq!(check[1]["delta"], json!({}));
        bad["runs"][0]["means"]["rmsd"] = json!(9.);
        assert!(checked_groups(&bad).is_none());
        let report: J = serde_json::from_slice(&export(&bad, "A:5", 1).unwrap()).unwrap();
        assert!(report["summary"].is_null());
        assert!(report["samplingReview"]["observables"][0]["groups"][0]["rangeOfMeans"].is_null());
        let before = d.clone();
        let view = projection(&d, "A:5", 1, 6);
        let out: J = serde_json::from_slice(&export(&d, "A:5", 1).unwrap()).unwrap();
        assert_eq!(out["samplingReview"]["observables"][6], view);
        assert_eq!(out["summary"], out["samplingReview"]["recomputedGroups"]);
        assert_eq!(view["rows"][0]["timeline"], "Explicit timeline");
        assert!(raw(&view["rows"][1]["timeline"]).starts_with("Sparse zero"));
        assert_eq!(d, before);
        assert_eq!(view["rows"][0]["statistics"]["samples"], 501);
        assert_eq!(view["rows"][0]["statistics"]["switches"], 500);
        assert_eq!(view["rows"][1]["statistics"]["mean"], 0.);
        assert!(projection(&d, "A:6", 1, 6)["rows"][0]["statistics"].is_null());
        assert_eq!(
            projection(&d, "A:5", 8, 6)["rows"][0]["statistics"]["mean"],
            0.
        );
        d["runs"][1]["fp"] = J::Null;
        assert!(projection(&d, "A:5", 1, 6)["rows"][1]["statistics"].is_null());
        d["runs"][0]["traces"]["ps"][1] = json!(0.);
        d["runs"][1]["seed"] = 42.into();
        d["runs"].as_array_mut().unwrap().pop();
        d["leg"] = 3.into();
        let broken = projection(&d, "", 1, 0);
        assert!(
            broken["rows"][0]["statistics"].is_null() && broken["rows"][1]["statistics"].is_null()
        );
        assert_eq!(broken["rows"][3]["status"], "Pending");
        d["viewRevision"] = J::Null;
        assert!(projection(&d, "", 1, 0)["rows"][2]["statistics"].is_null());
    }
}
