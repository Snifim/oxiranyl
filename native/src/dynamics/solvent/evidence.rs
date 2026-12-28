//! Derived index only. Keep the archive, checkpoint and full report separately.
use super::*;

pub(super) fn diagnosed(d: &J) -> bool {
    d["flags"]
        .as_array()
        .is_some_and(|v| v.iter().all(|s| !raw(s).is_empty()))
        && d["tailSamples"] == 5
        && [
            "tailMeanK",
            "tailMeanBar",
            "densityChangePct",
            "offsetK",
            "halfChangeK",
        ]
        .iter()
        .all(|&k| d[k].is_number())
}

pub(super) fn schedule(p: &J) -> Option<Vec<(usize, usize)>> {
    let temps = list(&p["temperatures"]);
    let reps = count(&p["replicates"]);
    let first = count(&p["seed"]);
    let steps = count(&p["steps"]);
    let n = count(&p["intervals"]);
    if !(1..=2).contains(&temps.len())
        || temps.first() == temps.get(1)
        || !(1..=4).contains(&reps)
        || !(1..=100000000).contains(&first)
        || !(2..=500).contains(&n)
        || !(20..=10000000).contains(&steps)
        || steps % n != 0
        || !matches!(count(&p["timestepFs"]), 1 | 2 | 4)
        || !temps.iter().all(|v| (275..=375).contains(&count(v)))
    {
        return None;
    }
    Some(
        temps
            .iter()
            .flat_map(|t| (first..first + reps).map(move |seed| (count(t), seed)))
            .collect(),
    )
}

pub(super) fn samples(p: &J, r: &J) -> bool {
    let n = count(&p["intervals"]);
    let stride = count(&p["steps"]) / n * count(&p["timestepFs"]);
    let traces = &r["traces"];
    [
        "ps",
        "kelvin",
        "bar",
        "volume",
        "density",
        "potential",
        "rmsd",
    ]
    .iter()
    .all(|&k| {
        let series = list(&traces[k]);
        series.len() == n + 1
            && series.iter().enumerate().all(|(i, v)| {
                v.as_f64().is_some_and(|x| {
                    x.is_finite() && (k != "ps" || (x - (i * stride) as f64 * 0.001).abs() < 1e-8)
                })
            })
    })
}

pub(super) fn index(d: &J, archive: &J) -> J {
    let p = &d["plan"];
    let planned = schedule(p);
    let jobs = planned.as_deref().unwrap_or_default();
    let runs = list(&d["runs"]);
    let leg = count(&d["leg"]);
    let mut issues = vec![];
    if planned.is_none() {
        issues.push("Invalid batch schedule");
    }
    if !d["leg"].is_u64()
        || leg != runs.len()
        || leg > jobs.len()
        || (leg > 0 && !d["runs"].is_array())
    {
        issues.push("Completed run count disagrees with the schedule or report");
    }
    if leg > 0 && !links::digest(&d["viewRevision"]) {
        issues.push("Missing saved trajectory revision");
    }
    let mut rows = vec![];
    for (i, &(temp, seed)) in jobs.iter().enumerate() {
        let mut row = json!({"temperature":temp,"seed":seed,"status":"Pending"});
        if let Some(r) = runs.get(i) {
            let diag = &r["diagnostics"];
            row["observed"] = json!({"temperature":r["temperature"],"seed":r["seed"],"samples":list(&r["traces"]["ps"]).len()});
            row["diagnostics"] = diag.clone();
            let state = if i >= leg || r["temperature"] != temp || r["seed"] != seed {
                "Run mismatch"
            } else if !samples(p, r) {
                "Sample mismatch"
            } else if !diagnosed(diag) {
                "Incomplete diagnostics"
            } else if !list(&diag["flags"]).is_empty() {
                "Review flags"
            } else {
                "Recorded"
            };
            row["status"] = state.into();
        } else if i < leg {
            row["status"] = "Missing run".into();
        }
        rows.push(row);
    }
    let mut source = json!({"model":p["model"]});
    let origin = match raw(&p["model"]) {
        "helix" => "Synthetic helix control",
        "1IEP" => {
            source["example"] = d["ablStart"].clone();
            if leg > 0
                && (p["run"] != d["ablStart"]["run"]
                    || p["rank"] != d["ablStart"]["rank"]
                    || !d["ablStart"]["score"].is_number())
            {
                issues.push("Example pose identity missing or inconsistent");
            }
            "Bundled 1IEP example"
        }
        "docking" => {
            let chem = &d["chemistry"];
            for key in [
                "archive",
                "model",
                "output",
                "ligand",
                "receptor",
                "preparation",
                "pose",
                "formula",
                "smiles",
                "charge",
                "run",
                "rank",
                "score",
                "graphToPose",
                "field",
                "histidines",
                "excluded",
                "terms",
                "warnings",
                "notes",
                "runtime",
                "ambertools",
                "rdkit",
            ] {
                source["preparationRecord"][key] = chem[key].clone();
            }
            let target = report::checked_pose(d, archive);
            source["matched"] = target.is_ok().into();
            match target {
                Ok((_, seed)) => {
                    source["dockingSeed"] = seed.into();
                    "Matched original archive, pose and preparation"
                }
                Err(reason) => reason,
            }
        }
        _ => {
            issues.push("Unknown source");
            "Unrecognized source"
        }
    };
    source["link"] = origin.into();
    #[cfg(target_os = "macos")]
    let protocol_hash = crate::document::source_hash(crate::validation::PROTOCOL);
    #[cfg(not(target_os = "macos"))]
    let protocol_hash = J::Null;
    json!({"schema":"oxiranyl-study-evidence/1","protocol":{"revision":2,"sha256":protocol_hash},
        "key":d["key"],"createdUTC":d["createdUTC"],"originalBuild":d["build"],"analysisVersion":d["analysisVersion"],
        "viewRevision":d["viewRevision"],"plan":p,"step":d["step"],"source":source,
        "scheduled":planned.as_ref().map(Vec::len),"reportedComplete":d["leg"],"observedRuns":runs.len(),
        "issues":issues,"rows":rows,"scientificValidation":"Unassessed",
        "scope":"Index of saved records only. Retain the original archive, local database and full report."})
}

fn draw(ui: &mut Ui, r: &J) -> bool {
    ui.heading("Study evidence");
    ui.label(plan_name(&r["plan"]));
    muted(ui, raw(&r["key"]));
    ui.horizontal_wrapped(|ui| {
        ui.strong(raw(&r["source"]["link"]));
        if let Some(seed) = r["source"]["dockingSeed"].as_u64() {
            ui.label(format!("Docking seed {seed}"));
        }
    });
    let prep = &r["source"]["preparationRecord"];
    if prep.is_object() {
        if prep["warnings"].as_u64() != Some(0) {
            ui.colored_label(
                crate::chart::ink(ui).threshold,
                "Check preparation warnings and assigned terms.",
            );
        }
        ui.collapsing("Source identifiers and preparation", |ui| {
            for k in [
                "archive",
                "pose",
                "model",
                "output",
                "ligand",
                "receptor",
                "preparation",
                "field",
                "histidines",
                "excluded",
                "warnings",
                "notes",
                "terms",
            ] {
                ui.strong(k);
                let v = &prep[k];
                ui.add(
                    egui::Label::new(
                        v.as_str()
                            .map(str::to_owned)
                            .unwrap_or_else(|| v.to_string()),
                    )
                    .wrap()
                    .selectable(true),
                );
            }
        });
    }
    heading(ui, "Batch schedule");
    for issue in list(&r["issues"]) {
        ui.colored_label(ui.visuals().error_fg_color, raw(issue));
    }
    for row in list(&r["rows"]) {
        ui.horizontal_wrapped(|ui| {
            ui.strong(label(row));
            if matches!(raw(&row["status"]), "Recorded" | "Pending") {
                ui.label(raw(&row["status"]));
            } else {
                ui.colored_label(crate::chart::ink(ui).threshold, raw(&row["status"]));
            }
            if let Some(n) = row["observed"]["samples"].as_u64() {
                muted(ui, format!("{n} samples"));
            }
        });
        if row["status"] == "Run mismatch" {
            ui.label(format!("Observed {}", label(&row["observed"])));
        }
        for flag in list(&row["diagnostics"]["flags"]) {
            ui.label(raw(flag));
        }
    }
    ui.separator();
    muted(ui,"Recorded means the scheduled run, sample grid and diagnostic fields are present. Convergence, binding and predictive accuracy remain unassessed.");
    muted(ui, raw(&r["scope"]));
    ui.button("Export evidence JSON…").clicked()
}
pub(super) fn show(ui: &mut Ui, jobs: &mut Jobs, d: &J) {
    let r = index(d, &jobs.custom);
    if draw(ui, &r) {
        jobs.status = save("study-evidence.json", &crate::provenance::export(&r));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> J {
        let mut runs = vec![];
        for (temp, seed) in [(298, 42), (298, 43), (350, 42), (350, 43)] {
            let mut traces = json!({"ps":[0,0.01,0.02]});
            for k in ["kelvin", "bar", "volume", "density", "potential", "rmsd"] {
                traces[k] = json!([1, 2, 3]);
            }
            runs.push(json!({"temperature":temp,"seed":seed,"traces":traces,
                "diagnostics":{"flags":[],"tailSamples":5,"tailMeanK":temp,"tailMeanBar":1,
                "densityChangePct":0,"offsetK":0,"halfChangeK":0}}));
        }
        json!({"key":"fixture","leg":4,"plan":{"model":"helix","temperatures":[298,350],
          "seed":42,"replicates":2,"steps":20,"intervals":2,"timestepFs":1},
          "viewRevision":"a".repeat(64),"runs":runs,"views":["excluded"],"build":"0.26.0"})
    }
    #[test]
    fn project_index_round_trip() {
        // The packaged Python control optionally passes its synthetic archive
        // projection through this exact native exporter over a local pipe.
        let mut d=fixture();
        if std::env::var_os("OXIRANYL_SYNTHETIC_INDEX").is_some(){
            let input:J=serde_json::from_reader(std::io::stdin().lock()).unwrap();
            let src=&input["chemistry"];
            d["chemistry"]=src.clone();
            d["startingPose"]=src.clone();
            for k in ["key","plan","createdUTC"] {d[k]=input[k].clone();}
            d["step"]=0.into();
            d["leg"]=1.into();
            d["runs"].as_array_mut().unwrap().truncate(1);
            d["runs"][0]["traces"]["ps"]=json!([0,0.02,0.04]);
            d["runs"][0]["diagnostics"]=J::Null;
            d["analysisVersion"]="0.28.0".into();
            let result=index(&d,&input["archive"]);
            assert_eq!(result["source"]["matched"],true);
            assert_eq!(result["rows"][0]["status"],"Incomplete diagnostics");
            println!("INDEX={}",result);
        } else {
            d["chemistry"]=json!({"smiles":"CCO","notes":[]});
            d["plan"]["model"]="docking".into();
            let result=index(&d,&J::Null);
            assert_eq!(result["source"]["preparationRecord"]["smiles"],"CCO");
            assert_eq!(result["source"]["matched"],false);
        }
    }
    #[test]
    fn schedule_includes_unfinished_and_repeated_seeds_across_temperatures() {
        let mut d = fixture();
        let r = index(&d, &J::Null);
        assert!(list(&r["issues"]).is_empty());
        assert!(list(&r["rows"]).iter().all(|x| x["status"] == "Recorded"));
        d["runs"].as_array_mut().unwrap().truncate(1);
        d["leg"] = json!(1);
        let mut r = index(&d, &J::Null);
        assert_eq!(r["scheduled"], 4);
        assert_eq!(r["rows"][1]["status"], "Pending");
        assert_eq!(r["rows"][2]["seed"], 42);
        d["leg"] = json!(0);
        d["runs"] = J::Null;
        r = index(&d, &J::Null);
        assert!(list(&r["rows"]).iter().all(|x| x["status"] == "Pending"));
        assert!(list(&r["issues"]).is_empty());
    }
    #[test]
    fn broken_and_legacy_records_never_default_to_clean() {
        let mut d = fixture();
        d["runs"][1] = d["runs"][0].clone();
        d["runs"][2]["traces"]["ps"] = json!([0, 0.005, 0.02]);
        d["runs"][3]["traces"]["kelvin"] = json!([1, 2]);
        d["runs"][0]["diagnostics"]["tailMeanK"] = J::Null;
        let r = index(&d, &J::Null);
        for (i, v) in [
            "Incomplete diagnostics",
            "Run mismatch",
            "Sample mismatch",
            "Sample mismatch",
        ]
        .iter()
        .enumerate()
        {
            assert_eq!(r["rows"][i]["status"], *v);
        }
        d["runs"].as_array_mut().unwrap().pop();
        let r = index(&d, &J::Null);
        assert!(!list(&r["issues"]).is_empty());
        assert_eq!(r["rows"][3]["status"], "Missing run");
        d["plan"]["replicates"] = json!(u64::MAX);
        assert!(index(&d, &J::Null)["scheduled"].is_null());
    }
    #[test]
    fn export_retains_flags_and_build_and_excludes_trajectory() {
        let mut d = fixture();
        d["runs"][1]["diagnostics"]["flags"] = json!(["Example flag"]);
        let r = index(&d, &J::Null);
        let export: J = serde_json::from_slice(&crate::provenance::export(&r)).unwrap();
        assert_eq!(export["originalBuild"], "0.26.0");
        assert!(export["exportedBy"].is_object());
        assert_eq!(export["scientificValidation"], "Unassessed");
        assert_eq!(export["rows"][1]["status"], "Review flags");
        assert!(export.get("views").is_none());
        let mut panel = crate::ui_test::Panel::new(360.);
        panel.show(|ui| {
            draw(ui, &r);
        });
        panel.label("Example flag");
        panel.label("Export evidence JSON…");
    }
}
