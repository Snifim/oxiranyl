//! Derived index only. Keep the archive, checkpoint and full report separately.
use super::*;

pub(super) fn physical_reading(r: &J) -> bool {
    r["kelvin"].as_f64().is_some_and(|k| k > 0. && k < 1000.)
        && r["bar"].is_number() && num(&r["density"]) > 0.
}

fn late_readings(batch: &J, leg: usize) -> Result<Vec<&J>, &'static str> {
    let eq = count(&batch["plan"]["equil"]);
    if !(25..=1_000_000).contains(&eq) {
        return Err("Inconsistent diagnostics");
    }
    let mut previous = eq;
    let mut rows = Vec::new();
    for row in list(&batch["log"]).iter().filter(|r| r["phase"] == "NPT") {
        if !row["leg"].is_u64() {
            return Err("Inconsistent diagnostics");
        }
        if row["leg"] != leg {
            continue;
        }
        let step = count(&row["step"]);
        if step <= previous || step > 2 * eq || !physical_reading(row) {
            return Err("Inconsistent diagnostics");
        }
        previous = step;
        if (6..=10).any(|i| step == eq + (i * eq).div_ceil(10)) {
            rows.push(row);
        }
    }
    Ok(rows)
}

pub(super) fn screen(batch: &J, leg: usize) -> &'static str {
    let plan = &batch["plan"];
    let run = &batch["runs"][leg];
    let d = &run["diagnostics"];
    if !(25..=1_000_000).contains(&count(&plan["equil"]))
        || !run["temperature"].is_number()
        || !samples(plan, run)
    {
        return "Incomplete diagnostics";
    }
    if schedule(plan).and_then(|jobs| jobs.get(leg).copied())
        != Some((count(&run["temperature"]), count(&run["seed"])))
    {
        return "Inconsistent diagnostics";
    }
    let tail = match late_readings(batch, leg) {
        Ok(rows) => rows,
        Err(reason) => return reason,
    };
    let trace = list(&run["traces"]["kelvin"]);
    let half = trace.len() / 2;
    let mean = |v: &[J]| v.iter().map(num).sum::<f64>() / v.len() as f64;
    let offset = mean(trace) - num(&run["temperature"]);
    let drift = mean(&trace[trace.len() - half..]) - mean(&trace[..half]);
    if run["means"]["kelvin"]
        .as_f64()
        .is_none_or(|v| (v - mean(trace)).abs() > 1e-6)
    {
        return "Inconsistent diagnostics";
    }
    if d.is_null() {
        return "Incomplete diagnostics";
    }
    let late_fields = ["tailMeanK", "tailMeanBar", "densityChangePct"];
    if !d
        .as_object()
        .is_some_and(|o| o.len() == 7 && late_fields.iter().all(|k| o.contains_key(*k)))
    {
        return "Inconsistent diagnostics";
    }
    let flags = list(&d["flags"]);
    let missing = |label: &str| !flags.iter().any(|v| v == label);
    if !d["flags"].is_array()
        || flags.iter().any(|v| raw(v).trim().is_empty())
        || !d["offsetK"].is_number()
        || !d["halfChangeK"].is_number()
        || (offset - num(&d["offsetK"])).abs() > 1e-6
        || (drift - num(&d["halfChangeK"])).abs() > 1e-6
        || (num(&plan["equil"]) * num(&plan["timestepFs"]) < 50000.
            && missing("Preparation below 50 ps per stage"))
        || ((offset.abs() > 5. + 1e-10 || num(&d["offsetK"]).abs() > 5.)
            && missing("Mean temperature outside ±5 K"))
    {
        return "Inconsistent diagnostics";
    }
    let Some(n @ 0..=5) = d["tailSamples"].as_u64() else {
        return "Inconsistent diagnostics";
    };
    if n < 5 {
        if n as usize != tail.len()
            || late_fields.iter().any(|k| !d[*k].is_null())
            || missing(&format!(
                "Late NPT unavailable · {n} of 5 required readings saved"
            ))
        {
            return "Inconsistent diagnostics";
        }
        return "Incomplete diagnostics";
    }
    // A stale five-reading summary cannot restore readings absent from the log.
    if late_fields
        .iter()
        .any(|k| !d[*k].is_null() && !d[*k].is_number())
    {
        return "Inconsistent diagnostics";
    }
    if tail.len() < 5 || late_fields.iter().any(|k| d[*k].is_null()) {
        return "Incomplete diagnostics";
    }
    // Producer samples NPT end and frame zero from the very same State.
    // Test the three channels preserved by both index formats.
    if ["kelvin","bar","density"].into_iter().any(|k| {
        run["traces"][k][0].as_f64().is_none_or(|v| (v-num(&tail[4][k])).abs()>1e-6)
    }) { return "Inconsistent diagnostics"; }
    let late_mean = |k: &str| tail.iter().map(|r| num(&r[k])).sum::<f64>() / 5.;
    let first = num(&tail[0]["density"]);
    let change = 100. * (num(&tail[4]["density"]) - first) / first;
    if !change.is_finite()
        || (num(&d["densityChangePct"]) - change).abs() > 1e-6
        || (num(&d["tailMeanK"]) - late_mean("kelvin")).abs() > 1e-6
        || (num(&d["tailMeanBar"]) - late_mean("bar")).abs() > 1e-6
        || ((change.abs() > 2. + 1e-10 || num(&d["densityChangePct"]).abs() > 2.)
            && missing("Late density change above 2%"))
    {
        "Inconsistent diagnostics"
    } else if flags.is_empty() {
        "Recorded"
    } else {
        "Review flags"
    }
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
        || !valid_step(p)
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

fn valid_step(p: &J) -> bool {
    match count(&p["timestepFs"]) {
        1 | 2 => p.get("hmr").is_none() && p.get("hydrogenMassDa").is_none(),
        4 => p["hmr"] == true && p["hydrogenMassDa"] == 3,
        _ => false,
    }
}

const CHANNELS: [&str; 7] = [
    "ps",
    "kelvin",
    "bar",
    "volume",
    "density",
    "potential",
    "rmsd",
];

pub(super) fn samples(p: &J, r: &J) -> bool {
    let n = count(&p["intervals"]);
    if !(2..=500).contains(&n)
        || count(&p["steps"]) % n != 0
        || !(20..=10_000_000).contains(&count(&p["steps"]))
        || !valid_step(p)
    {
        return false;
    }
    let stride = count(&p["steps"]) / n * count(&p["timestepFs"]);
    let traces = &r["traces"];
    CHANNELS.iter().all(|&k| {
        let series = list(&traces[k]);
        series.len() == n + 1
            && series.iter().enumerate().all(|(i, v)| {
                v.as_f64().is_some_and(|x| {
                    x.is_finite()
                        && match k {
                            "ps" => (x - (i * stride) as f64 * 0.001).abs() < 1e-8,
                            "rmsd" => x >= 0.,
                            "volume" => x > 8.,
                            "density" => x > 0.,
                            "kelvin" => x > 0. && x < 1000.,
                            _ => true,
                        }
                })
            })
    })
}

pub(super) fn valid_progress(d: &J, scheduled: usize) -> bool {
    let p = &d["plan"];
    let runs = list(&d["runs"]);
    let eq = count(&p["equil"]);
    (25..=1_000_000).contains(&eq)
        && d["leg"] == runs.len()
        && runs.len() <= scheduled
        && d["step"]
            .as_u64()
            .is_some_and(|x| x < (2 * eq + count(&p["steps"])) as u64)
        && (runs.len() < scheduled || d["step"] == 0)
        && (runs.is_empty() || links::digest(&d["viewRevision"]))
}

// Preserve exact JSON bytes across serializers. This is a local consistency
// check, not proof of origin. No coordinates or restart frames are included.
#[cfg(target_os = "macos")]
fn add_record(row: &mut J, d: &J, leg: usize, run: &J) {
    let npt: Vec<_> = list(&d["log"])
        .iter()
        .filter(|r| r["phase"] == "NPT" && r["leg"] == leg)
        .map(|r| {
            json!({"leg":leg,"phase":"NPT","step":r["step"],"kelvin":r["kelvin"],
                        "bar":r["bar"],"density":r["density"]})
        })
        .collect();
    let mut traces = json!({});
    for channel in CHANNELS {
        traces[channel] = run["traces"][channel].clone();
    }
    let text = json!({"key":d["key"],"revision":d["viewRevision"],"plan":d["plan"],
                      "leg":leg,"temperature":run["temperature"],"seed":run["seed"],
                      "diagnostics":run["diagnostics"],"meanK":run["means"]["kelvin"],
                      "traces":traces,"npt":npt})
    .to_string();
    row["recordSHA256"] = crate::document::source_hash(&text).into();
    row["screenRecord"] = text.into();
}

pub(super) fn index(d: &J, archive: &J) -> J {
    build_index(d, archive, cfg!(target_os = "macos"))
}

fn build_index(d: &J, archive: &J, include_records: bool) -> J {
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
    let end = count(&p["equil"]).saturating_mul(2).saturating_add(count(&p["steps"]));
    if !d["step"].is_u64() || count(&d["step"]) >= end || (leg == jobs.len() && d["step"] != 0) {
        issues.push("Invalid batch progress");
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
            } else {
                screen(d, i)
            };
            row["status"] = state.into();
            if cfg!(target_os="macos") {
                row["observed"]["late"] = json!(late_readings(d,i).ok().map(|v| v.len()));
            }
            #[cfg(target_os = "macos")]
            if include_records {
                add_record(&mut row,d,i,r);
            }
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
                    "Matched archive and pose · preparation ID recorded"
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
    let schema = if include_records {"oxiranyl-study-evidence/2"} else {"oxiranyl-study-evidence/1"};
    json!({"schema":schema,"protocol":{"revision":2,"sha256":protocol_hash},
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
                if let Some(late) = row["observed"]["late"].as_u64() {
                    muted(ui, format!("{late} of 5 late NPT readings"));
                }
            }
        });
        if row["status"] == "Run mismatch" {
            ui.label(format!("Observed {}", label(&row["observed"])));
        }
        if row["observed"].is_object() && row["diagnostics"].is_null() {
            muted(ui, "Saved diagnostic warnings unavailable");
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
    let r = build_index(d, &jobs.custom, false);
    if draw(ui, &r) {
        let export = index(d, &jobs.custom);
        jobs.status = save("study-evidence.json", &crate::provenance::export(&export));
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    pub(in crate::dynamics::solvent) fn fixture() -> J {
        let mut runs = vec![];
        let mut log = vec![];
        for (temp, seed) in [(298, 42), (298, 43), (350, 42), (350, 43)] {
            for i in 1..=5 {
                log.push(json!({"leg":runs.len(),"phase":"NPT","step":50000+5000*(i+5),
                                "density":1,"kelvin":temp,"bar":1}));
            }
            let mut traces = json!({"ps":[0,0.01,0.02]});
            for k in ["kelvin", "bar", "volume", "density", "potential", "rmsd"] {
                traces[k] = json!([1, 2, 3]);
            }
            traces["volume"]=json!([9,10,11]);
            traces["kelvin"]=json!([temp,temp,temp]);
            runs.push(json!({"temperature":temp,"means":{"kelvin":temp},"seed":seed,"traces":traces,
                "diagnostics":{"flags":[],"tailSamples":5,"tailMeanK":temp,"tailMeanBar":1,
                "densityChangePct":0,"offsetK":0,"halfChangeK":0}}));
        }
        json!({"key":"fixture","log":log,"leg":4,"step":0,"plan":{"equil":50000,"model":"helix","temperatures":[298,350],
          "seed":42,"replicates":2,"steps":20,"intervals":2,"timestepFs":1},
          "viewRevision":"a".repeat(64),"runs":runs,"views":["excluded"],"build":"0.26.0"})
    }
    #[test]
    fn boundary_swap_cannot_pass_even_with_unchanged_npt_mean(){
        for key in ["bar","kelvin","density"] {
            let mut batch=fixture();
            batch["runs"][0]["traces"][key][0]=json!(3.5);
            assert_eq!(screen(&batch,0),"Inconsistent diagnostics");
        }
        let mut batch=fixture();
        batch["log"][4]["bar"]=json!(1.1);
        batch["log"][3]["bar"]=json!(0.9);
        assert_eq!(screen(&batch,0),"Inconsistent diagnostics");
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
            d["log"]=json!([]);
            d["runs"].as_array_mut().unwrap().truncate(1);
            d["runs"][0]["traces"]["ps"]=json!([0,0.02,0.04]);
            d["runs"][0]["traces"]["migration"]=json!([0,1,2]);
            d["runs"][0]["diagnostics"]=J::Null;
            d["analysisVersion"]=env!("CARGO_PKG_VERSION").into();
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

#[test]
fn matched_means_cannot_rescue_invalid_readings() {
    let mut d = tests::fixture();
    d["log"][0]["kelvin"]=json!(0);
    d["log"][1]["kelvin"]=json!(596);
    assert_eq!(screen(&d,0),"Inconsistent diagnostics");
    d["log"][5]["bar"]=json!(-3);
    d["log"][6]["bar"]=json!(5);
    assert_eq!(screen(&d,1),"Recorded");
    for value in [J::Null,json!(-1)] {
        d["runs"][1]["traces"]["rmsd"][0]=value;
        assert!(!samples(&d["plan"],&d["runs"][1]));
    }
}

#[test]
fn recorded_diagnostics_require_matching_phase_readings() {
    let mut d = tests::fixture();
    d["log"][0]["step"] = d["log"][1]["step"].clone();
    d["log"][5]["density"] = json!(1.01);
    d["log"][10]["bar"] = json!(2);
    d["log"][15]["kelvin"] = json!(355);
    for i in 0..4 {
        assert_eq!(screen(&d,i), "Inconsistent diagnostics");
    }
    let mut d = tests::fixture();
    d["log"][4]["phase"] = json!("Sampling");
    assert_eq!(screen(&d,0), "Incomplete diagnostics");
    assert_eq!(screen(&d,1), "Recorded");
    d["plan"]["steps"] = json!(21);
    assert_eq!(screen(&d,1), "Incomplete diagnostics");
}

#[test]
fn five_early_readings_do_not_resolve_missing_late_diagnostics() {
    let mut early=tests::fixture();
    for i in 0..5 {
        early["log"][i]["step"] = json!(50000+5000*(i+1));
    }
    assert_eq!(screen(&early,0),"Incomplete diagnostics");
    let mut gap=tests::fixture();
    gap["log"][3]["step"]=json!(94999);
    assert_eq!(screen(&gap,0),"Incomplete diagnostics");
}

#[test]
fn diagnostics_are_consistent_with_traces_and_thresholds() {
    let mut d = tests::fixture();
    for sign in [1., -1.] {
        let temp = 298. + sign*5.;
        let r = &mut d["runs"][0];
        r["means"]["kelvin"] = json!(temp);
        r["traces"]["kelvin"] = json!([temp,temp,temp]);
        r["diagnostics"]["offsetK"] = json!(sign*5.);
        r["diagnostics"]["densityChangePct"] = json!(sign*2.);
        d["log"][4]["density"] = json!(1. + sign*0.02);
        d["runs"][0]["traces"]["density"][0]=d["log"][4]["density"].clone();
        d["log"][4]["kelvin"]=json!(temp);
        d["runs"][0]["diagnostics"]["tailMeanK"]=json!(298.+sign);
        assert_eq!(index(&d,&J::Null)["rows"][0]["status"],"Recorded");
        d["runs"][0]["diagnostics"]["densityChangePct"] = json!(sign*2.01);
        d["log"][4]["density"] = json!(1. + sign*0.0201);
        d["runs"][0]["traces"]["density"][0]=d["log"][4]["density"].clone();
        assert_eq!(index(&d,&J::Null)["rows"][0]["status"],"Inconsistent diagnostics");
    }
    d = tests::fixture();
    d["runs"][0]["traces"]["kelvin"] = json!([297,298,299]);
    d["runs"][1]["traces"]["kelvin"] = json!([304,304,304]);
    d["runs"][1]["means"]["kelvin"] = json!(304);
    d["runs"][1]["diagnostics"]["offsetK"] = json!(6);
    d["runs"][2]["diagnostics"]["offsetK"] = json!(1);
    for row in &list(&index(&d,&J::Null)["rows"])[..3] {
        assert_eq!(row["status"],"Inconsistent diagnostics");
    }
    d["plan"]["equil"]=49999.into();
    for i in 0..5 {
        d["log"][15+i]["step"] = json!(49999 + ((i+6)*49999+9)/10);
    }
    assert_eq!(index(&d,&J::Null)["rows"][3]["status"],"Inconsistent diagnostics");
    d["runs"][3]["diagnostics"]["flags"]=json!(["Preparation below 50 ps per stage"]);
    assert_eq!(index(&d,&J::Null)["rows"][3]["status"],"Review flags");
}

#[test]
fn summaries_cannot_mask_threshold_crossings_or_bad_partial_steps() {
    let mut d = tests::fixture();
    d["runs"][0]["traces"]["kelvin"] = json!([303.0000001, 303.0000001, 303.0000001]);
    d["runs"][0]["means"]["kelvin"] = json!(303);
    d["runs"][0]["diagnostics"]["offsetK"] = json!(5);
    d["runs"][1]["diagnostics"]["densityChangePct"] = json!(2.);
    d["log"][9]["density"] = json!(1.020000001);
    d["runs"][2]["diagnostics"] = J::Null;
    d["log"][10]["step"] = d["log"][11]["step"].clone();
    for i in 0..3 {
        assert_eq!(screen(&d, i), "Inconsistent diagnostics");
    }
}

#[cfg(target_os = "macos")]
#[test]
fn diagnostic_evidence_bridge() {
    let mut d = tests::fixture();
    d["runs"].as_array_mut().unwrap().truncate(3);
    d["leg"] = json!(3);
    d["log"].as_array_mut().unwrap().truncate(11);
    d["runs"][0]["traces"]["migration"] = json!([0, 1, 2]);
    d["runs"][1]["diagnostics"]["flags"] = json!(["Review example"]);
    d["runs"][2]["diagnostics"] = json!({"offsetK":0,"halfChangeK":0,
        "tailMeanK":null,"tailMeanBar":null,"densityChangePct":null,"tailSamples":1,
        "flags":["Late NPT unavailable · 1 of 5 required readings saved"]});
    let doc = index(&d, &J::Null);
    assert_eq!(doc["schema"], "oxiranyl-study-evidence/2");
    for (i, state) in [
        "Recorded",
        "Review flags",
        "Incomplete diagnostics",
        "Pending",
    ]
    .iter()
    .enumerate()
    {
        let row = &doc["rows"][i];
        assert_eq!(row["status"], *state);
        if i == 3 {
            assert!(row.get("screenRecord").is_none());
            continue;
        }
        let text = raw(&row["screenRecord"]);
        assert_eq!(row["recordSHA256"], crate::document::source_hash(text));
        let rec: J = serde_json::from_str(text).unwrap();
        assert_eq!(rec["leg"], i);
        assert_eq!(rec["revision"], d["viewRevision"]);
        assert_eq!(rec["traces"].as_object().unwrap().len(), CHANNELS.len());
        for name in CHANNELS {
            assert_eq!(rec["traces"][name], d["runs"][i]["traces"][name]);
        }
        assert_eq!(list(&rec["npt"]).len(), if i == 2 { 1 } else { 5 });
    }
    if std::env::var_os("OXIRANYL_DIAGNOSTIC_FIXTURE").is_some() {
        println!("DIAGNOSTICS={doc}");
    }
}

#[test]
fn missing_or_null_summary_fields_and_warning_boundaries() {
    let mut d = tests::fixture();
    d["runs"][0]["diagnostics"]["tailMeanK"] = J::Null;
    assert_eq!(screen(&d, 0), "Incomplete diagnostics");
    d["runs"][0]["diagnostics"]
        .as_object_mut()
        .unwrap()
        .remove("tailMeanK");
    assert_eq!(screen(&d, 0), "Inconsistent diagnostics");
    for delta in [-1e-7, 0., 1e-12, 1e-7] {
        let value = 303. + delta;
        d["runs"][1]["traces"]["kelvin"] = json!([value, value, value]);
        d["log"][9]["kelvin"]=json!(value);
        d["runs"][1]["diagnostics"]["tailMeanK"]=json!((298.*4.+value)/5.);
        d["runs"][1]["means"]["kelvin"] = json!(303);
        d["runs"][1]["diagnostics"]["offsetK"] = json!(5);
        assert_eq!(
            screen(&d, 1),
            if delta > 1e-10 {
                "Inconsistent diagnostics"
            } else {
                "Recorded"
            }
        );
    }
}
