//! A report is an immutable snapshot of one state in one project revision.
use super::*;

pub(super) fn matches(reply: &J, project: &J, selected: &str) -> bool {
    let r = &reply["studyReport"];
    r["schema"] == "oxiranyl-study-report/1"
        && project["id"].is_string()
        && project["rev"].is_u64()
        && r["project"] == project["id"]
        && r["rev"] == project["rev"]
        && r["state"] == selected
        && list(&project["states"]).iter().any(|s| {
            s["id"] == selected
                && s["binding"]["sourceSHA256"].is_string()
                && s["binding"]["sourceSHA256"] == r["source"]
                && s["original"].is_string()
                && s["original"] == r["original"]
                && s["binding"]["record"]
                    .as_u64()
                    .and_then(|n| n.checked_add(1))
                    .is_some_and(|n| r["record"] == n)
        })
        && r["archives"].is_array()
        && list(&r["archives"]).iter().all(|a| {
            a["poses"].is_array()
                && list(&a["poses"]).iter().all(|p| {
                    p["batches"].is_array()
                        && list(&p["batches"]).iter().all(|b| {
                            b["snapshots"].as_array().is_some_and(|rows| {
                                !rows.is_empty()
                                    && rows.iter().all(|s| checked_usage(s, &a["imported"]))
                            })
                        })
                })
        })
        && !val(&reply["document"]).is_empty()
}

fn count(n: &J, singular: &str, plural: &str) -> String {
    format!(
        "{n} {}",
        if n.as_u64() == Some(1) {
            singular
        } else {
            plural
        }
    )
}

pub(super) fn show(ui: &mut Ui, p: &J, state: &J, reply: &J, job: &mut J) {
    let ready = matches(reply, p, val(&state["id"]));
    ui.horizontal_wrapped(|ui| {
        if ui
            .button("Check study links")
            .on_hover_text("Recheck the saved archives and MD records for this state")
            .clicked()
        {
            *job = json!({"op":"study_report","state":state["id"]});
        }
        if ready && ui.button("Export checked report…").clicked() {
            *job = json!({"saveStudyReport":true});
        }
    });
    if !ready {
        ui.weak("Saved summaries · Unchecked. Choose Check study links to verify this state and see poses with and without MD.");
        results(ui, p, state, true, job);
        return;
    }
    let r = &reply["studyReport"];
    let c = &r["counts"];
    ui.strong(format!(
        "{} of {} linked   ·   {}   ·   {}",
        c["linkedPoses"],
        count(&c["poses"], "pose", "poses"),
        count(&c["batches"], "MD batch", "MD batches"),
        count(&c["revisions"], "saved revision", "saved revisions")
    ));
    ui.weak(format!(
        "Project v{}   ·   State {}   ·   {}",
        r["rev"],
        short(&r["state"]),
        count(&c["archives"], "docking archive", "docking archives")
    ));
    ui.weak("Registry order. Revisions can repeat runs. Open Linked batches for current progress. Vina scores cannot establish affinity.");
    if list(&r["archives"]).is_empty() {
        ui.label("No saved docking archive for this state.");
    }
    for (index, a) in list(&r["archives"]).iter().enumerate() {
        ui.push_id(val(&a["id"]), |ui| {
            ui.separator();
            ui.strong(format!("Archive {}   ·   {}   ·   Receptor {}",index + 1,short(&a["archive"]),short(&a["receptor"])));
            if a["imported"] == true {
                ui.label("Imported archive · origin unverified");
            }
            for t in list(&a["attempts"]) {
                ui.label(format!("Run {}   ·   Docking seed {}   ·   {}   ·   {}",
                          t["run"],t["seed"],val(&t["status"]),count(&t["count"], "pose", "poses")));
            }
            for pose in list(&a["poses"]) {
                ui.push_id(val(&pose["id"]), |ui| {
                    ui.group(|ui| {
                        ui.horizontal_wrapped(|ui| {
                            if ui.button(format!("Run {} · Pose {} · Archive {}",pose["run"],pose["rank"],index + 1)).clicked() {
                                *job=json!({"op":"pose","state":r["state"],"id":a["id"],"pose":pose["id"]});
                            }
                            ui.label(format!("Vina {} kcal/mol",number(&pose["score"])));
                            if list(&pose["batches"]).is_empty() {
                                ui.weak("No saved MD link");
                            }
                        });
                        for batch in list(&pose["batches"]) {
                            ui.push_id(val(&batch["key"]), |ui| {
                                let snapshots = list(&batch["snapshots"]);
                                ui.strong(format!("MD   ·   {}",val(&batch["key"])));
                                if batch["field"].is_string() { ui.weak(val(&batch["field"])); }
                                if batch["notes"].is_null() { ui.weak("Preparation warnings unavailable"); }
                                for note in list(&batch["notes"]) { ui.label(val(note)); }
                                for (position, saved) in snapshots.iter().enumerate() {
                                    ui.push_id(val(&saved["revision"]), |ui| {
                                        ui.separator();
                                        ui.weak(format!("Link {} of {}   ·   {}   ·   Revision {}",position + 1,snapshots.len(),val(&saved["created"]),short(&saved["revision"])));
                                        if saved["imported"] == true { ui.label("Imported link · origin unverified"); }
                                        ui.weak("Saved summary · Resume requires the original checkpoint");
                                        if saved["usage"]["compare"]==true {
                                            ui.label("Descriptive replicate comparison only · equilibrium unproven");
                                        } else {
                                            ui.strong(format!("Comparison withheld · {}",val(&saved["usage"]["reason"])));
                                        }
                                        saved_schedule(ui,saved);
                                    });
                                }
                            });
                        }
                    });
                });
            }
        });
    }
    ui.collapsing("Original records and JSON exports", |ui| {
        results(ui, p, state, true, job)
    });
}

fn checked_usage(s: &J, imported: &J) -> bool {
    let u = &s["usage"];
    if !imported.is_boolean()
        || !s["imported"].is_boolean()
        || !s["historical"].is_boolean()
        || !s["runs"].is_array()
        || u["view"] != true
        || u["resume"] != false
        || u.get("reason").is_none()
    {
        return false;
    }
    let runs = list(&s["runs"]);
    let reason = if imported == true || s["imported"] == true {
        Some("Imported origin unverified")
    } else if s["historical"] == true {
        Some("Historical summary without readings")
    } else if runs.is_empty() || s["complete"] != runs.len() {
        Some("Incomplete schedule")
    } else if runs.iter().any(|r| {
        r["status"] != "Recorded"
            || r["late"] != 5
            || r["flagsAvailable"] != true
            || !r["flags"].as_array().is_some_and(Vec::is_empty)
    }) {
        Some("Review warnings or missing diagnostics")
    } else {
        let mut seen = std::collections::BTreeMap::<u64, std::collections::BTreeSet<u64>>::new();
        for run in runs {
            let (Some(t), Some(seed)) = (run["temperature"].as_u64(), run["seed"].as_u64()) else {
                return false;
            };
            seen.entry(t).or_default().insert(seed);
        }
        (seen.values().any(|v| v.len() < 2)
            || seen.values().map(|v| v.len()).sum::<usize>() != runs.len())
        .then_some("Need distinct replicate seeds per temperature")
    };
    u["reason"] == json!(reason) && u["compare"] == reason.is_none()
}

#[test]
fn summary_permissions_agree_with_worker_and_reject_forged_decisions() {
    for case in list(&serde_json::from_str(include_str!("../../../tests/usage_0200.json")).unwrap())
    {
        let runs:Vec<_>=list(&case["seeds"]).iter().enumerate().map(|(i,seed)|json!({
            "seed":seed, "temperature":if i>0 && case["secondTemperature"]==true{350}else{298},
            "status":"Recorded","flagsAvailable":true,"flags":list(&case["flags"]),
            "late":case["late"].as_u64().unwrap_or(5)
        })).collect();
        let ok = case["reason"].is_null();
        let mut s = json!({"complete":case["complete"].as_u64().unwrap_or(runs.len() as u64),
            "runs":runs,"historical":case["historical"]==true,"imported":case["imported"]==true,
            "usage":{"view":true,"resume":false,"compare":ok,"reason":case["reason"]}});
        let imported = json!(case["parentImported"] == true);
        assert!(checked_usage(&s, &imported), "{case}");
        s["usage"]["compare"] = (!ok).into();
        assert!(!checked_usage(&s, &imported));
        s["usage"]["compare"] = ok.into();
        s["usage"]["resume"] = true.into();
        assert!(!checked_usage(&s, &imported));
    }
}
