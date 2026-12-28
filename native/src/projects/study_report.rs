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
        && list(&project["states"]).iter().any(|s| s["id"] == selected)
        && r["archives"].is_array()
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
