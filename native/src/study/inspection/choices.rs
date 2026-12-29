use super::*;

pub(in crate::study) fn partial(ui: &mut Ui, entries: &[J], scoped: bool) {
    if entries.is_empty() {
        return;
    }
    let scope = if scoped {
        "Retained protein"
    } else {
        "Original protein"
    };
    ui.colored_label(
        ui.visuals().warn_fg_color,
        format!("{scope} · {} occupancy flags", entries.len()),
    );
    small(ui, "A retained atom without a full measured position blocks void search. Choosing an alternate elsewhere cannot repair it.");
    ui.collapsing("Atoms to review", |ui| {
        egui::ScrollArea::vertical()
            .id_salt("partial")
            .max_height(142.)
            .show(ui, |ui| {
                for a in entries {
                    if scoped {
                        ui.label(format!(
                            "{}:{} {} · {}  {:.2}%",
                            string(&a[0]),
                            a[1],
                            string(&a[2]),
                            string(&a[3]),
                            num(&a[4]) * 100.
                        ));
                    } else {
                        ui.label(format!(
                            "{} · {}  {:.2}%",
                            string(&a["residue"]),
                            string(&a["atom"]),
                            num(&a["occupancy"]) * 100.
                        ));
                    }
                }
            });
    });
}

fn complete(rows: &[J], states: &J) -> bool {
    states.as_object().is_some_and(|s| s.len() == rows.len())
        && rows.iter().all(|r| {
            let choice = &states[string(&r["residue"])];
            choice.is_string()
                && list(&r["options"])
                    .iter()
                    .any(|o| o["usable"] == true && o["state"] == *choice)
        })
}

fn preset(report: &J, second: bool) -> Option<J> {
    let mut result = json!({});
    let mut distinct = false;
    if !string(&report["linkHold"]).is_empty() {
        return None;
    }
    for group in list(&report["linked"]) {
        let options = list(&group["options"]);
        distinct |= options.len() > 1;
        let choice = options
            .get(usize::from(second && options.len() > 1))?
            .as_str()?;
        for k in list(&group["members"]) {
            if !result[k.as_str()?].is_null() {
                return None;
            }
            result[k.as_str()?] = json!(choice);
        }
    }
    (complete(list(&report["groups"]), &result) && (!second || distinct)).then_some(result)
}

fn split(g: &J, states: &J) -> bool {
    let mut selected = list(&g["members"])
        .iter()
        .filter_map(|k| states[string(k)].as_str());
    let first = selected.next();
    selected.any(|x| Some(x) != first)
}

pub(super) fn summary(ui: &mut Ui, r: &J, states: &J) -> bool {
    let rows = list(&r["groups"]);
    if rows.is_empty() {
        return true;
    }
    let count = rows
        .iter()
        .filter(|row| states[string(&row["residue"])].is_string())
        .count();
    let linked = list(&r["linked"]);
    let tied = linked.iter().filter(|g| g["tied"] == true).count();
    let mixed = linked.iter().filter(|g| split(g, states)).count();
    let missing = linked
        .iter()
        .filter(|g| list(&g["options"]).is_empty())
        .count();
    ui.label(format!(
        "{count}/{} chosen · {tied} ties · {mixed} split groups",
        rows.len()
    ));
    if missing > 0 || mixed > 0 || !string(&r["linkHold"]).is_empty() {
        ui.colored_label(ui.visuals().warn_fg_color,
            format!("{missing} groups lack a shared choice. Review independent selections and peptide continuity."));
    }
    if !list(&r["partialSites"]).is_empty() {
        ui.label(format!(
            "{} occupancy flags remain in the source.",
            list(&r["partialSites"]).len()
        ));
    }
    complete(rows, states)
}

// Displaying a suggestion has no effect on the current draft or the active study.
pub(super) fn controls(ui: &mut Ui, report: &J, states: &mut J, undo: &mut Option<J>) -> bool {
    let linked = list(&report["linked"]);
    let mut proposal = None;
    ui.label(format!("{} linked groups", linked.len()));
    small(ui,"Consecutive entries on a chain or alternate heavy atoms within 4 Å share a proposed label. This is a hypothesis. Matching letters do not establish correlated motion.");
    if !string(&report["linkHold"]).is_empty() {
        ui.label(string(&report["linkHold"]));
    }
    ui.collapsing("Preview shared labels", |ui| {
        small(ui,"Mean occupancy across residues. Ties use alphabetical order only. Second choices keep the first label where there is no alternative.");
        for (i,g) in linked.iter().enumerate() {
            let options=list(&g["options"]);
            ui.strong(format!("Group {}{}",i+1,if g["tied"]==true {" · tie"} else {""}));
            ui.label(list(&g["members"]).iter().map(string).collect::<Vec<_>>().join(", "));
            if options.is_empty(){ui.label("No complete shared label");}
            ui.horizontal_wrapped(|ui| {
                for label in options {
                    let key=string(label);
                    let mean=num(&g["means"][key]);
                    if ui.button(format!("Set {key} · {:.1}%",100.*mean)).clicked(){
                        let mut next=states.clone();
                        for k in list(&g["members"]){next[string(k)]=label.clone();}
                        proposal=Some(next);
                    }
                }
            });
        }
    });
    small(
        ui,
        "Replace the draft across all groups. You can undo the last change.",
    );
    ui.horizontal_wrapped(|ui| {
        for (second, title) in [(false, "Use first choices"), (true, "Use second choices")] {
            let draft = preset(report, second);
            if ui
                .add_enabled(draft.is_some(), egui::Button::new(title))
                .clicked()
            {
                proposal = draft;
            }
        }
    });
    if ui
        .add_enabled(undo.is_some(), egui::Button::new("Undo choice"))
        .clicked()
    {
        if let Some(last) = undo.take() {
            *states = last;
            return true;
        }
    }
    if let Some(next) = proposal.filter(|n| n != states) {
        *undo = Some(std::mem::replace(states, next));
        return true;
    }
    false
}

#[test]
fn shared_choices_are_explicit_reversible_and_complete() {
    let opts = json!([{"state":"A","usable":true},{"state":"B","usable":true}]);
    let mut r = json!({"groups":[{"residue":"L:8 ARG","options":opts},{"residue":"L:9 SER","options":opts}],
        "linked":[{"members":["L:8 ARG","L:9 SER"],"tied":true,"options":["A","B"],"means":{"A":0.5,"B":0.5}}],
        "partialSites":[{"residue":"L:10 THR","atom":"OG1","occupancy":0.6}]});
    let manual = json!({"L:8 ARG":"B","L:9 SER":"A"});
    let mut values = manual.clone();
    let mut undo = None;
    let mut panel = crate::ui_test::Panel::new(280.);
    macro_rules! draw {
        () => {
            |ui: &mut Ui| {
                controls(ui, &r, &mut values, &mut undo);
                summary(ui, &r, &values);
                partial(ui, list(&r["partialSites"]), false);
            }
        };
    }
    panel.show(draw!());
    panel.click("Preview shared labels", draw!());
    assert_eq!(values, manual);
    panel.click("Use first choices", draw!());
    assert_eq!(values, json!({"L:8 ARG":"A","L:9 SER":"A"}));
    panel.click("Undo choice", draw!());
    assert_eq!(values, manual);
    assert!(split(&r["linked"][0], &values));
    assert!(panel
        .labels
        .iter()
        .any(|(s, _, _)| s.contains("occupancy flags")));
    for (s, b, c) in &panel.labels {
        assert!(b.right() <= c.right() + 1., "clipped {s}");
    }
    r["linked"][0]["options"] = json!([]);
    assert!(preset(&r, false).is_none());
    r["linked"][0]["options"] = json!(["B"]);
    assert!(preset(&r, true).is_none());
    r["groups"][0]["options"][1]["usable"] = json!(false);
    assert!(preset(&r, false).is_none());
}
