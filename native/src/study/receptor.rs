//! Explicit whole-chain scope. Never guess a component's role from its length.
use super::*;
use std::collections::BTreeMap;

#[derive(Default, serde::Serialize, serde::Deserialize)]
pub(super) struct Selection {
    pub applied: J,
    #[serde(skip)]
    choices: Option<BTreeMap<String, String>>,
}

impl Selection {
    pub fn sync(&mut self, model: &J) {
        self.applied = model["receptorScope"]["selection"].clone();
        self.choices = None;
    }

    fn proposed(&self, model: &J) -> Option<J> {
        let choices = self.choices.as_ref()?;
        let parts = parts(model);
        if !model["sha256"].is_string()
            || parts.is_empty()
            || parts.len() != choices.len()
            || !choices.values().any(|v| v == "retain")
            || !parts.iter().all(|part| {
                part["chain"].as_str().is_some_and(|chain| {
                    matches!(
                        choices.get(chain).map(String::as_str),
                        Some("retain" | "exclude")
                    )
                })
            })
        {
            return None;
        }
        Some(json!({"modelSHA256":model["sha256"],"roles":choices}))
    }
}

fn parts(model: &J) -> &[J] {
    if model["receptorScope"].is_object() {
        list(&model["receptorScope"]["chains"])
    } else {
        list(&model["chainPreview"])
    }
}

fn chain_label(value: &str) -> &str {
    if value.is_empty() {
        "(blank)"
    } else {
        value
    }
}

impl App {
    pub(crate) fn capture_chain_selection(&mut self, apply: bool) {
        if !apply {
            self.tab = 0;
            self.system = 4;
            self.pocket.active = false;
            let mut pdb = String::new();
            for chain in ["A", "P"] {
                for (i, line) in include_str!("../../../examples/tutorial/01-model.pdb")
                    .lines().filter(|s| s.starts_with("ATOM  ")).enumerate()
                {
                    let serial = i+1+if chain=="P" {8} else {0};
                    let x = line[30..38].trim().parse::<f32>().unwrap()
                        + if chain=="P" {3.5} else {0.0};
                    pdb.push_str(&format!("ATOM  {serial:5}{}{chain}{}{x:8.3}{}\n",
                        &line[11..21], &line[22..30], &line[38..]));
                }
            }
            self.choose_model("Synthetic chains.pdb".into(), pdb, String::new());
        } else {
            let model = &self.jobs.custom;
            assert_eq!(parts(model).len(), 2);
            self.study.scope.choices = Some(BTreeMap::from([
                ("A".into(), "retain".into()), ("P".into(), "exclude".into())
            ]));
            let mut payload = self.study.payload(&self.jobs, "study_structure");
            payload["receptorSelection"] = self.study.scope.proposed(model).unwrap();
            self.jobs.submit(payload);
        }
    }

    pub(super) fn chain_scope(&mut self, ui: &mut Ui) -> bool {
        let model = &self.jobs.custom;
        let parts = parts(model);
        if parts.is_empty() {
            small(ui,"Older model without a chain inventory. Reopen the protein file to check each chain.");
            return false;
        }
        ui.separator();
        ui.strong("Receptor chains");
        small(ui,"Exclude reference peptides even if labeled protein. Separate mixed-role chains before import.");
        let filter=subunits::search(ui,&mut self.study.subunit_query,model);
        let visible:Vec<_>=parts.iter().filter(|row|{
            let id=row["chain"].as_str().unwrap_or_default();
            subunits::matches(id,&model["chainAnnotations"][id],&filter)
        }).collect();
        if !filter.is_empty() {
            small(ui,&format!("{} matching copies of {} chains. Filtering keeps all chain decisions.",visible.len(),parts.len()));
        }
        let scope = &mut self.study.scope;
        if scope.choices.is_none() {
            scope.choices =
                Some(serde_json::from_value(scope.applied["roles"].clone()).unwrap_or_default());
        }
        let choices = scope.choices.as_mut().unwrap();
        let mut changed = false;
        egui::ScrollArea::vertical()
            .id_salt("author chain roles")
            .max_height(200.)
            .show_rows(ui, 78., visible.len(), |ui, range| {
                for i in range {
                    let row = visible[i];
                    let chain = row["chain"].as_str().unwrap_or_default();
                    ui.push_id(chain, |ui| {
                        let name=model["chainAnnotations"][chain]["name"].as_str().unwrap_or("Unannotated");
                        ui.add(egui::Label::new(name).truncate()).on_hover_text(subunits::description(model,chain));
                        ui.horizontal_wrapped(|ui| {
                            ui.strong(format!("Chain {}", chain_label(chain)));
                            for (value, label) in [("retain", "Keep"), ("exclude", "Exclude")] {
                                if ui
                                    .selectable_label(
                                        choices.get(chain).is_some_and(|s| s == value),
                                        label,
                                    )
                                    .on_hover_text(format!("{label} chain {}", chain_label(chain)))
                                    .clicked()
                                {
                                    choices.insert(chain.to_owned(), value.to_owned());
                                    changed = true;
                                }
                            }
                        });
                        small(
                            ui,
                            &format!(
                                "{} residues  ·  {} heavy atoms",
                                row["residues"], row["heavy"]
                            ),
                        );
                    });
                }
            });
        if parts.len()>1 && filter.is_empty() && choices.len()<parts.len() && ui.button("Keep all undecided chains").on_hover_text("Review the full list for peptide ligands and non-receptor chains before applying.").clicked(){
            for row in parts {
                choices.entry(row["chain"].as_str().unwrap_or_default().to_owned()).or_insert_with(||"retain".into());
            }
            changed=true;
        }
        let keep = choices.values().filter(|v| *v == "retain").count();
        let remaining = parts.len().saturating_sub(choices.len());
        let next = scope.proposed(model);
        let ready = next
            .as_ref()
            .is_some_and(|v| v == &scope.applied && v == &model["receptorScope"]["selection"]);
        if changed {
            self.study.invalidate();
        }
        if ready {
            small(
                ui,
                &format!(
                    "{keep} retained  ·  {} excluded  ·  Selection applied",
                    parts.len() - keep
                ),
            );
            small(ui,"Use a matching PDBQT containing every retained heavy atom. Verify the assembly, cofactors and chemical connectivity separately.");
            return true;
        }
        if remaining > 0 {
            small(ui, &format!("{remaining} chains still need a decision."));
        } else if keep == 0 {
            small(ui, "Keep at least one receptor chain.");
        } else {
            small(
                ui,
                "Applying updates the viewer and clears the old PDBQT, site and review.",
            );
        }
        if ui
            .add_enabled(next.is_some(), egui::Button::new("Apply chain selection"))
            .clicked()
        {
            let mut payload = self.study.payload(&self.jobs, "study_structure");
            payload["receptorSelection"] = next.unwrap();
            self.jobs.submit(payload);
        }
        false
    }
}

pub(super) fn summary(ui: &mut Ui, model: &J) {
    let scope = &model["receptorScope"];
    if !scope.is_object() {
        small(ui,"Chain roles unassessed in this record. Reopen the source model for a full-chain check.");
        return;
    }
    let roles = &scope["selection"]["roles"];
    ui.collapsing("Receptor chain inventory", |ui| {
        small(
            ui,
            "Author chain IDs in the selected file model. Assembly and chemical graph unverified.",
        );
        let rows = parts(model);
        egui::ScrollArea::vertical()
            .id_salt("chain review")
            .max_height(148.)
            .show_rows(ui, 26., rows.len(), |ui, range| {
                for i in range {
                    let row = &rows[i];
                    let id = row["chain"].as_str().unwrap_or_default();
                    let status = if roles[id] == "retain" {
                        "Kept"
                    } else {
                        "Excluded"
                    };
                    ui.label(format!(
                        "{}  ·  {status}  ·  {} atoms",
                        chain_label(id),
                        row["heavy"]
                    ))
                    .on_hover_text(format!(
                        "Source heavy atoms · {}",
                        row["atomsSHA256"].as_str().unwrap_or("—")
                    ));
                }
            });
    });
}

#[test]
fn selection_is_complete_model_bound_and_drafts_drop_unapplied_choices() {
    let model = json!({"sha256":"model","chainPreview":[{"chain":"A"},{"chain":"P"}]});
    let mut s = Selection::default();
    s.choices = Some(BTreeMap::from([("A".into(), "retain".into())]));
    assert!(s.proposed(&model).is_none());
    let choices = s.choices.as_mut().unwrap();
    choices.insert("P".into(), "exclude".into());
    s.applied = s.proposed(&model).unwrap();
    assert_eq!(s.applied["modelSHA256"], "model");
    s.choices
        .as_mut()
        .unwrap()
        .insert("A".into(), "exclude".into());
    assert!(s.proposed(&model).is_none());
    let saved: Selection = serde_json::from_value(serde_json::to_value(&s).unwrap()).unwrap();
    assert!(saved.choices.is_none());
    assert_eq!(saved.applied["roles"]["A"], "retain");
}
