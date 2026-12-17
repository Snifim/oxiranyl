use super::*;

impl App {
    pub fn bbb_inspector(&mut self, ui: &mut Ui) {
        ui.heading("Workspace molecule");
        self.files(ui);
        if let Some((name, source, record)) = self.study.input_molecule() {
            if ui
                .add_enabled(!self.jobs.busy(), egui::Button::new("Load study ligand"))
                .clicked()
            {
                self.request_file(name.into(), source.into(), record);
            }
        }
        ui.separator();
        ui.strong("About this model");
        ui.label("A random forest of 300 trees trained on 1,928 public Martins structures. Its fingerprint describes connectivity and ignores stereochemistry.");
        small(
            ui,
            "Runs on this Mac. Use public or synthetic molecules only.",
        );
        small(
            ui,
            "The archived error counts stay the same when you change molecules.",
        );
        if !jobs::extended_reader() {
            self.bbb_legacy(ui);
        }
    }

    pub fn bbb_page(&mut self, ui: &mut Ui) {
        title(ui, "Blood–brain barrier");
        ui.label("Compare your molecule with historical BBB class labels. Brain exposure and transport require separate evidence.");
        ui.add_space(8.);
        if jobs::extended_reader() {
            ui.horizontal_wrapped(|ui| {
                ui.strong(&self.file);
                ui.label(format!(
                    "Record {} of {}",
                    self.record + 1,
                    self.records.len()
                ));
                if !self.inspector && ui.button("Change molecule…").clicked() {
                    self.inspector = true;
                }
            });
            if self.file_error.is_some() {
                ui.label("Import failed. Choose another structure or return to the previous file.");
                if ui.button("Use previous file").clicked() {
                    self.file_error = None;
                }
                return;
            }
            if self.editor.active() {
                ui.label(
                    "An atom change is still in preview. Apply or discard it before predicting.",
                );
                if ui.button("Return to preview").clicked() {
                    self.tab = 1;
                    self.inspector = true;
                }
                return;
            }
            if self.jobs.busy() && self.jobs.action == "preview" {
                ui.label("Reading structure…");
                return;
            }
            ui.horizontal_wrapped(|ui| {
                if ui
                    .add_enabled(!self.jobs.busy(), primary_button(ui, "Predict BBB"))
                    .clicked()
                {
                    self.predict_bbb();
                }
                if self.bbb["record"] == self.record + 1 {
                    export(ui, &self.bbb, "bbb-result.json", &mut self.jobs.status);
                }
            });
            if self.jobs.busy() && self.jobs.action == "study_bbb" {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label("Calculating locally…");
                });
            }
            if let Some(e) = self.bbb_error.as_ref() {
                ui.colored_label(appearance::error(ui.visuals().dark_mode), e);
            }
            let r = &self.bbb;
            if !r.is_null() && r["record"] == self.record + 1 {
                ui.separator();
                result_panel(ui, r);
                ui.add_space(6.);
                ui.heading("Molecule profile");
                small(
                    ui,
                    "Descriptors give context. Only the connectivity fingerprint enters the model.",
                );
                let rows = [
                    ("Formula", "formula"),
                    ("Molar mass (g/mol)", "molar_mass_g_mol"),
                    ("Formal charge", "formal_charge"),
                    ("cLogP", "clogp"),
                    ("Polar surface area (Å²)", "tpsa_A2"),
                    ("Hydrogen bond donors", "hbd"),
                    ("Hydrogen bond acceptors", "hba"),
                    ("Rotatable bonds", "rotatable_bonds"),
                ]
                .iter()
                .map(|(label, key)| {
                    let v = &r["values"][*key];
                    vec![
                        label.to_string(),
                        if v.is_f64() {
                            format!("{:.3}", v.as_f64().unwrap())
                        } else {
                            v.to_string().trim_matches('"').to_owned()
                        },
                    ]
                })
                .collect::<Vec<_>>();
                ui.scope(|ui| {
                    ui.set_width(ui.available_width().min(490.));
                    table::show(ui, "bbb_molecule", &["Descriptor", "Value"], &rows, None)
                });
                ui.collapsing("Structure, method and input hashes", |ui| report(ui, r));
            }
        } else {
            ui.label("The offline predictor requires the packaged Apple Silicon app. Other builds can use the optional classification tools in the inspector.");
        }
        ui.separator();
        ui.collapsing(
            "Earlier model comparison   ·   separate from this result",
            |ui| {
                lab::assays(ui, true, &self.d.bbb);
            },
        );
    }
    pub fn predict_bbb(&mut self) {
        self.bbb = J::Null;
        self.bbb_error = None;
        self.jobs.submit(
            serde_json::json!({"action":"study_bbb","ligand":self.source,
            "record":self.record,"suffix":crate::study::suffix(&self.file)}),
        );
    }

    fn bbb_legacy(&mut self, ui: &mut Ui) {
        self.jobs.form(ui, "bbb");
        if self.jobs.predictions["bbb"]["action"] == "bbb" {
            export(
                ui,
                &self.jobs.predictions["bbb"],
                "result.json",
                &mut self.jobs.status,
            );
            report(ui, &self.jobs.predictions["bbb"]);
        }
        self.jobs.pilot(ui, "bbb");
    }
}

fn result_panel(ui: &mut Ui, r: &J) {
    if r["status"] == "Withheld" {
        ui.heading("Withheld");
        ui.label(r["reason"].as_str().unwrap_or("Review this structure."));
        small(
            ui,
            "No score or class was assigned. This is not a negative result.",
        );
        return;
    }
    let (Some(score), Some(cut), Some(label)) = (
        r["score"].as_f64(),
        r["threshold"].as_f64(),
        r["label"].as_str(),
    ) else {
        ui.label("Classification unavailable. Review the result file.");
        return;
    };
    ui.heading(format!("Exploratory BBB class   ·   {label}"));
    ui.strong(format!(
        "Raw score   {score:.4}      ·      Positive at ≥ {cut:.2}"
    ));
    ui.label("This uncalibrated score describes a historical binary class. It cannot give the probability of brain entry.");
    match r["overlap"]["sourceParent"].as_bool() {
        Some(true) => {
            ui.strong(
                "Parent found in the Martins source table. Inclusion in model fitting is unknown.",
            );
        }
        Some(false) => {
            ui.label("No parent match in the Martins table. Close analogues may still occur.");
        }
        None => {
            ui.label("Source overlap unknown.");
        }
    }
    small(
        ui,
        "Applicability to this molecule is unassessed. No validated uncertainty band is available.",
    );
    let data = &r["comparison"];
    let Some(summary) = errors(&data["all"]) else {
        ui.label("Archived error counts unavailable.");
        return;
    };
    ui.separator();
    ui.strong("Archived B3DB results   ·   false positives are common");
    ui.label(summary);
    ui.collapsing("Compare cohorts and calibration", |ui| {
        let a=&data["all"];
        let b=&data["excludingPeptideProxy"];
        if let Some(detail)=errors(b) {
            ui.label(format!("Excluding the peptide proxy only   ·   {detail}"));
            let mut rows=vec![];
            for (name,key) in [("Structures","n"),("Positive labels","positive"),("Negative labels","negative")] {
                rows.push(vec![name.to_owned(),a[key].to_string(),b[key].to_string()]);
            }
            for (name,key) in [("Sensitivity","sensitivity"),("Specificity","specificity"),("Precision","precision"),("Positive calls","positiveCallRate")] {
                let pct=|d:&J|d[key].as_f64().map_or("—".into(), |n|format!("{:.1}%",100.*n));
                rows.push(vec![name.to_owned(),pct(a),pct(b)]);
            }
            for (name,key) in [("ROC AUC","roc_auc"),("Brier loss","brier")] {
                let value=|d:&J|d[key]["value"].as_f64().map_or("—".into(), |n|format!("{n:.4}"));
                rows.push(vec![name.to_owned(),value(a),value(b)]);
            }
            table::show(ui,"bbb_errors",&["Measure","Full","Proxy excluded"],&rows,None);
        }
        if let Some(bin)=list(&a["calibration"]).iter().find(|x| x["bin"]==9) {
            ui.label(format!("Highest full-cohort bin   ·   {} records averaged {:.3} while {:.1}% had positive labels.",bin["n"],num(&bin["predicted"]),100.*num(&bin["observed"])));
        }
        small(ui, "Neither cohort tests all current import and withholding rules. Performance on new compounds remains unknown.");
    });
}

fn errors(d: &J) -> Option<String> {
    let c = &d["confusion"];
    let (tp, tn, fp, miss) = (
        c["tp"].as_u64()?,
        c["tn"].as_u64()?,
        c["fp"].as_u64()?,
        c["fn"].as_u64()?,
    );
    let (neg, pos, calls) = (tn + fp, tp + miss, tp + fp);
    if neg == 0 || pos == 0 || calls == 0 {
        return None;
    }
    Some(format!("{fp} of {neg} negatives called positive ({:.1}%). {tp} of {calls} positive calls correct ({:.1}%). {miss} of {pos} positives missed.",100.*fp as f64/neg as f64,100.*tp as f64/calls as f64))
}

#[test]
fn report_distinguishes_denominators_and_abstentions() {
    let archive: J = serde_json::from_str(include_str!("../../benchmarks/mac-bbb.json")).unwrap();
    let full = errors(&archive["all"]).unwrap();
    assert!(
        full.contains("574 of 747")
            && full.contains("76.8%")
            && full.contains("653 of 1227")
            && full.contains("53.2%")
            && full.contains("24 of 677")
    );
    assert!(errors(&archive["excludingPeptideProxy"])
        .unwrap()
        .contains("80.4%"));
    assert!(errors(&J::Null).is_none());
    let mut panel = crate::ui_test::Panel::new(440.);
    panel.show(|ui| {
        result_panel(
            ui,
            &serde_json::json!({"status":"Withheld","reason":"Example","score":0.0}),
        )
    });
    assert!(panel.labels.iter().any(|l| l.0 == "Withheld"));
    assert!(!panel
        .labels
        .iter()
        .any(|l| l.0.contains("BBB−") || l.0.contains("Raw score")));
}
