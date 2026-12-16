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
        small(ui, "The reference benchmark below uses a separate set of molecules. It stays the same when you change files.");
        if !jobs::extended_reader() {
            self.bbb_legacy(ui);
        }
    }

    pub fn bbb_page(&mut self, ui: &mut Ui) {
        title(ui, "Blood–brain barrier");
        ui.label("Explore whether the selected molecule resembles compounds labeled as crossing the blood–brain barrier.");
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
                if let Some(score) = r["score"].as_f64() {
                    let positive = r["label"] == "BBB+";
                    ui.heading(if positive {
                        "BBB+   ·   Predicted to cross"
                    } else {
                        "BBB−   ·   Predicted not to cross"
                    });
                    ui.label(format!(
                        "Model score   {score:.4}   /   1.0      ·      BBB+ cutoff   0.50"
                    ));
                    let (track, _) = ui.allocate_exact_size(
                        egui::vec2(ui.available_width().min(420.), 16.),
                        egui::Sense::hover(),
                    );
                    let ink = ui.visuals().text_color();
                    let bar = track.shrink2(egui::vec2(0., 5.));
                    ui.painter()
                        .rect_filled(bar, 3., ui.visuals().widgets.hovered.weak_bg_fill);
                    let mut fill = bar;
                    fill.set_right(bar.left() + bar.width() * score as f32);
                    ui.painter().rect_filled(fill, 3., ink);
                    ui.painter().vline(
                        track.center().x,
                        track.y_range(),
                        egui::Stroke::new(2_f32, ui.visuals().weak_text_color()),
                    );
                    ui.label("Exploratory classification. The score is not a probability of brain entry or a measure of how much reaches the brain.");
                    if r["trainingParent"] == true {
                        ui.strong("A matching parent structure appears in the source training table. This prediction is not independent.");
                    }
                    if let Some(c) = r["benchmark"]["confusion"].as_object() {
                        let n = |key: &str| c.get(key).and_then(J::as_u64).unwrap_or(0);
                        ui.label(format!("False positives are common. At this cutoff, {} of {} negatives were misclassified and {} of {} positives were missed.",n("fp"),n("tn")+n("fp"),n("fn"),n("tp")+n("fn")));
                    }
                } else {
                    ui.heading("Prediction withheld");
                    ui.label(r["reason"].as_str().unwrap_or("Review this structure."));
                }
                ui.add_space(6.);
                ui.heading("Molecule profile");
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
        ui.collapsing("Reference benchmark   ·   1,424 B3DB structures", |ui| {
            lab::assays(ui, true, &self.d.bbb);
        });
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
