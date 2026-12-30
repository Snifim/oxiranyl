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
        ui.strong("BBB classification · 0.24");
        if !self.bbb.is_null() { ui.label("The score does not estimate brain concentration."); }
        small(
            ui,
            "Runs on this Mac. Use public or synthetic molecules only.",
        );
        if !self.bbb.is_null() {
            small(ui,"Parent matching ignores stereochemistry. Training sets vary by endpoint.");
        }
        if ui.button("Compare false positives and recall…").clicked() {
            self.dashboard.open_evidence();
            self.dashboard.evidence.page=7;
            self.tab=6;
        }
        if !jobs::extended_reader() {
            self.bbb_legacy(ui);
        }
    }

    pub fn bbb_page(&mut self, ui: &mut Ui) {
        title(ui, "ADME · Blood–brain barrier");
        ui.horizontal_wrapped(|ui| {
            ui.menu_button("Assays and research",|ui|{
            for (id, label) in [(57, "Model errors"), (55, "Compare assays"), (56, "Assay worksheet"), (54, "Endpoint guide"), (52, "ChEMBL exposure"), (53, "ZINC-22 learning")] {
                if ui.button(label).clicked() {
                    self.jump(id);
                }
            }
        });
        });
        ui.add_space(8.);
        if jobs::extended_reader() {
            ui.horizontal_wrapped(|ui| {
                ui.strong(format!("Workspace · {}", self.file));
                ui.label(format!(
                    "Record {} of {}",
                    self.record + 1,
                    self.records.len()
                ));
                if !self.inspector && ui.button("Change molecule…").clicked() {
                    self.inspector = true;
                }
            });
            self.projects.bbb_source(ui, self.jobs.busy() || self.editor.active() || self.study.preview.active());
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
            ui.collapsing("Optional evidence for the next prediction",|ui|{
                for (i,name) in ["Measured neighbors","Transport and exposure","0.25 research candidate","0.91 research and logD"].iter().enumerate(){
                    ui.checkbox(&mut self.bbb_parts[i],*name);
                }
                small(ui,"The primary 0.24 call is unchanged. Optional tools use separate endpoints and support rules.");
            });
            ui.horizontal_wrapped(|ui| {
                let Some(record) = self.records.get(self.record) else {
                    ui.label("Select a Workspace molecule before predicting.");
                    return;
                };
                let labels = &record.topology.labels;
                let charge = if !labels.is_empty() && labels.len()==record.symbols.len() {
                    labels.iter().try_fold(0i64, |q, a| q.checked_add(a["charge"].as_i64()?))
                } else { None };
                let form = charge.map_or_else(||"charge unverified".to_owned(), |q|format!("charge {q:+}"));
                ui.label(format!("{} #{} · {form} · model 0.24", self.file, self.record+1));
                if ui
                    .add_enabled(!self.jobs.busy(), primary_button(ui, "Predict BBB"))
                    .on_hover_text("Classify the selected molecular state using historical BBB labels")
                    .clicked()
                {
                    self.predict_bbb();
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
                appearance::sections(
                    ui,
                    "bbb_pages",
                    "ADME view",
                    &mut self.bbb_section,
                    &[
                        "Primary prediction",
                        "Molecular properties",
                        "Transport and exposure",
                        "Reliability",
                    ],
                );
                let legacy = r["schema"] == "oxiranyl-bbb/4";
                let component = |k: &str| if legacy { &r["panel"] } else { &r[k] };
                let status = |k: &str| {
                    r["components"][k]
                        .as_str()
                        .unwrap_or("Unavailable in this archive")
                };
                match self.bbb_section {
                    0 if r["status"] == "Withheld" => result_panel(ui, r),
                    0 => {
                        bbb_panel::card(ui, r, false);
                        ui.label(r["reason"].as_str().unwrap_or_default());
                        small(ui,"Historical label · Raw forest score. No estimate of brain concentration.");
                        if component("neighbors")["status"] == "Exploratory"
                            && component("neighbors")["neighbors"].is_array()
                        {
                            ui.collapsing("Measured neighbors", |ui| {
                                bbb_panel::references(ui, r, &self.bbb_images)
                            });
                        } else {
                            ui.label(format!("Measured neighbors · {}", status("neighbors")));
                        }
                    }
                    2 => {
                        let p = component("transport");
                        if p["status"] == "Exploratory" && p["outputs"]["pampa"].is_object() {
                            bbb_panel::transport(ui, p);
                        } else {
                            ui.label(format!("Transport and exposure · {}", status("transport")));
                        }
                    }
                    3 => {
                        result_panel(ui, r);
                        if component("candidate")["outputs"]["bbb"].is_object() {
                            ui.collapsing("0.25 research candidate", |ui| {
                                bbb_panel::results(ui, r)
                            });
                        } else {
                            ui.label(format!("0.25 candidate · {}", status("candidate")));
                        }
                        if r["research091"].is_object() {
                            ui.collapsing("Research and logD", |ui| {
                                research_data::predictions(ui, r)
                            });
                        } else {
                            ui.label(format!("0.91 and logD · {}", status("research")));
                        }
                        ui.collapsing("Structure, method and input hashes", |ui| report(ui, r));
                    }
                    _ => {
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
                    }
                }
            }
        } else {
            ui.label("The offline predictor requires the packaged Apple Silicon app. Other builds can use the optional classification tools in the inspector.");
        }
        if self.bbb.is_null() {
            ui.label("A positive classification cannot establish unbound brain exposure.");
        }
    }
    pub fn predict_bbb(&mut self) {
        self.bbb_section = 0;
        self.bbb_images.clear();
        self.bbb = J::Null;
        self.bbb_error = None;
        self.bbb_pending = Some((self.source.clone(), self.record));
        let components: Vec<_> = ["neighbors", "transport", "candidate", "research"]
            .into_iter()
            .zip(self.bbb_parts)
            .filter_map(|(k, on)| on.then_some(k))
            .collect();
        self.bbb_parts = [false; 4];
        self.jobs.submit(
            serde_json::json!({"action":"study_bbb","components":components,"drawReferences":true,"ligand":self.source,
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

fn policy_panel(ui: &mut Ui, d: &J) {
    ui.heading("Decision review");
    let (a, b) = (&d["old"], &d["exploratory"]);
    ui.label(format!(
        "B3DB   ·   {} eligible records   ·   {} excluded   ·   same forest",
        b["n"], d["excluded"]
    ));
    ui.horizontal_wrapped(|ui| {
        for (label, value) in [
            ("Precision", "precision"),
            ("Recall", "positiveRecall"),
            ("Coverage", "coverage"),
        ] {
            ui.group(|ui| {
                ui.vertical(|ui| {
                    small(ui, label);
                    ui.strong(format!(
                        "{:.1}% → {:.1}%",
                        100. * num(&a[value]),
                        100. * num(&b[value])
                    ));
                });
            });
        }
    });
    small(ui,"0.50 cutoff → three categories. The new rule defers 189 molecules, including 80 labeled positive.");
    small(ui,"The positive precision target of 85% on development data did not hold on B3DB. Use these categories for exploration only.");
    ui.collapsing("Compare errors and coverage", |ui| {
        let mut rows = Vec::new();
        for (title,key) in [("False positives","fp"),("True positives","tp"),("False negatives","fn"),("True negatives","tn"),("Uncertain","uncertain"),("Positive labels deferred","uncertainPositive"),("Coverage","coverage"),("Precision","precision"),("False positive rate","falsePositiveRate"),("Positive recall","positiveRecall"),("Negative predictive value","npv")] {
            let show=|r:&J| if r[key].is_u64() {r[key].to_string()} else {r[key].as_f64().map_or("—".into(),|x|format!("{:.1}%",100.*x))};
            rows.push(vec![title.to_string(),show(a),show(b)]);
        }
        table::show(ui,"policy_counts",&["Measure","0.50","Three categories"],&rows,None);
        let all=num(&d["retained"]);
        small(ui,&format!("Across all {} records, the new rule makes {} calls ({:.1}%). The {} excluded records are outside this comparison.",d["retained"],num(&b["n"])-num(&b["uncertain"]),100.*(num(&b["n"])-num(&b["uncertain"]))/all,d["excluded"]));
        small(ui,"Coverage counts definitive calls. Recall and false positive rate use all eligible positives and negatives respectively. Precision uses positive calls only. Uncertain results count as neither correct nor incorrect.");
        small(ui,"Thresholds chosen on five scaffold-separated Martins folds. B3DB is a previously examined comparison set. The JSON report includes scaffold bootstrap intervals and calibration bins.");
    });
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
    let (Some(score), Some(label), Some(sim)) = (
        r["score"].as_f64(),
        r["label"].as_str(),
        r["overlap"]["nearestSimilarity"].as_f64(),
    ) else {
        ui.label("Incomplete result. Run Predict BBB again.");
        return;
    };
    ui.heading(format!("{label}   ·   exploratory"));
    ui.label(r["reason"].as_str().unwrap_or_default());
    ui.strong(format!(
        "Raw score   {}     ·     Nearest training similarity   {}",
        bbb_reporting::shown(score,&[0.45,0.5,0.70]),
        bbb_reporting::shown(sim,&[num(&r["policy"]["domainThreshold"])])
    ));
    let policy = &r["policy"];
    let band = &policy["uncertaintyBand"];
    let (bounds, _) = ui.allocate_exact_size(
        egui::vec2(ui.available_width().min(520.), 23.),
        egui::Sense::hover(),
    );
    let bar = bounds.shrink2(egui::vec2(3., 7.));
    let pos = |s: f64| bar.left() + bar.width() * s as f32;
    for (l, h, ink) in [
        (
            0.,
            num(&band[0]),
            crate::chart::series_color(1, ui.visuals().dark_mode),
        ),
        (num(&band[0]), num(&band[1]), ui.visuals().weak_text_color()),
        (
            num(&band[1]),
            1.,
            crate::chart::series_color(2, ui.visuals().dark_mode),
        ),
    ] {
        ui.painter().rect_filled(
            egui::Rect::from_x_y_ranges(pos(l)..=pos(h), bar.y_range()),
            2.,
            ink,
        );
    }
    ui.painter().vline(
        pos(score),
        bounds.y_range(),
        (3., ui.visuals().text_color()),
    );
    ui.label(format!(
        "Likely BBB−  ≤ {:.2}     ·     Uncertain between     ·     Likely BBB+  ≥ {:.2}",
        num(&policy["uncertaintyBand"][0]),
        num(&policy["uncertaintyBand"][1])
    ));
    small(ui, &format!("Below {:.4} Morgan Tanimoto similarity the result stays uncertain. The score is uncalibrated. It cannot predict a brain concentration.",num(&policy["domainThreshold"])));
    ui.label(if r["overlap"]["usedForFit"] == true {
        "Same normalized parent in the fitting data. Interpret this result as training overlap."
    } else if r["overlap"]["sourceParent"] == true {
        "Parent in the source table, excluded from fitting."
    } else {
        "No exact training parent match. Related structures may still occur."
    });
    small(ui, "Matching ignores stereochemistry. Docking, dynamics and receptor contacts do not enter this model.");
    ui.separator();
    small(
        ui,
        "Historical thresholds, error counts and calibration are in Validation → BBB.",
    );
}

pub(crate) fn historical(ui: &mut Ui, r: &J) {
    if r["status"] != "Exploratory" || !r["comparison"]["all"].is_object() {
        return;
    }
    ui.label(format!(
        "Earlier 0.50 decision for record {} · {}",
        r["record"],
        r["baselineLabel"].as_str().unwrap_or("Unavailable")
    ));
    policy_panel(ui, &r["policyComparison"]);
    ui.separator();
    let data = &r["comparison"];
    let Some(summary) = errors(&data["all"]) else {
        ui.label("Archived error counts unavailable.");
        return;
    };
    ui.separator();
    ui.strong("Original 0.50 cutoff   ·   broader B3DB cohort");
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
