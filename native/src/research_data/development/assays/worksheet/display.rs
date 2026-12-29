use super::*;

fn value(x: f64) -> String {
    if x != 0. && !(0.0001..1e6).contains(&x.abs()) {
        format!("{x:.5e}")
    } else {
        format!("{x:.6}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_owned()
    }
}

impl Issue {
    fn show(&self, ui: &mut Ui) {
        if self.line == 0 {
            ui.label(self.reason);
        } else {
            ui.label(format!("Line {} · {}", self.line, self.reason));
        }
    }
}

impl Run {
    fn show(&self, ui: &mut Ui) {
        let c = &self.conditions;
        ui.strong(format!("{} · {}", self.label, c.target));
        ui.label(format!(
            "{} · {} · {} nM",
            c.material,
            c.form,
            decimal(c.dose_nm)
        ));
        small(
            ui,
            &format!("Origin {} · {} · {}", c.origin, c.cell, c.protocol),
        );
        small(
            ui,
            &format!(
                "pH   apical {}   basal {}",
                decimal(c.apical),
                decimal(c.basal)
            ),
        );
        ui.separator();
        let s = &self.spread;
        ui.label(format!(
            "{} paired {} · Mean ER {}",
            s.pairs,
            if s.pairs == 1 { "ratio" } else { "ratios" },
            value(s.mean)
        ));
        ui.label(format!("Range {} – {}", value(s.min), value(s.max)));
        if let Some(sd) = s.sample_sd {
            ui.label(format!("Sample SD {}", value(sd)));
        } else {
            ui.label("SD unavailable · one pair");
        }
        ui.separator();
        small(ui, "Papp · 10⁻⁶ cm/s");
        for obs in &self.observations {
            ui.label(format!(
                "{} · ER {}  ({})",
                obs.label,
                if value(obs.ratio()) == "2.5" && obs.ba.value * 2 != obs.ab.value * 5 {
                    "≈2.5".into()
                } else {
                    value(obs.ratio())
                },
                obs.band()
            ));
            small(
                ui,
                &format!(
                    "A→B {} (line {}) · B→A {} (line {})",
                    papp(obs.ab.value),
                    obs.ab.line,
                    papp(obs.ba.value),
                    obs.ba.line
                ),
            );
        }
    }
}

fn ranges(lines: &[usize]) -> String {
    let mut groups = Vec::new();
    let mut start = 0;
    while start < lines.len() {
        let mut end = start;
        while end + 1 < lines.len() && lines[end + 1] == lines[end] + 1 {
            end += 1;
        }
        groups.push(if start == end {
            lines[start].to_string()
        } else {
            format!("{}–{}", lines[start], lines[end])
        });
        start = end + 1;
    }
    groups.join(", ")
}

impl Review {
    fn choose(&mut self, ui: &mut Ui, i: usize) {
        let options: Vec<_> = self
            .runs
            .iter()
            .enumerate()
            .map(|(i, r)| (i, r.label.as_str()))
            .collect();
        view::select(
            ui,
            ["run_a", "run_b"][i],
            ui.available_width(),
            ["Experiment A", "Experiment B"][i],
            &mut self.selected[i],
            &options,
        );
    }

    fn show(&mut self, ui: &mut Ui, expanded: &mut std::collections::BTreeSet<usize>) {
        ui.strong(format!(
            "{} rows · {} complete experiments · {} excluded",
            self.rows,
            self.runs.len(),
            self.excluded
        ));
        if !self.issues.is_empty() {
            block(ui, |ui| {
                ui.strong(format!(
                    "Excluded rows · {}",
                    self.excluded_lines.iter().map(Vec::len).sum::<usize>()
                ));
                small(
                    ui,
                    "Any failed row excludes the whole experiment. Check the original CSV.",
                );
                for lines in &self.excluded_lines {
                    let key = lines[0];
                    let mut causes = self
                        .issues
                        .iter()
                        .filter(|issue| lines.binary_search(&issue.line).is_ok());
                    if let Some(issue) = causes.next() {
                        issue.show(ui);
                    }
                    let open = expanded.contains(&key);
                    let button = ui.button(format!(
                        "{} affected lines · group {key}",
                        if open { "Hide" } else { "Show" }
                    ));
                    #[cfg(test)]
                    ui.data_mut(|d| d.insert_temp(egui::Id::new(("affected", key)), button.id));
                    if button.clicked() && !expanded.remove(&key) {
                        expanded.insert(key);
                    }
                    if expanded.contains(&key) {
                        ui.label(format!("Affected lines · {}", ranges(lines)));
                        for issue in causes {
                            issue.show(ui);
                        }
                    }
                }
            });
        }
        if self.runs.len() < 2 {
            ui.strong("Comparison withheld");
            ui.label("Two complete experiments are required.");
            if let Some(one) = self.runs.first() {
                block(ui, |ui| one.show(ui));
            }
            return;
        }
        let wide = ui.available_width() >= 620.;
        if wide {
            ui.columns(2, |cols| {
                self.choose(&mut cols[0], 0);
                self.choose(&mut cols[1], 1);
            });
        } else {
            self.choose(ui, 0);
            self.choose(ui, 1);
        }
        let (a, b, reasons) = self.pair().unwrap();
        block(ui, |ui| {
            if reasons.is_empty() {
                ui.strong("Conditions match as declared");
                ui.label(format!("Mean ER · B − A   {}", value(b.mean_difference(a))));
                small(ui,"Differences are descriptive. Verify experimental origin and controls separately.");
            } else {
                ui.strong("Comparison withheld");
                for reason in reasons {
                    ui.label(reason);
                }
            }
        });
        if wide {
            ui.columns(2, |cols| {
                block(&mut cols[0], |ui| a.show(ui));
                block(&mut cols[1], |ui| b.show(ui));
            });
        } else {
            for r in [a, b] {
                block(ui, |ui| r.show(ui));
            }
        }
    }
}

impl Sheet {
    pub(in super::super) fn show(&mut self, ui: &mut Ui) {
        ui.strong("Directional permeability");
        small(
            ui,
            "Public or invented CSVs only · Local session · No training or prediction",
        );
        ui.horizontal_wrapped(|ui| {
            if ui.button("Load example").clicked() {
                self.import(Ok(EXAMPLE.into()));
            }
            if ui.button("Open CSV…").clicked() {
                crate::dialogs::pick_assay();
            }
            if ui
                .button("Save template…")
                .on_hover_text("Includes invented rows. Replace all example data.")
                .clicked()
            {
                self.notice = save("directional-example.csv", EXAMPLE.as_bytes());
            }
            if ui
                .add_enabled(self.state.is_some(), egui::Button::new("Clear"))
                .clicked()
            {
                *self = Self::default();
            }
        });
        if let Some(Err(issue)) = &self.state {
            ui.strong("Import failed · no active worksheet");
            issue.show(ui);
        }
        ui.collapsing("CSV requirements",|ui|{
            ui.label("Keep the template header. Replace all example rows. Use UTF-8, up to 128 KiB and 512 rows.");
            ui.label("Each experiment needs unique paired replicate IDs with one AB and one BA each. IDs are case sensitive, up to 20 characters. Begin with a letter or digit and use ASCII letters, digits, dots, underscores and hyphens.");
            ui.label("Use human-Pgp or human-BCRP, raw uninhibited arms, qc pass and both pH values. Set protocol IDs only after matching preparation, timing and controls. Reuse the same origin ID for shared source experiments.");
            ui.label("Use positive decimals with up to six decimal places. Final dose in nM or uM. Papp in nm/s or 10^-6 cm/s. No limits, log values or corrected ratios.");
        });
        small(ui, RULE);
        small(ui, CAUTION);
        let mut export = false;
        if let Some(Ok(review)) = &mut self.state {
            ui.horizontal_wrapped(|ui| {
                export = ui.button("Export worksheet…").clicked();
                if let Some(hash) = &review.sha256 {
                    if ui.button("Check report…").clicked() {
                        crate::dialogs::pick(&["json"], 2_000_000, |app, data| {
                            app.dashboard
                                .evidence
                                .check_worksheet(data.map(|(_, text)| text));
                        });
                    }
                    if ui.button("Copy source hash").clicked() {
                        ui.ctx().copy_text(hash.clone());
                        self.notice = "Copied CSV SHA-256.".into();
                    }
                    small(
                        ui,
                        &format!("{} bytes · SHA-256 {}…", review.bytes, &hash[..12]),
                    );
                } else {
                    small(
                        ui,
                        "Source hash unavailable · report verification requires macOS.",
                    );
                }
                small(
                    ui,
                    "JSON · All usable pairs and exclusions by line, without source labels",
                );
            });
            let selection = review.selected;
            review.show(ui, &mut self.expanded);
            if review.selected != selection {
                self.notice.clear();
            }
            if export {
                self.notice = save(
                    "assay-worksheet.json",
                    &provenance::export(&review.report()),
                );
            }
        } else if self.state.is_none() {
            block(ui, |ui| {
                ui.strong("Try a paired experiment");
                ui.label("Load the example to compare RunA and RunB. Switch B to RunC to see why concentration matters. RunD has an unpaired direction.");
            });
        }
        if !self.notice.is_empty() {
            ui.label(&self.notice);
        }
    }
}
