//! An isolated worked example. Never read structures, projects or predictions.
use super::*;
const COLUMN: f32 = 82.;
const CASES: [&str; 2] = ["mixed", "allCandidateDeferred"];
const NAMES: [&str; 2] = ["Mixed calls", "Candidate defers all"];
const CLASSES: [&str; 2] = ["Known negatives", "Known positives"];
const DECISIONS: [&str; 3] = ["Negative", "Positive", "Deferred"];

pub(super) fn data_set() -> &'static J {
    static D: OnceLock<J> = OnceLock::new();
    D.get_or_init(|| data::json(include_str!("../../../../benchmarks/paired-0991.json")))
}

#[derive(Default)]
pub(super) struct Exercise {
    scenario: usize,
    class: usize,
    cell: Option<(usize, usize)>,
}

fn number(x: &J) -> usize {
    x.as_u64().expect("reviewed integer count") as usize
}
fn pp(x: &J) -> String {
    x.as_f64()
        .map_or_else(|| "Undefined".into(), |d| format!("{:+.1} pp", 100. * d))
}

impl Exercise {
    fn case(&self) -> &'static J {
        &data_set()["cases"][CASES[self.scenario]]
    }
    fn counts(&self) -> [[usize; 3]; 3] {
        let key = ["trueNegativeClass", "truePositiveClass"][self.class];
        let t = &self.case()["transitions"][key];
        std::array::from_fn(|i| std::array::from_fn(|j| number(&t[i][j])))
    }

    pub(super) fn packet(&self) -> J {
        serde_json::json!({"exercise":data_set(),"selection":{
            "case":CASES[self.scenario],"trueClass":self.class,"className":CLASSES[self.class],
            "transition":self.cell.map(|(i,j)|serde_json::json!({
                "primary":DECISIONS[i],"candidate":DECISIONS[j],"count":self.counts()[i][j]}))}})
    }

    pub(super) fn capture(&mut self, step: usize) {
        self.scenario = step / 2;
        self.class = step % 2;
        self.cell = Some((1, 2));
    }

    fn card(&self) -> String {
        let mut out=format!("{}\nRevision {}{}\nBBB lab exercise · Invented cases only · No models run\n{} · {}\nRows 0.24 primary / columns 0.25 candidate\nPrimary,Negative,Positive,Deferred\n",
            crate::RELEASE,env!("OXIRANYL_GIT"),env!("OXIRANYL_STATE"),
            NAMES[self.scenario],CLASSES[self.class]);
        for (name, [a, b, c]) in DECISIONS.iter().zip(self.counts()) {
            out.push_str(&format!("{name},{a},{b},{c}\n"));
        }
        out.push_str("Check each margin. How many errors were corrected, deferred, introduced or retained?\nRecord any disagreement and how to reproduce it. Use only these invented counts.\nNo validation or approval is implied.");
        out
    }

    pub(super) fn show(&mut self, ui: &mut Ui, status: &mut String) {
        block(ui, |ui| {
            ui.heading("Which errors changed?");
            small(
                ui,
                "Invented cases   ·   No models run   ·   No external validation",
            );
            let old = (self.scenario, self.class);
            ui.horizontal_wrapped(|ui| {
                for (i, n) in NAMES.iter().enumerate() {
                    ui.selectable_value(&mut self.scenario, i, *n);
                }
                ui.separator();
                for (i, n) in CLASSES.iter().enumerate() {
                    ui.selectable_value(&mut self.class, i, *n);
                }
            });
            if old != (self.scenario, self.class) {
                self.cell = None;
            }
            let t = &self.case()["transitions"];
            let (measure, name, coverage) = if self.class == 0 {
                ("eligibleFPR", "False positives", "negativeCoverage")
            } else {
                ("eligibleRecall", "True positives", "positiveCoverage")
            };
            let line = |key: &str| {
                format!(
                    "{}   →   {}",
                    metric(&t["baseline"][key]),
                    metric(&t["candidate"][key])
                )
            };
            ui.strong(format!("{name}   ·   {}", line(measure)));
            ui.label(format!("Class coverage   ·   {}", line(coverage)));
            let delta = &self.case()["values"]["delta"][measure];
            let ci = &self.case()["conditionalIntervals"]["delta"][measure];
            let bounds = &ci["bounds"];
            let range = if bounds.is_array() {
                format!("{} to {}", pp(&bounds[0]), pp(&bounds[1]))
            } else {
                "Unavailable".into()
            };
            small(
                ui,
                &format!("Change {}   ·   95% interval {range}", pp(delta)),
            );
            if t["candidate"]["precision"]["rate"].is_null() {
                ui.strong("Precision undefined · no positive calls");
            }
        });
        block(ui, |ui| {
            ui.strong("0.24 primary   →   0.25 candidate");
            small(
                ui,
                "Fixed positive cutoff 0.70 for both rules. Select a count to see what changed.",
            );
            let m = self.counts();
            let totals: [usize; 3] = std::array::from_fn(|j| m.iter().map(|r| r[j]).sum());
            let wide = ui.available_width() >= 5. * COLUMN + 4. * 12. + 4.;
            if wide {
                egui::Grid::new("paired-grid")
                    .min_col_width(COLUMN)
                    .spacing(egui::vec2(12., 6.))
                    .show(ui, |ui| {
                        let heading = |ui: &mut Ui, text: &str| {
                            ui.add_sized(
                                [COLUMN, 24.],
                                egui::Label::new(egui::RichText::new(text).strong()),
                            );
                        };
                        ui.strong("Primary");
                        for h in ["Negative", "Positive", "Deferred", "Total"] {
                            heading(ui, h);
                        }
                        ui.end_row();
                        for (i, row) in m.iter().enumerate() {
                            ui.label(DECISIONS[i]);
                            for (j, n) in row.iter().enumerate() {
                                self.button(ui, i, j, *n, true);
                            }
                            heading(ui, &row.iter().sum::<usize>().to_string());
                            ui.end_row();
                        }
                        ui.strong("Total");
                        for n in totals {
                            heading(ui, &n.to_string());
                        }
                        heading(ui, &totals.iter().sum::<usize>().to_string());
                        ui.end_row();
                    });
            } else {
                for (i, row) in m.iter().enumerate() {
                    ui.label(format!(
                        "Primary {}   ·   {} total",
                        DECISIONS[i],
                        row.iter().sum::<usize>()
                    ));
                    ui.horizontal_wrapped(|ui| {
                        for (j, n) in row.iter().enumerate() {
                            self.button(ui, i, j, *n, false);
                        }
                    });
                }
                ui.label(format!(
                    "Candidate totals   ·   {} negative   ·   {} positive   ·   {} deferred",
                    totals[0], totals[1], totals[2]
                ));
            }
            ui.separator();
            if let Some((i, j)) = self.cell {
                let n = m[i][j];
                let action = if n == 0 {
                    "No cases with this change"
                } else if i == 2 && j == 2 {
                    "Deferred by both"
                } else if i == 2 && j == self.class {
                    "Correct call after deferral"
                } else if j == 2 && i == self.class {
                    "Correct call withheld"
                } else if j == 2 {
                    "Error avoided by deferral"
                } else if j == self.class && i != j {
                    "Error corrected"
                } else if j == self.class {
                    "Correct call retained"
                } else if i == j {
                    "Error retained"
                } else {
                    "New error"
                };
                ui.strong(format!(
                    "{} → {}   ·   {n}   ·   {action}",
                    DECISIONS[i], DECISIONS[j]
                ));
                let reasons = &self.case()["cellReasons"][format!("{}-{i}-{j}", self.class)];
                for arm in ["primary", "candidate"] {
                    for (key, desc) in [
                        ("lowSimilarity", "low similarity"),
                        ("intermediateScore", "intermediate score"),
                        ("featureFailure", "feature failure"),
                    ] {
                        if let Some(count) = reasons[arm][key].as_u64() {
                            ui.label(format!("{arm}   ·   {desc} × {count}"));
                        }
                    }
                }
            }
            let e = 1 - self.class;
            ui.label(format!(
                "Errors   ·   {} corrected   ·   {} deferred   ·   {} new   ·   {} retained",
                m[e][self.class],
                m[e][2],
                m[self.class][e] + m[2][e],
                m[e][e]
            ));
            ui.horizontal_wrapped(|ui| {
                if self.cell.is_some() && ui.button("Clear selection").clicked() {
                    self.cell = None;
                }
                if ui
                    .button("Copy lab exercise")
                    .on_hover_text(
                        "Copies only this invented matrix, build information and a question.",
                    )
                    .clicked()
                {
                    ui.ctx().copy_text(self.card());
                    *status = "Copied invented counts and build details.".into();
                }
                if ui
                    .button("Export exercise…")
                    .on_hover_text(
                        "Save the two invented scenarios and your current selection as JSON.",
                    )
                    .clicked()
                {
                    *status = save("bbb-lab-exercise.json", &provenance::export(&self.packet()));
                }
            });
        });
        self.detail(ui);
    }
    fn button(&mut self, ui: &mut Ui, i: usize, j: usize, count: usize, wide: bool) {
        let title = format!(
            "Primary {} to candidate {} · {count}",
            DECISIONS[i], DECISIONS[j]
        );
        let text = if wide {
            count.to_string()
        } else {
            format!("{} {count}", DECISIONS[j])
        };
        let selected = self.cell == Some((i, j));
        let response = ui.add(
            egui::Button::new(text)
                .selected(selected)
                .corner_radius(7.)
                .min_size(egui::vec2(if wide { COLUMN } else { 0. }, 29.)),
        );
        response.widget_info(|| {
            egui::WidgetInfo::selected(
                egui::WidgetType::Button,
                ui.is_enabled(),
                selected,
                title.clone(),
            )
        });
        if response.on_hover_text(title).clicked() {
            self.cell = if selected { None } else { Some((i, j)) };
        }
    }

    fn detail(&self, ui: &mut Ui) {
        let r = self.case();
        let t = &r["transitions"];
        block(ui, |ui| {
            ui.collapsing("Both classes and score availability",|ui|{
                let rows=[("Coverage","coverage"),("Precision","precision"),("All positive recall","eligibleRecall"),
                    ("Called sensitivity","calledSensitivity"),("Called specificity","calledSpecificity")].map(|(label,k)|
                    vec![label.into(),metric(&t["baseline"][k]),metric(&t["candidate"][k])]);
                comparison(ui,"paired-combined",&["Measure","Primary","Candidate"],&rows);
                for (i,n) in CLASSES.iter().enumerate(){
                    let a=&r["scoreAvailability"][i];
                    ui.strong(*n);
                    ui.label(format!("{} of {} scored by both   ·   {} primary only   ·   {} candidate only   ·   {} both failed",
                        a["common"],a["eligible"],a["primaryOnly"],a["candidateOnly"],a["bothFailed"]));
                }
                small(ui,"AUC, Brier loss and calibration in the export use only common scores, including scored deferrals. Decision rates retain feature failures as deferred.");
            });
            ui.collapsing("How to read the interval",|ui|{
                let q=&r["conditionalIntervals"]["delta"][if self.class==0 {"eligibleFPR"} else {"eligibleRecall"}];
                ui.label(format!("{} of 10,000 paired draws defined   ·   seed 260",q["defined"]));
                small(ui,"Changes are candidate minus primary in percentage points (pp). The 95% range resamples four invented groups intact. Four cases per class cannot support a performance claim. The export includes all intervals and counts.");
                small(ui,"These examples use the fixed rules. The BBB development cutoff has no effect here. The research candidate reused development scores for selection and calibration. The primary remains 0.24.");
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;

    #[test]
    fn compare_invented_cases_at_narrow_and_full_width() {
        for width in [340., 540., 920.] {
            for scale in [1., 2.] {
                let mut p = Panel::new(width);
                p.scale(scale);
                let mut state = Evidence::default();
                let mut status = String::new();
                let mut draw = |ui: &mut Ui| state.show(ui, &mut status);
                p.show(&mut draw);
                p.click("0.85", &mut draw);
                p.show(&mut draw);
                p.section("BBB development","BBB lab exercise", &mut draw);
                p.show(&mut draw);
                for scenario in NAMES {
                    p.click(scenario, &mut draw);
                    for class in CLASSES {
                        p.show(&mut draw);
                        p.click(class, &mut draw);
                        p.show(&mut draw);
                        p.label("Which errors changed?");
                        if scenario == "Candidate defers all" {
                            p.label("Precision undefined · no positive calls");
                        }
                        for (label, rect, clip) in &p.labels {
                            assert!(
                                rect.left() >= clip.left().max(0.) - 1.
                                    && rect.right() <= clip.right().min(width) + 1.,
                                "clipped {width} at {scale} {label} {rect:?} {clip:?}"
                            );
                        }
                        if width >= 540. {
                            // The three buttons below each column header and the bottom
                            // total must share its center even on a Retina display.
                            for title in DECISIONS {
                                let x = p.label(title).center().x;
                                let aligned = p
                                    .labels
                                    .iter()
                                    .filter(|(s, r, _)| {
                                        s.parse::<usize>().is_ok() && (r.center().x - x).abs() < 1.5
                                    })
                                    .count();
                                assert_eq!(aligned, 4, "{title} at {width} × {scale}");
                            }
                        }
                        let select = if scenario == "Mixed calls" {
                            "Deferred 1"
                        } else {
                            "Deferred 2"
                        };
                        if width < 500. {
                            let first = p.label("Primary Positive   ·   2 total").bottom();
                            let last = p.label("Primary Deferred   ·   1 total").top();
                            let point = p
                                .labels
                                .iter()
                                .find(|(s, r, _)| {
                                    s == select && r.center().y > first && r.center().y < last
                                })
                                .unwrap()
                                .1
                                .center();
                            p.click_at(point, &mut draw);
                            p.show(&mut draw);
                            assert!(p
                                .labels
                                .iter()
                                .any(|(s, _, _)| s.contains("Positive → Deferred")));
                        }
                    }
                }
                p.click("Both classes and score availability", &mut draw);
                p.show(&mut draw);
                p.label("Called sensitivity");
                p.click("How to read the interval", &mut draw);
                p.show(&mut draw);
                for (label, rect, clip) in &p.labels {
                    assert!(
                        rect.left() >= clip.left().max(0.) - 1.
                            && rect.right() <= clip.right().min(width) + 1.,
                        "expanded clipping {width} at {scale} {label} {rect:?} {clip:?}"
                    );
                }
                let saved = state.packet();
                assert_eq!(saved["selection"]["cutoffScope"], "BBB development only");
                assert_eq!(
                    saved["inventedComparison"]["selection"]["className"],
                    "Known positives"
                );
                assert_eq!(saved["selection"]["positive"], 0.85);
                assert_eq!(
                    saved["inventedComparison"]["selection"]["case"],
                    "allCandidateDeferred"
                );
                assert_eq!(saved["inventedComparison"]["selection"]["trueClass"], 1);
                assert_eq!(
                    saved["inventedComparison"]["exercise"]["rules"]["candidate"]["positive"],
                    0.70
                );
                assert_eq!(saved["primary"], "0.24");
            }
        }
    }
    #[test]
    fn lab_card_and_keyboard_are_local_and_repeatable() {
        let mut p = Panel::new(540.);
        let mut e = Exercise::default();
        let mut draw = |ui: &mut Ui| e.button(ui, 1, 2, 1, true);
        p.show(&mut draw);
        p.key(egui::Key::Tab, &mut draw);
        p.key(egui::Key::Enter, &mut draw);
        assert_eq!(e.cell, Some((1, 2)));
        let note = e.card();
        assert!(note.contains("Positive,1,0,1") && note.contains("Invented cases only"));
        assert!(note.contains(env!("OXIRANYL_GIT")));
        assert_eq!(e.packet()["selection"]["transition"]["count"], 1);
        let mut status = String::new();
        let mut draw = |ui: &mut Ui| e.show(ui, &mut status);
        p.show(&mut draw);
        p.click("Known positives", &mut draw);
        assert_eq!(e.cell, None);
        assert!(e.card().contains("Positive,0,1,1"));
        let packet: J = serde_json::from_slice(&provenance::export(&e.packet())).unwrap();
        assert!(packet["selection"]["transition"].is_null());
        assert_eq!(packet["exercise"]["controlsOnly"], true);
        assert_eq!(packet["exercise"]["promotionAllowed"], false);
        assert_eq!(packet["exportedBy"]["gitCommit"], env!("OXIRANYL_GIT"));
    }
}
