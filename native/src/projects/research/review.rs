//! Join flags, point decisions and ratio use by observation, without changing the project.
use super::*;

const PAGE: usize = 6;
const FILTERS: [&str; 5] = ["All", "Primary", "Paired", "Excluded", "Flagged"];

#[derive(Default)]
pub(super) struct Audit {
    filter: usize,
    search: String,
    page: usize,
    inspect: Option<String>,
}

pub(super) fn label(row: &J) -> String {
    match row["number"].as_u64() {
        Some(n) => format!("#{n} · {}", val(&row["name"])),
        None => format!("{} · {}", val(&row["name"]), val(&row["id"])),
    }
}

impl Audit {
    pub(super) fn show(&mut self, ui: &mut Ui, report: &J) {
        let sar = &report["sar"];
        let counts = &sar["accounting"];
        let ledger = list(&sar["ledger"]);
        if !counts.is_object() || counts["observations"].as_u64() != Some(ledger.len() as u64) {
            ui.label("Observation counts unavailable. Compare the series again to refresh.");
            return;
        }
        ui.strong(format!(
            "{} observations   ·   {} primary points   ·   {} paired counters   ·   {} excluded",
            counts["observations"], counts["primary"], counts["paired"], counts["excluded"]
        ));
        ui.label(format!(
            "Ratios by pair   ·   {} exact   ·   {} bounds   ·   {} unresolved",
            counts["ratioPoints"], counts["ratioBounds"], counts["ratioUnresolved"]
        ));
        ui.weak(format!(
            "{} flagged for review across all groups. A flag can also apply to a plotted point.",
            counts["flagged"]
        ));
        ui.collapsing("Review observations", |ui| {
            self.records(ui, ledger, list(&report["observations"]))
        });
        let ready = &sar["readiness"];
        if ready.is_object() {
            ui.collapsing("Assay readiness", |ui| {
                ui.label(format!("Before exclusions   ·   {} primary records   ·   {} exact   ·   {} states",
                    ready["primaryRecords"],ready["exactPrimaryRecords"],ready["states"]));
                ui.label(format!("{} nonstereo graphs   ·   {} repeated   ·   {} unresolved states   ·   {} source labels",
                    ready["identifiedParents"],ready["repeatedParents"],ready["unresolvedStates"],ready["sourceLabels"]));
                ui.label(format!("Plotted   ·   {} distinct nonstereo graphs   ·   {} unmapped points",counts["plottedGraphs"],counts["plottedUnknown"]));
                ui.label(val(&ready["limits"]));
                ui.collapsing("How are structures counted?", |ui| {
                    ui.label("Nonstereo graphs group structures by connectivity without distinguishing stereoisomers. Source labels alone cannot establish replication.");
                });
                ui.strong("Independent structure and series counts unknown");
                ui.label("Planning floors   ·   60 structures in 6 development series and 20 in 3 additional external series. No external panel assessed.");
            });
        }
    }

    fn records(&mut self, ui: &mut Ui, ledger: &[J], observations: &[J]) {
        let mut changed = false;
        ui.horizontal_wrapped(|ui| {
            for (i, name) in FILTERS.iter().enumerate() {
                changed |= ui.selectable_value(&mut self.filter, i, *name).changed();
            }
        });
        changed |= ui
            .add(
                egui::TextEdit::singleline(&mut self.search)
                    .hint_text("Name, target, construct or ID")
                    .desired_width(ui.available_width()),
            )
            .changed();
        if ui.button("Clear filters").clicked() {
            *self = Self::default();
        }
        if changed {
            self.page = 0;
            self.inspect = None;
        }
        let query = self.search.trim().to_lowercase();
        let matches: Vec<_> = ledger
            .iter()
            .filter(|e| {
                let included = match self.filter {
                    0 => true,
                    4 => !list(&e["issues"]).is_empty(),
                    i => val(&e["role"]).eq_ignore_ascii_case(FILTERS[i]),
                };
                included
                    && (query.is_empty()
                        || ["name", "target", "construct", "id", "state"]
                            .iter()
                            .any(|k| val(&e[*k]).to_lowercase().contains(&query)))
            })
            .collect();
        if matches.is_empty() {
            ui.label("No observations match these filters.");
            return;
        }
        let pages = matches.len().div_ceil(PAGE);
        self.page = self.page.min(pages - 1);
        ui.horizontal_wrapped(|ui| {
            ui.label(format!(
                "{} matches   ·   Page {} of {pages}",
                matches.len(),
                self.page + 1
            ));
            if pages > 1 {
                if ui
                    .add_enabled(self.page > 0, egui::Button::new("Previous"))
                    .clicked()
                {
                    self.page -= 1;
                    self.inspect = None;
                }
                if ui
                    .add_enabled(self.page + 1 < pages, egui::Button::new("Next"))
                    .clicked()
                {
                    self.page += 1;
                    self.inspect = None;
                }
            }
        });
        for e in matches.into_iter().skip(self.page * PAGE).take(PAGE) {
            let id = val(&e["id"]);
            ui.push_id(id, |ui| {
                ui.separator();
                ui.strong(format!(
                    "{}   ·   {}   ·   {}",
                    label(e),
                    val(&e["target"]),
                    val(&e["reading"])
                ));
                ui.label(format!(
                    "{}   ·   {}",
                    val(&e["category"]),
                    val(&e["disposition"])
                ));
                let context = if e["primaryContext"] == true {
                    "Primary context"
                } else {
                    "Other context"
                };
                ui.weak(format!("{context}   ·   {}", val(&e["construct"])));
                if !val(&e["ratioNote"]).is_empty() {
                    ui.label(val(&e["ratioNote"]));
                }
                for issue in list(&e["issues"]) {
                    ui.label(format!("Review · {}", val(issue)));
                }
                let expanded = self.inspect.as_deref() == Some(id);
                if ui
                    .button(if expanded {
                        "Close details"
                    } else {
                        "Inspect measurement"
                    })
                    .clicked()
                {
                    self.inspect = (!expanded).then(|| id.to_owned());
                }
                if self.inspect.as_deref() == Some(id) {
                    ui.weak(format!("State {}   ·   Observation {id}", val(&e["state"])));
                    match observations
                        .iter()
                        .find(|a| a["id"] == id && a["row"]["state"] == e["state"])
                    {
                        Some(a) => observation(ui, &a["row"]),
                        None => {
                            ui.label("Original record unavailable. Refresh the comparison.");
                        }
                    }
                }
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;
    #[test]
    fn review_records_without_switching_states() {
        let ledger:Vec<_>=(0..8).map(|i|json!({"id":format!("observation-{i}"),"name":"Same name","state":"s",
            "number":i+1,"construct":format!("Chain {i}"),"primaryContext":true,"target":"Demo","reading":"7",
            "role":if i==7 {"excluded"} else {"primary"},"issues":if i==7 {vec!["Missing source"]} else {vec![]}})).collect();
        assert_eq!(
            ledger
                .iter()
                .map(label)
                .collect::<std::collections::HashSet<_>>()
                .len(),
            ledger.len()
        );
        let source = json!([{"id":"observation-7","row":{"state":"s","value":"7","target":"Original","assay":"Demo","source":"Test"}}]);
        for (width, scale) in [(435., 1.25), (1050., 1.)] {
            let mut panel = Panel::new(width);
            panel.scale(scale);
            let mut audit = Audit::default();
            let mut draw = |ui: &mut Ui| audit.records(ui, &ledger, list(&source));
            panel.click("Next", &mut draw);
            panel.label("8 matches   ·   Page 2 of 2");
            panel.click("Paired", &mut draw);
            panel.label("No observations match these filters.");
            panel.click("Flagged", &mut draw);
            assert!(panel.label("#8 · Same name   ·   Demo   ·   7").right() < width);
            panel.label("Primary context   ·   Chain 7");
            panel.click("Inspect measurement", &mut draw);
            panel.label("State s   ·   Observation observation-7");
            panel.label("Original  ·  Demo  ·  Test");
            panel.click("Clear filters", &mut draw);
            panel.label("8 matches   ·   Page 1 of 2");
            assert!(audit.inspect.is_none());
        }
    }
}
