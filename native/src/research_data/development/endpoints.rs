//! Offline endpoint interpretations. The selected view and evidence export share one record.
use super::*;
use serde_json::json;

pub(super) fn perfusion() -> &'static J {
    static AUDIT: OnceLock<J> = OnceLock::new();
    AUDIT.get_or_init(|| data::json(include_str!("../../../../benchmarks/perfusion-0104.json")))
}

#[derive(Default)]
pub(super) struct Guide {
    endpoint: usize,
    check: usize,
}

const NAMES: [&str; 8] = [
    "Perfusion",
    "BBB class",
    "GI PAMPA",
    "Brain PAMPA",
    "P-gp",
    "BCRP",
    "Total ratio",
    "Unbound ratio",
];
const CHECKS: [(&str, &str, &str); 9] = [
    ("neutralPcS", "Neutral fraction × PoS", "Does the neutral fraction at pH 7.4 times intrinsic PoS reproduce the reported PcS? Divide the printed percentage by 100."),
    ("neutralPc", "Neutral fraction × Po", "Does the same fraction times intrinsic permeability Po reproduce Pc in cm/s? Blank fractions and unmatched names stay unassessed."),
    ("PcToPcS", "Pc × surface area", "Compare Pc times the assumed 100 cm²/g with PcS. Cross-table differences may reflect study averaging."),
    ("PoToPoS", "Po × surface area", "Compare intrinsic Po times the assumed 100 cm²/g with PoS, both from Table 3."),
    ("logPc", "Log Pc", "Does the base-10 logarithm of Pc in cm/s match its printed log in Table 3?"),
    ("logPo", "Log Po", "Does the base-10 logarithm of Po in cm/s match its printed log in Table 3?"),
    ("logPoS", "Log PoS", "Does the base-10 logarithm of PoS in mL/s/g match its printed log in Table 3?"),
    ("cvAssumingSD", "CV assuming SD", "If the spread were SD, would 100 × SD / mean reproduce the printed CV? This cannot establish which statistic was reported."),
    ("cvAssumingSE", "CV assuming SE", "If the spread were SE and N independent, would 100 × SE × √N / mean reproduce the CV? Independence and the sampling unit are unresolved."),
];

struct Card {
    question: &'static str,
    units: &'static str,
    source: String,
    limit: &'static str,
    next: &'static str,
}

impl Guide {
    fn card(&self) -> Card {
        let atlas = transfer::atlas();
        let membrane = &atlas["membrane"];
        let transport = &atlas["transport"];
        let perf = perfusion();
        let overlap = &atlas["sameProgramOverlap"];
        let repeats = transfer::rat_repeats();
        match self.endpoint {
            0 => Card {
                question: "How fast can a solute enter brain tissue?",
                units: "PcS · permeability × surface area · mL/s/g",
                source: format!("Smith et al. · {} of {} solutes selected for little evidence of active efflux. Table 3 derives intrinsic values.",perf["table2"],perf["abstractSolutes"]),
                limit: "Transporter contributions, species and SD versus SE are unresolved by row. PcS alone establishes neither uptake clearance nor steady-state unbound partition.",
                next: "Recover the species, medium and replicate unit for each solute. Compare independent experiments with matched flow, pH and transporter conditions.",
            },
            1 => Card {
                question: "Which historical label does this resemble?",
                units: "BBB+ or BBB− · unitless model score",
                source: format!("{} development parents · {} positive. Primary 0.24 retains a separate uncertain category.",nested()["scores"]["raw"]["n"],nested()["scores"]["raw"]["positives"]),
                limit: "A positive prediction does not quantify human brain concentration. Historical labels combine protocols and the development set has few negatives.",
                next: "Verify the original studies and secure independent, endpoint-matched negatives before re-estimating performance.",
            },
            2 => Card {
                question: "Can it cross an artificial gastrointestinal membrane?",
                units: "Passive permeability · 10⁻⁶ cm/s",
                source: format!("NCATS GI · {} records, including {} without a reported value and {} lower bounds.",membrane["NCATS GI"]["rows"],membrane["NCATS GI"]["rawRelation"]["unreported"],membrane["NCATS GI"]["rawRelation"]["lowerBound"]),
                limit: "This is the membrane behind the High passive prediction. The assay does not measure brain entry or active transport. The prediction itself is unitless.",
                next: "Preserve censored values. For a brain membrane question choose Brain PAMPA and verify lipid, pH and readout.",
            },
            3 => Card {
                question: "Can it cross an artificial brain-lipid membrane?",
                units: "Passive permeability · 10⁻⁶ cm/s",
                source: format!("NCATS · {} assay records and {} natural product readouts. {} of {} shared graphs fall on opposite sides of 10 × 10⁻⁶ cm/s.",membrane["NCATS brain"]["rows"],membrane["NCATS natural products"]["rows"],overlap["comparisons"]["oppositeSides"],overlap["shared"]),
                limit: "Both screens come from the same program. A lipid membrane cannot measure transporter effects or unbound exposure.",
                next: "Check exact material identity, assay bounds, membrane composition and replicate variability in a separate laboratory.",
            },
            4 => Card {
                question: "Is P-gp efflux plausible?",
                units: "Substrate label or log efflux ratio · unitless",
                source: format!("Daood · {} P-gp labels. Biogen · {} MDR1-MDCK log ratios. These are separate measurements.",transport["Daood Pgp"]["rows"],transport["Biogen MDR1"]["rows"]),
                limit: "The efflux ratio compares opposite permeability directions. Inhibition, substrate behavior and brain exposure answer different questions.",
                next: "Check both fluxes, concentration, monolayer integrity and transporter controls. Verify the log convention before comparing magnitudes.",
            },
            5 => Card {
                question: "Is BCRP efflux plausible?",
                units: "Substrate label or efflux ratio · unitless",
                source: format!("Daood · {} BCRP labels. Kotze · {} BCRP ratios in a separate enriched collection.",transport["Daood BCRP"]["rows"],transport["Kotze BCRP"]["rows"]),
                limit: "Enrichment can distort prevalence. P-gp or inhibitor evidence alone cannot assign BCRP substrate status.",
                next: "Check the expression system, control cells and selective inhibition. Trace each ratio to the primary study.",
            },
            6 => {
                let total = &atlas["chembl"]["Rattus norvegicus total"];
                Card {
                    question: "How much total compound reaches brain relative to plasma?",
                    units: "Total brain / plasma · ratio for matched concentration units",
                    source: format!("ChEMBL rat screen · {} rows, {} structures. {} structures recur across documents.",total["rows"],total["graphs"],total["multiDocumentGraphs"]),
                    limit: "A single time point can precede equilibrium. Total includes bound drug. Whole blood and plasma denominators differ.",
                    next: "Match matrix, units, sampling time, dose and route. Keep raw ratios separate from logBB and check binding before comparing free exposure.",
                }
            },
            7 => {
                let free = &atlas["chembl"]["Rattus norvegicus unbound"];
                Card {
                    question: "How much unbound compound reaches brain relative to plasma?",
                    units: "Kp,uu,brain · unbound brain / unbound plasma · unitless",
                    source: format!("ChEMBL rat screen · {} rows, {} structures. {} comparisons across {} recurring structures, {} verified independent replications.",free["rows"],free["graphs"],repeats["graphComparisons"],repeats["graphs"],repeats["independentReplicationVerified"]),
                    limit: "Use steady state or comparable exposure windows. Direct microdialysis and ratios derived from binding fractions carry different uncertainties.",
                    next: "Check genotype, strain, tissue corrections and quantification limits. Confirm independent samples and measurement uncertainty.",
                }
            },
            _ => unreachable!("Guide selections are bounded by NAMES"),
        }
    }

    fn comparison(&self) -> J {
        if self.endpoint != 0 {
            return J::Null;
        }
        let (id, label, question) = CHECKS[self.check];
        let audit = perfusion();
        let (table, scope) = if id.starts_with("cv") {
            (
                "table2",
                "Table 2 · Hypothetical CV check. Excluded from the seven conversions.",
            )
        } else {
            ("table3", "Table 3 · One of seven conversion checks.")
        };
        json!({"id":id,"label":label,"question":question,"table":table,"scope":scope,"total":audit[table],
            "counts":audit["checks"][id],"method":audit["comparison"]})
    }

    pub(super) fn packet(&self) -> J {
        let c = self.card();
        json!({"schema":"oxiranyl-endpoint-guide/1","endpoint":NAMES[self.endpoint],
            "question":c.question,"units":c.units,"source":c.source,"limitation":c.limit,"next":c.next,
            "status":"Source audit only","independentValidation":false,"primary":"0.24",
            "perfusionCheck":self.comparison()})
    }

    pub(super) fn show(&mut self, ui: &mut Ui) {
        appearance::sections(
            ui,
            "endpoint_choice",
            "Endpoint",
            &mut self.endpoint,
            &NAMES,
        );
        ui.add_space(6.);
        let c = self.card();
        block(ui, |ui| {
            ui.heading(c.question);
            ui.strong(c.units);
            ui.label(c.source);
            small(ui, "Source audit only   ·   Primary 0.24 unchanged");
        });
        if self.endpoint == 0 {
            block(ui, |ui| {
                ui.strong("Check the printed values");
                appearance::sections(
                    ui,
                    "perfusion_check",
                    "Check",
                    &mut self.check,
                    &CHECKS.map(|r| r.1),
                );
                let v = self.comparison();
                let d = &v["counts"];
                ui.label(CHECKS[self.check].2);
                ui.strong(v["scope"].as_str().expect("comparison has a scope"));
                ui.strong(format!(
                    "{} compatible   ·   {} for review   ·   {} unassessed",
                    d["compatible"], d["review"], d["unassessed"]
                ));
                small(ui,&format!("{} assessed out of {}. Rounding intervals can overlap even when the underlying experiments differ.",d["assessed"],v["total"]));
                ui.collapsing("How were these counted?",|ui|{
                    let r=perfusion();
                    ui.label(format!("{} exact names, {} after ignoring case. {} missing neutral fractions. No spelling corrections or inferred measurements.",r["namesExact"],r["namesCasefolded"],r["absentNeutral"]));
                    let joint=&r["jointChecks"];
                    ui.strong("Across all seven conversions");
                    ui.label(format!("Complete · {} compatible throughout, {} with a flag.",joint["completeCompatible"],joint["completeWithFlag"]));
                    ui.label(format!("Incomplete · {} without a flag, {} with a flag.",joint["incompleteWithoutFlag"],joint["incompleteWithFlag"]));
                    small(ui,"Each Table 3 row counts once. The two hypothetical CV checks are separate.");
                    ui.label("Intervals extend half a unit either way at the final printed digit. These are arithmetic checks. They cannot verify replication.");
                    small(ui,"Smith et al. (2024)   ·   Tables 2 and 3");
                    ui.label(format!("DOI {}",r["doi"].as_str().unwrap_or("Source unavailable")));
                });
                ui.collapsing("What counts as replication?", |ui| {
                    ui.label("Look for independent samples, the same analyte, a comparable protocol and uncertainty on the same endpoint.");
                    let studies=list(&perfusion()["comparatorReview"]);
                    for study in studies {
                        ui.strong(study["label"].as_str().unwrap_or_default());
                        ui.label(study["reason"].as_str().unwrap_or_default());
                        small(ui,study["evidence"].as_str().unwrap_or_default());
                    }
                    small(ui,"No matched replication verified here. Export all evidence for source links.");
                });
            });
        }
        block(ui, |ui| {
            ui.strong("Why the evidence is on hold");
            ui.label(c.limit);
            ui.strong("Next check");
            ui.label(c.next);
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;

    #[test]
    fn endpoint_export_separates_selection_from_models_and_exposure() {
        let mut state = Evidence {
            page: 10,
            ..Default::default()
        };
        let existing = state.transfer.selection();
        for endpoint in 0..NAMES.len() {
            state.guide.endpoint = endpoint;
            for check in 0..if endpoint == 0 { CHECKS.len() } else { 1 } {
                state.guide.check = check;
                let packet = state.packet();
                let card = &packet["endpointGuide"];
                assert_eq!(packet["transferSelection"], existing);
                assert_eq!(packet["selection"]["page"], "Endpoint guide");
                assert_eq!(packet["primary"], "0.24");
                assert_eq!(packet["perfusionAudit"]["admittedForTraining"], 0);
                assert_eq!(card["endpoint"], NAMES[endpoint]);
                assert_eq!(card["independentValidation"], false);
                assert!(!card["source"].as_str().unwrap().contains("null"));
                let selected = &card["perfusionCheck"];
                if endpoint == 0 {
                    let id = CHECKS[check].0;
                    assert_eq!(selected["id"], id);
                    let cv = id.starts_with("cv");
                    assert_eq!(selected["table"], if cv { "table2" } else { "table3" });
                    assert_eq!(
                        selected["scope"].as_str().unwrap().contains("Hypothetical"),
                        cv
                    );
                    assert_eq!(selected["counts"], packet["perfusionAudit"]["checks"][id]);
                    let n = |k: &str| selected["counts"][k].as_u64().unwrap();
                    assert_eq!(n("compatible") + n("review"), n("assessed"));
                    assert_eq!(n("assessed") + n("unassessed"), selected["total"]);
                } else {
                    assert!(selected.is_null());
                }
            }
        }
    }

    #[test]
    fn selectable_guide_handles_compact_widths_and_preserves_audit_filter() {
        for w in [340., 534., 535., 664., 665., 920.] {
            for scale in [1., 2.] {
                for dark in [false, true] {
                    let mut panel = Panel::new(w);
                    panel.scale(scale);
                    let mut state = Evidence {
                        page: 10,
                        ..Default::default()
                    };
                    let mut status = String::new();
                    let mut draw = |ui: &mut Ui| {
                        ui.visuals_mut().dark_mode = dark;
                        ui.ctx().style_mut(|s| s.animation_time = 0.);
                        state.show(ui, &mut status);
                    };
                    let visible = |p: &Panel| {
                        for (s, r, clip) in &p.labels {
                            assert!(
                                r.left() >= clip.left() - 1.
                                    && r.right() <= clip.right() + 1.
                                    && r.right() <= w + 1.
                                    && r.left() >= -1.,
                                "{s} at {w} scale {scale} {r:?} {clip:?}"
                            );
                        }
                    };
                    panel.show(&mut draw);
                    panel.label("68 compatible   ·   7 for review   ·   3 unassessed");
                    panel.click("How were these counted?", &mut draw);
                    panel.show(&mut draw);
                    panel.label("Complete · 67 compatible throughout, 8 with a flag.");
                    panel.label("DOI 10.1186/s12987-024-00584-y");
                    visible(&panel);
                    panel.click("What counts as replication?", &mut draw);
                    panel.show(&mut draw);
                    panel.label("Sampling matrix");
                    visible(&panel);
                    for pair in CHECKS.windows(2) {
                        panel.section(pair[0].1, pair[1].1, &mut draw);
                        panel.show(&mut draw);
                        panel.label(pair[1].2);
                        visible(&panel);
                    }
                    for pair in NAMES.windows(2) {
                        panel.section(pair[0], pair[1], &mut draw);
                        panel.show(&mut draw);
                        let index = NAMES.iter().position(|s| s == &pair[1]).unwrap();
                        let current = Guide {
                            endpoint: index,
                            check: 0,
                        }
                        .card();
                        panel.label(current.units);
                        panel.label(&current.source);
                        visible(&panel);
                    }
                    panel.section(NAMES[7], NAMES[0], &mut draw);
                    panel.show(&mut draw);
                    panel.label(
                        "Table 2 · Hypothetical CV check. Excluded from the seven conversions.",
                    );
                    panel.label("0 compatible   ·   78 for review   ·   0 unassessed");
                    assert_eq!(state.guide.packet()["perfusionCheck"]["id"], "cvAssumingSE");
                }
            }
        }
    }

    #[test]
    fn compact_keyboard_can_change_check() {
        for dark in [false, true] {
            let mut p = Panel::new(340.);
            let mut state = Evidence {
                page: 10,
                ..Default::default()
            };
            let mut status = String::new();
            let mut draw = |ui: &mut Ui| {
                ui.visuals_mut().dark_mode = dark;
                ui.ctx().style_mut(|s| s.animation_time = 0.);
                state.show(ui, &mut status);
            };
            p.show(&mut draw);
            for _ in 0..4 {
                p.key(egui::Key::Tab, &mut draw);
            }
            p.key(egui::Key::Enter, &mut draw);
            p.show(&mut draw);
            p.label("CV assuming SE");
            for _ in 0..=CHECKS.len() {
                p.key(egui::Key::Tab, &mut draw);
            }
            p.key(egui::Key::Enter, &mut draw);
            p.show(&mut draw);
            p.label("Table 2 · Hypothetical CV check. Excluded from the seven conversions.");
            p.label("0 compatible   ·   78 for review   ·   0 unassessed");
            assert!(
                !p.labels.iter().any(|(s, _, _)| s == "CV assuming SD"),
                "keyboard left selection menu open"
            );
            p.section("Perfusion", "Unbound ratio", &mut draw);
            p.section("Unbound ratio", "Perfusion", &mut draw);
            p.show(&mut draw);
            p.label("Table 2 · Hypothetical CV check. Excluded from the seven conversions.");
            p.section("CV assuming SE", "Log Pc", &mut draw);
            p.show(&mut draw);
            p.label("Table 3 · One of seven conversion checks.");
            assert!(!p.labels.iter().any(|(s, _, _)| s.contains("Hypothetical")));
            assert_eq!(
                state.packet()["endpointGuide"]["perfusionCheck"]["id"],
                "logPc"
            );
        }
    }

    #[test]
    fn keyboard_can_change_endpoint() {
        let mut p = Panel::new(1600.);
        let mut guide = Guide::default();
        let mut draw = |ui: &mut Ui| guide.show(ui);
        p.show(&mut draw);
        p.key(egui::Key::Tab, &mut draw);
        p.key(egui::Key::Tab, &mut draw);
        p.key(egui::Key::Enter, &mut draw);
        p.show(&mut draw);
        assert_eq!(guide.endpoint, 1);
    }
}
