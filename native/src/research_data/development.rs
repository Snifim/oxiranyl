//! Frozen aggregate evidence. Controls here cannot reclassify a project.
use super::*;
mod paired;
mod balance;
mod transfer;
mod endpoints;
mod assays;
mod fusion;
pub(crate) use assays::read_assay;

const METHODS: [(&str, &str); 3] = [
    ("raw", "Uncalibrated"),
    ("sigmoid", "Sigmoid"),
    ("logit", "Logit calibration"),
];

#[derive(Default)]
pub(crate) struct Evidence {
    pub(crate) page: usize,
    exercise: paired::Exercise,
    transfer: transfer::State,
    guide: endpoints::Guide,
    assays: assays::Comparison,
    fusion_reference: usize,
    fusion_class: usize,
    method: usize,
    choice: usize,
    high: bool,
    excluded_pct: u32,
    extra_design_pct: u32,
}

fn nested() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../benchmarks/mac-bbb-092.json")))
}

fn distribution() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../benchmarks/logd-092.json")))
}

fn policy(method: usize, high: bool) -> &'static J {
    let threshold = if high { "0.85" } else { "0.70" };
    &nested()["policies"][format!("{}-{threshold}", METHODS[method].0)]
}

fn metric(value: &J) -> String {
    format!(
        "{} / {}   ·   {}",
        value["numerator"],
        value["denominator"],
        pct(&value["rate"])
    )
}

fn limits_page(ui: &mut Ui) {
    block(ui, |ui| {
        ui.heading("What the records support");
        ui.label("Development build   ·   Scientific approval pending");
        small(ui, "The public and synthetic checks cover the questions below. Independent review and researcher authorization are outstanding.");
    });
    for (area, scope, next) in [
        ("SAR","Exact activities in a matched assay context. Duplicate structures, bounds and mixed replicates need review.",
         "Confirm material identity, units and assay comparability before interpreting selectivity."),
        ("Docking","Custom recovery checks ranked heavy-atom RMSD in the receptor frame. The saved 1IEP pilot also requires contact recall.",
         "Independent complexes and plausibility checks are missing. CP-17 covalent recovery remains on hold."),
        ("Solvent MD","Occupancy and early versus late shifts describe the saved grid for each seed.",
         "Inspect equilibration, replicate agreement and sensitivity to the observation window. A stable contact cannot establish affinity or kinetics."),
        ("BBB","The primary rule remains 0.24. All six development rules missed the screening criteria.",
         "Independent studies, verified endpoint definitions and a blinded cohort are required. Do not infer human brain exposure.")
    ] {
        block(ui, |ui| {ui.strong(area);ui.label(scope);small(ui,next);});
    }
}

fn methods(ui: &mut Ui, selected: &mut usize, high: &mut bool) {
    let r = nested();
    let c = &r["curation"];
    let score = &r["scores"]["raw"];
    let negatives = num(&score["n"]) as usize - num(&score["positives"]) as usize;
    block(ui, |ui| {
        ui.heading("BBB   ·   Five grouped folds");
        ui.label(format!(
            "{} parents   ·   {} positive   ·   {negatives} negative   ·   {} groups",
            score["n"], score["positives"], c["groups"]
        ));
        ui.strong("All six rules failed the development screen");
        small(ui, "Historical labels only. The 0.24 primary predictor is unchanged. Each fold separates model fitting, calibration and assessment.");
        ui.collapsing("How the eligible set changed", |ui| {
            let d=&c["dispositions"];
            ui.label(format!("{} previous development records", c["original"]));
            ui.label(format!("{} in conflicting families   ·   {} linked to the comparison   ·   {} duplicate parents   ·   {} retained",
                d["discordantFamily"],d["archivedLink"],d["duplicateParent"],d["retained"]));
            small(ui, "All 49 previously retained parents with conflicting labels were excluded. B3DB reference links connect many records. Missing original study IDs prevent a claim of independence.");
            credit(ui);
        });
    });
    block(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for (i, (_, name)) in METHODS.iter().enumerate() {
                ui.selectable_value(selected, i, *name);
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Positive cutoff");
            ui.selectable_value(high, false, "0.70");
            ui.selectable_value(high, true, "0.85");
            small(ui, "Negative ≤ 0.35");
        });
        let arm = policy(*selected, *high);
        let m = &arm["paired"]["candidate"];
        let tn = num(&m["tn"]) as usize;
        let fp = num(&m["fp"]) as usize;
        let held = negatives - tn - fp;
        ui.add_space(4.);
        ui.strong(format!("{fp} false positives among {negatives} negatives"));
        ui.label(format!(
            "{tn} correct negative calls   ·   {held} deferred negatives"
        ));
        ui.label(format!(
            "{} correct positive calls   ·   {} false negatives   ·   {} deferred positives",
            m["tp"], m["fn"], m["uncertainPositive"]
        ));
        small(ui, &format!("Specificity among classified negative cases   {}. The false positive rate below includes all eligible negatives.",metric(&m["calledSpecificity"])));
        let metrics = [
            ("False positive rate", "eligibleFPR", "≤ 20%"),
            ("Recall", "eligibleRecall", "≥ 80%"),
            ("Precision", "precision", "≥ 85%"),
            ("Overall coverage", "coverage", "≥ 75%"),
            ("Negative coverage", "negativeCoverage", "≥ 75%"),
            ("Positive coverage", "positiveCoverage", "≥ 75%"),
        ];
        let rows = metrics
            .iter()
            .map(|&(label, k, goal)| {
                let state = if list(&arm["failed"]).iter().any(|v| v == k) {
                    "Miss"
                } else {
                    "Met"
                };
                vec![label.to_owned(), metric(&m[k]), format!("{state}  {goal}")]
            })
            .collect::<Vec<_>>();
        comparison(
            ui,
            "nested metrics",
            &["Measure", "Result", "Target"],
            &rows,
        );
        ui.label(format!(
            "Folds missing a call direction   {} / 5",
            list(&arm["missingDirectionFolds"]).len()
        ));
        if !list(&arm["unreachableFolds"]).is_empty() {
            small(
                ui,
                "The sigmoid cannot reach the negative cutoff in any fold. Other methods can reach it yet make few or no negative calls.",
            );
        }
        ui.collapsing("Calibration and uncertainty", |ui| {
            let method=METHODS[*selected].0;
            let s = &r["scores"][method];
            ui.label(format!("Brier loss   {:.3}   ·   Fit prevalence control   {:.3}", num(&s["brier"]),num(&r["scores"]["prevalence"]["brier"])));
            ui.label(format!("ROC AUC   {:.3}   ·   Average precision   {:.3}",num(&s["auc"]),num(&s["averagePrecision"])));
            small(ui,"Smaller Brier loss is better. The control uses the positive fraction in that fold’s fitting set.");
            if *selected>0 {
                let ci = &arm["deltaVsRaw"]["eligibleFPR"]["ci"];
                if ci.is_array() {
                    ui.label(format!("Change in false positive rate vs uncalibrated   ·   95% interval {:+.1} to {:+.1} percentage points",
                        num(&ci[0])*100.,num(&ci[1])*100.));
                    small(ui,"10,000 paired group resamples of fixed predictions. Training variability is outside this interval.");
                } else { ui.label("Interval unavailable"); }
            }
            for bin in list(&s["bins"]) {
                ui.label(format!("Score {:.1}–{:.1}   ·   {} cases{}",
                    num(&bin["lower"]), num(&bin["lower"])+0.1, bin["n"], if bin["sparse"]==true {"   ·   Sparse"}else{""}));
                small(ui,&format!("Mean {}   ·   Positive labels {}",pct(&bin["mean"]),pct(&bin["observed"])));
            }
        });
    });
}

fn distribution_page(ui: &mut Ui) {
    block(ui, |ui| {
        ui.heading("logD at pH 7.4   ·   Matched controls");
        let s = &distribution()["supported"];
        let ci = &s["conditional95"];
        ui.label(format!(
            "{} of {} held-out records met the similarity floor of 0.35",
            s["n"],
            distribution()["all"]["n"]
        ));
        ui.strong(format!(
            "Mean absolute error   {:.3} log units",
            num(&s["mae"])
        ));
        ui.label(format!(
            "Baseline error using the training median   {:.3} log units",
            num(&s["medianMAE"])
        ));
        ui.label(format!(
            "Paired difference   {:+.3}   ·   95% interval {:+.3} to {:+.3}",
            num(&s["change"]),
            num(&ci[0]),
            num(&ci[1])
        ));
        small(ui, &format!("{} chemical groups in one historical ChEMBL split. The interval uses 10,000 paired group resamples. Negative differences favor the model. This measures octanol/water distribution.",s["groups"]));
    });
}

fn source_audit() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../benchmarks/bbb-intake-093.json")))
}

fn planning(excluded_pct:u32, extra_design_pct:u32) -> J {
    let floor=source_audit()["minimumEffectivePerClass"].as_u64().unwrap();
    let retained=100-u64::from(excluded_pct.min(90));
    let inflation=100+u64::from(extra_design_pct.min(400));
    let n=(floor*inflation).div_ceil(retained);
    serde_json::json!({"scenarioOnly":true,"minimumEffectivePerClass":floor,
        "excludedPercent":100-retained,"designEffect":inflation as f64 / 100.,
        "recruitPerClass":n,"effectiveN":null,"admitted":0})
}

fn intake_page(ui: &mut Ui, excluded:&mut u32, inflation:&mut u32) {
    let audit = source_audit();
    block(ui, |ui| {
        ui.heading("Can these studies add independent BBB evidence?");
        ui.strong(format!("{} publications screened   ·   {} records admitted", list(&audit["sources"]).len(),audit["admitted"]));
        ui.label("The 18 negatives and 114 positives in the earlier development check cannot count as new external cases.");
        small(ui, &format!("The frozen comparison requires at least {} effectively independent parents per class in each compatible stratum. Study linkage, custody and paired power still need review.",audit["minimumEffectivePerClass"]));
        small(ui, "Published aggregates only. Source counts may overlap. No change to the 0.24 predictor.");
    });
    block(ui,|ui| {
        ui.strong("Plan an independent cohort");
        small(ui,"Hypothetical recruitment per class and stratum. Adjust assumptions about exclusions and clustering.");
        ui.horizontal_wrapped(|ui| {
            let label=ui.label("Excluded");
            ui.add(egui::Slider::new(excluded,0..=90).suffix("%")).labelled_by(label.id);
        });
        ui.horizontal_wrapped(|ui| {
            let label=ui.label("Extra for clustering");
            ui.add(egui::Slider::new(inflation,0..=400).suffix("%")).labelled_by(label.id);
        });
        if ui.button("Reset assumptions").clicked() { *excluded=0; *inflation=0; }
        let q=planning(*excluded,*inflation);
        ui.strong(format!("Plan for {} negative and {} positive parents",q["recruitPerClass"],q["recruitPerClass"]));
        small(ui,&format!("Assumed design effect {:.2}. Inflate 385 by this factor, divide by the retained fraction and round up. Effective size and paired power remain unknown.",num(&q["designEffect"])));
    });
    for s in list(&audit["sources"]) {
        block(ui, |ui| {
            ui.strong(format!("{}   ·   n = {}",s["source"].as_str().unwrap_or_default(),s["n"]));
            ui.label(s["endpoint"].as_str().unwrap_or_default());
            if let Some(groups)=s["counts"].as_object() {
                ui.horizontal_wrapped(|ui| {
                    for (name,n) in groups { ui.label(format!("{name} {n}")); }
                });
            }
            ui.label(s["decision"].as_str().unwrap_or_default());
            small(ui, s["overlap"].as_str().unwrap_or_default());
            small(ui, s["rights"].as_str().unwrap_or_default());
            if ui.button("Copy reference").clicked() {
                ui.ctx().copy_text(s["reference"].as_str().unwrap_or_default().to_owned());
            }
        });
    }
}

fn jq1_report() -> &'static J {
    static REPORT: OnceLock<J> = OnceLock::new();
    REPORT.get_or_init(|| data::json(include_str!("../../../benchmarks/jq1-results-0113.json")))
}

fn readiness() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../benchmarks/readiness-development.json")))
}

fn roadmap_page(ui:&mut Ui) {
    block(ui, |ui| {
        ui.heading("Evidence needed for 1.0");
        ui.label(format!("Development snapshot   ·   {}   ·   Independent decisions pending",
                         readiness()["version"].as_str().expect("snapshot version")));
        small(ui,"Each claim needs its own evidence. Open a claim for the next check and the responsible role. The snapshot does not inspect local studies.");
    });
    for item in list(&readiness()["claims"]) {
        block(ui, |ui| {
            let txt=|key:&str| item[key].as_str().unwrap_or_default();
            ui.strong(txt("claim"));
            ui.label(txt("evidence"));
            ui.label(txt("denominator"));
            small(ui,txt("limitations"));
            if txt("id")=="poses" {
                ui.collapsing("JQ1 · starting geometry and ranking",|ui|{
                    small(ui,"3MXF development case · known site and modeled lysine. Each start had three Vina searches. A hit requires a pose within 2 Å of the deposited ligand after symmetry mapping in the receptor frame.");
                    for (key, title) in [("ccd","CCD · charge +1"),("sgc","SGC · neutral")] {
                        ui.strong(title);
                        for seed in list(&jq1_report()["pools"][key]["selected"]) {
                            let r=&jq1_report()["cases"][format!("{key}-{seed}")];
                            let n=list(&r["runs"]).len();
                            ui.push_id((key,seed.to_string()),|ui|{
                                ui.collapsing(format!("Start {seed}   ·   top {}/{}   ·   any {}/{}",r["rankOne"],n,r["anyRank"],n),|ui|{
                                    ui.label(format!("Initial ring RMSD {:.3} Å", r["startRing"].as_f64().unwrap()));
                                    for run in list(&r["runs"]) {
                                        small(ui,&format!("Search {}  ·  first {:.2} Å  ·  best {:.2} Å (rank {})",run["seed"],run["leaderRmsd"].as_f64().unwrap(),run["bestRmsd"].as_f64().unwrap(),run["bestRank"]));
                                    }
                                });
                            });
                        }
                    }
                    small(ui,"Ring RMSD fits the seven-membered ring alone. The default missed in both states. CCD start 1705 found close poses but ranked them lower. Different starting shapes prevent isolating a charge effect. This test cannot establish affinity or the bound state.");
                });
            }
            if txt("id")=="BBB" {
                ui.collapsing("How deferrals can hide errors",|ui|{
                    small(ui,"Invented scores only. No predictor was run.");
                    for row in list(&readiness()["fictionalControls"]["cases"]) {
                        ui.strong(row["label"].as_str().unwrap_or_default());
                        ui.label(format!("{} of 8 called  ·  {} false positives among 4 negatives",row["called"],row["fp"]));
                        ui.label(format!("{} corrected  ·  {} deferred  ·  {} new false positives",
                            row["corrected"],row["avoidedByDeferral"],row["newErrors"]));
                    }
                    small(ui,"Declining every case leaves precision undefined. Both examples fail the coverage requirement.");
                });
            }
            ui.push_id(txt("id"),|ui| {
                ui.collapsing("What is missing?", |ui| {
                    ui.strong(txt("owner"));
                    ui.label(txt("next"));
                    ui.label(txt("source"));
                    if ui.button("Copy source SHA-256").clicked() {
                        ui.ctx().copy_text(txt("sha256").to_owned());
                    }
                });
            });
        });
    }
}

const PAGES: [&str; 13] = [
    "BBB development",
    "Study limits",
    "logD controls",
    "Earlier models",
    "Source audit",
    "1.0 readiness",
    "BBB lab exercise",
    "BBB comparison",
    "ChEMBL exposure",
    "ZINC-22 learning",
    "Endpoint guide",
    "Compare assays",
    "Model errors",
];

impl Evidence {
    pub(crate) fn location(&self) -> usize {
        self.page * 3 + if self.page == 11 { self.assays.view } else { 0 }
    }
    pub(crate) fn restore_location(&mut self, key:usize) {
        if key/3 < PAGES.len() {
            self.page=key/3;
            if self.page == 11 { self.assays.view=key%3; }
        }
    }
    pub(crate) fn open_assays(&mut self, worksheet: bool) {
        self.page = 11;
        self.assays.open(worksheet);
    }
    pub(crate) fn check_worksheet(&mut self, data: Result<String,String>){
        self.assays.check_report(data);
    }
    pub(crate) fn import_assay(&mut self, data: Result<String, String>) {
        self.assays.import(data);
    }
    pub(crate) fn capture_lab(&mut self, step: usize) {
        self.page = 6;
        self.exercise.capture(step);
    }
    fn packet(&self) -> J {
        serde_json::json!({"schema":"oxiranyl-evidence/1","bbb":nested(),"logD74":distribution(),
            "inventedComparison":self.exercise.packet(),
            "developmentComparison":balance::data_result(), "endpointIntake":balance::intake(),
            "comparisonPlan":include_str!("../../../docs/bbb-0100-plan.md"),
            "comparisonSelection":balance::selection(self.choice),
            "neuralDevelopment":balance::neural(),
            "pairedDevelopment":fusion::data_result(),
            "pairedPlan":include_str!("../../../docs/bbb-0110-plan.md"),
            "pairedSelection":fusion::selection(self.fusion_reference,self.fusion_class),
            "brainExposure":transfer::exposure(), "coReportedExposure":transfer::review(), "representationLearning":transfer::learning(),
            "assayComparison":self.assays.packet(),
            "endpointGuide":self.guide.packet(), "perfusionAudit":endpoints::perfusion(),
            "endpointAudit":transfer::atlas(), "ratRepeatAudit":transfer::rat_repeats(),
            "endpointSources":data::json(include_str!("../../../benchmarks/bbb-atlas-sources.json")),
            "transferSelection":self.transfer.selection(),
            "transferPlan":include_str!("../../../docs/bbb-0103-plan.md"),
            "sourceDigests":data::json(include_str!("../../../benchmarks/exposure-sources-0103.json")),
            "neuralPlan":include_str!("../../../docs/bbb-0102-plan.md"),
            "jq1Development":{"scope":"3MXF known site · starting geometry challenge · no affinity or protonation inference",
                              "thresholdAngstrom":2.0,"results":jq1_report()},
            "readiness":readiness(),"planning":planning(self.excluded_pct,self.extra_design_pct), "sourceAudit":source_audit(), "historicalBBB":report(), "historicalLogD74":logd(),
            "selection":{"page":PAGES[self.page],"cutoffScope":"BBB development only","method":METHODS[self.method].0,
                         "positive":if self.high {0.85} else {0.70},"negative":0.35},
            "primary":"0.24","scope":"Public exposure audit, diagnostic development comparisons and explicitly invented examples","independentValidation":false,
            "plan":include_str!("../../../docs/bbb-092-plan.md"),
            "roadmap":include_str!("../../../docs/roadmap-100.md")})
    }
    pub(crate) fn show(&mut self, ui: &mut Ui, status: &mut String) {
        let mut export = false;
        ui.horizontal_wrapped(|ui| {
            let available=ui.available_width();
            if available>=535. {
                ui.allocate_ui(egui::vec2(available-176.,30.),|ui|{
                    ui.vertical(|ui|{appearance::sections(ui,"evidence_sections","Evidence",&mut self.page,&PAGES);});
                });
            } else {
                ui.vertical(|ui|{appearance::sections(ui,"evidence_sections","Evidence",&mut self.page,&PAGES);});
            }
            if ui.button("Export all evidence…")
                .on_hover_text("Aggregate results, study limits and current selection. Excludes project records.")
                .clicked() {
                export = true;
            }
        });
        ui.add_space(6.);
        match self.page {
            0 => methods(ui, &mut self.method, &mut self.high),
            1 => limits_page(ui),
            2 => distribution_page(ui),
            5 => roadmap_page(ui),
            6 => self.exercise.show(ui,status),
            7 => balance::show(ui,&mut self.choice),
            8 => self.transfer.assays(ui),
            9 => self.transfer.models(ui),
            10 => self.guide.show(ui),
            11 => self.assays.show(ui),
            12 => fusion::show(ui,&mut self.fusion_reference,&mut self.fusion_class),
            4 => intake_page(ui,&mut self.excluded_pct,&mut self.extra_design_pct),
            _ => inventory(ui),
        }
        if export {
            *status = save("development-evidence.json", &provenance::export(&self.packet()));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn restore_worksheet_and_model_pages_without_reimport() {
        let mut d=Evidence::default();
        d.open_assays(true);
        let worksheet=d.location();
        d.open_assays(false);
        assert_ne!(d.location(),worksheet);
        d.restore_location(worksheet);
        assert_eq!((d.page,d.assays.view),(11,2));
        d.restore_location(36);
        assert_eq!(d.page,12);
        d.restore_location(usize::MAX);
        assert_eq!(d.page,12);
    }
    #[test]
    fn evidence_packet_keeps_selection_separate_from_primary_and_models() {
        let d = Evidence {
            page: 3,
            method: 2,
            high: true,
            ..Default::default()
        };
        let packet = d.packet();
        assert_eq!(packet["selection"]["positive"], 0.85);
        assert_eq!(packet["selection"]["method"], "logit");
        assert_eq!(packet["selection"]["page"], "Earlier models");
        assert_eq!(packet["sourceAudit"]["admitted"], 0);
        assert_eq!(packet["readiness"]["version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(packet["readiness"]["scientificPromotion"],false);
        assert!(list(&packet["readiness"]["claims"]).iter().any(|r| r["id"]=="perfusion"));
        let repeats = &packet["ratRepeatAudit"];
        assert_eq!(repeats["admitted"], 0);
        assert_eq!(repeats["independentReplicationVerified"], 0);
        assert_eq!(repeats["orozco"]["exactGraphsWithAllFourCVs"], 33);
        assert_eq!(repeats["orozco"]["comparisonHasBrainConcentrationCV"], false);
        assert_eq!(packet["endpointAudit"]["admittedForTraining"], 0);
        assert_eq!(packet["endpointAudit"]["admittedForIndependentValidation"], 0);
        assert_eq!(packet["endpointAudit"]["ratGenotypes"]["assay"], "CHEMBL4823491");
        assert_eq!(packet["endpointSources"]["schema"], "oxiranyl-bbb-atlas-sources/1");
        assert_eq!(list(&packet["sourceAudit"]["sources"]).len(), 4);
        assert_eq!(packet["primary"], "0.24");
        assert_eq!(packet["independentValidation"], false);
        assert_eq!(packet["historicalBBB"]["bundle"], report()["bundle"]);
        assert_eq!(
            packet["historicalLogD74"]["digest"],
            packet["logD74"]["model"]
        );
        assert_eq!(packet["bbb"]["policies"].as_object().unwrap().len(), 6);
    }
    #[test]
    fn recruitment_is_a_scenario_not_an_evaluation() {
        let mut state=Evidence::default();
        assert_eq!(state.packet()["planning"]["recruitPerClass"],385);
        state.excluded_pct=20;
        state.extra_design_pct=50;
        let p=state.packet();
        assert_eq!(p["planning"]["recruitPerClass"],722);
        assert_eq!(p["planning"]["admitted"],0);
        assert!(p["planning"]["effectiveN"].is_null());
        assert_eq!(p["primary"],"0.24");
        assert_eq!(p["independentValidation"],false);
    }
    #[test]
    fn all_pages_fit_and_controls_switch_the_denominator_safely() {
        for width in [340., 540., 920.] {
            for scale in [1., 2.] {
                let mut p = crate::ui_test::Panel::new(width);
                p.scale(scale);
                let mut state = Evidence::default();
                let mut status = String::new();
                let mut draw = |ui: &mut Ui| state.show(ui, &mut status);
                p.show(&mut draw);
                p.label("9 false positives among 18 negatives");
                p.click("0.85", &mut draw);
                p.show(&mut draw);
                p.label("7 false positives among 18 negatives");
                p.click("Sigmoid", &mut draw);
                p.show(&mut draw);
                p.label("11 false positives among 18 negatives");
                p.click("Logit calibration", &mut draw);
                p.show(&mut draw);
                p.label("7 false positives among 18 negatives");
                p.click("0.70", &mut draw);
                p.show(&mut draw);
                p.label("11 false positives among 18 negatives");
                p.click("Sigmoid", &mut draw);
                p.show(&mut draw);
                p.label("17 false positives among 18 negatives");
                for section in [
                    "Calibration and uncertainty",
                    "How the eligible set changed",
                ] {
                    p.click(section, &mut draw);
                    p.show(&mut draw);
                }
                let mut current="BBB development";
                for page in [
                    "Study limits",
                    "logD controls",
                    "Earlier models",
                    "Source audit",
                    "1.0 readiness",
                    "BBB comparison",
                    "ChEMBL exposure",
                    "ZINC-22 learning",
                    "Endpoint guide",
                    "Compare assays",
                    "Model errors",
                    "BBB development",
                ] {
                    p.section(current,page, &mut draw);
                    current=page;
                    p.show(&mut draw);
                    for (label, rect, _) in &p.labels {
                        assert!(
                            rect.right() <= width + 1.,
                            "clipping at {width} on {page} {label}"
                        );
                    }
                }
            }
        }
    }
}
