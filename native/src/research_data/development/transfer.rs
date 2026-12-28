//! Read-only ChEMBL and ZINC-22 evidence. No study records or inference calls.
use super::*;

pub(super) fn exposure() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../../benchmarks/exposure-0103.json")))
}
pub(super) fn review() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| {
        data::json(include_str!(
            "../../../../benchmarks/exposure-review-0103.json"
        ))
    })
}

pub(super) fn atlas() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../../benchmarks/bbb-atlas.json")))
}

pub(super) fn rat_repeats() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../../benchmarks/bbb-rat-repeats.json")))
}

fn replication(ui: &mut Ui, endpoint: usize) {
    let evidence = atlas();
    let screens = &evidence["chembl"];
    let key = ["total", "unbound"][endpoint];
    ui.strong("Repeated structures across papers");
    for (label, species) in [("Rat", "Rattus norvegicus"), ("Mouse", "Mus musculus")] {
        let r = &screens[format!("{species} {key}")];
        line(ui, label, format!("{} of {} structures", r["multiDocumentGraphs"], r["graphs"]));
    }
    small(ui, "Exact molecular graphs after screening. Papers can reuse observations or study different strains, doses and sampling times.");
    if endpoint == 1 {
        let repeats = rat_repeats();
        ui.strong(format!(
            "Rat studies · {} independent replications verified",
            repeats["independentReplicationVerified"]
        ));
        ui.collapsing("How were the rat comparisons checked?", |ui| {
            let flags = &repeats["firstFlag"];
            ui.label(format!(
                "{} recurring structures across {} papers gave {} comparisons. Each comparison counts once under its first warning.",
                repeats["graphs"], repeats["documents"], repeats["graphComparisons"]
            ));
            line(ui, "Includes a review article", flags["review"].to_string());
            line(ui, "Assay on hold", flags["heldAssay"].to_string());
            line(ui, "Shared author name", flags["sharedAuthor"].to_string());
            line(ui, "Other methods to check", flags["primaryReviewNeeded"].to_string());
            small(ui, "A shared author or identical value alone cannot prove sample reuse. The remaining pair differs in strain and infusion time according to ChEMBL.");
            let study = &repeats["orozco"];
            ui.strong("Orozco et al. · Rat exposure");
            ui.label(format!(
                "{} of {} compounds matched the database structure exactly. {} matched and also reported variability for brain and plasma concentrations and unbound fractions.",
                study["exactGraphs"], study["reportedCompounds"], study["exactGraphsWithAllFourCVs"]
            ));
            small(ui, &format!(
                "For {} compounds, some brain samples were below quantification. This includes the remaining comparison. No numerical bound on the ratio can be inferred. See the supplement to 10.1016/j.ejmech.2019.111813.",
                study["missingBrainConcentrationCVs"]
            ));
        });
        let issue = &evidence["ratGenotypes"];
        let arms = &issue["comparisons"];
        ui.strong("Genotype conflict · Withheld");
        ui.label(format!("{} describes knockout rats. Of {} values, {} match wild type and {} match knockout in the source supplement.",
            word(&issue["assay"]), issue["databaseRows"], arms["WT"], arms["KO"]));
        small(ui, "Compared to three decimal places. Includes uncertain chemical identities. No automatic relabeling. See sheet 7 of 10.1021/acs.jmedchem.0c02011.s002.");
    }
    ui.collapsing("Which membrane was measured?", |ui| {
        let overlap = &evidence["sameProgramOverlap"];
        ui.label("GI PAMPA uses a gastrointestinal membrane. The two NCATS brain-lipid datasets are separate studies of passive permeability.");
        line(ui, "Shared brain-lipid structures", overlap["shared"].to_string());
        line(ui, "Opposite sides of the cutoff", overlap["comparisons"]["oppositeSides"].to_string());
        small(ui, "Cutoff of 10 × 10⁻⁶ cm/s. Both screens came from NCATS. Agreement cannot establish replication across labs or exposure in a living brain.");
        let queue = &evidence["brainLipidReviewOnly"];
        let kept = &queue["structureReview"]["passedGraphs"]["outsideBothFlags"];
        ui.strong("Follow-up only");
        ui.label(format!("{} of {} structures remain after reviewing assay, identity and family flags. {} above and {} below the cutoff.",
            kept["graphs"], queue["uniqueGraphs"], kept["above10"], kept["below10"]));
        small(ui, "The family check used the 132-record development set. Other overlap may remain. None entered training.");
    });
}

pub(super) fn learning() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| {
        data::json(include_str!(
            "../../../../benchmarks/representation-0103.json"
        ))
    })
}

const OPTIONS: [&str; 2] = ["Total ratio", "Unbound ratio"];
const STUDIES: [&str; 2] = ["4 h infusion", "15 min after IV"];
const ENCODERS: [&str; 2] = ["Learned", "Calibrated"];
const REFS: [&str; 5] = [
    "Full fingerprints",
    "Untrained",
    "PCA",
    "Descriptors",
    "0.92 raw",
];
const KEYS: [&str; 5] = ["bits", "random", "pca", "descriptors", "raw"];

#[derive(Default)]
pub(super) struct State {
    endpoint: usize,
    study: usize,
    arm: usize,
    control: usize,
}

fn row(key: &str) -> &'static J {
    list(&learning()["rows"])
        .iter()
        .find(|r| r["method"] == key)
        .expect("unknown encoder arm")
}
fn word(x: &J) -> &str {
    x.as_str().expect("missing evidence label")
}
fn count(x: &J) -> u64 {
    x.as_u64().expect("missing evidence count")
}

fn line(ui: &mut Ui, label: &str, value: String) {
    ui.horizontal_wrapped(|ui| {
        ui.label(label);
        ui.strong(value);
    });
}

fn bar(ui: &mut Ui, name: &str, n: &J, total: &J) {
    let rate = count(n) as f32 / count(total) as f32;
    line(ui, name, format!("{n} / {total}   ·   {:.1}%", 100. * rate));
    let palette = appearance::colors(ui);
    let (mut rect, _) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 4.), egui::Sense::hover());
    ui.painter().rect_filled(rect, 2., palette.rule);
    if rate > 0. {
        rect.set_width(rect.width() * rate);
        ui.painter().rect_filled(rect, 2., palette.secondary);
    }
    ui.add_space(3.);
}

fn columns(ui: &mut Ui, mut content: impl FnMut(usize, &mut Ui)) {
    if ui.available_width() >= 665. {
        ui.columns(2, |cols| {
            for (i, col) in cols.iter_mut().enumerate() {
                content(i, col);
            }
        });
    } else {
        content(0, ui);
        content(1, ui);
    }
}

fn exclusions(ui: &mut Ui, entries: &J) {
    for (key, value) in entries.as_object().unwrap() {
        let label = match key.as_str() {
            "screened" => continue,
            "sourceOrFlag" => "Source, comment or quality flag",
            "multipleComponents" => "Multiple components",
            "unresolvedStereo" => "Unresolved stereochemistry",
            "incompleteTautomers" => "Incomplete tautomer search",
            "invalidField" => "Invalid structure field",
            "composition" => "Composition outside screen",
            "unsupported" => "Unsupported structure",
            "repeatReview" => "Duplicate or conflicting observations",
            "otherContext" => "Different experimental context",
            "unitOrType" => "Units or endpoint mismatch",
            "missing" => "Missing value",
            "matrix" => "Matrix mismatch",
            "species" => "Other or unclear species",
            "zero" => "Reported zero",
            "qualified" => "Qualified or bounded measurement",
            "definition" => "Unclear ratio definition",
            "developmentLink" => "Link to BBB development set",
            "exposureLink" => "Link to ChEMBL screen",
            "duplicateParent" => "Duplicate parent",
            _ => key,
        };
        line(ui, label, value.to_string());
    }
}

impl State {
    fn candidate(&self) -> &'static str {
        ["learned", "calibrated"][self.arm]
    }
    pub(super) fn selection(&self) -> J {
        serde_json::json!({"endpoint":exposure()["chemistry"]["views"][self.endpoint]["endpoint"],
            "document":exposure()["chemistry"]["examples"][self.study]["document"],
            "candidate":self.candidate(),"reference":KEYS[self.control]})
    }

    pub(super) fn assays(&mut self, ui: &mut Ui) {
        let d = exposure();
        let c = &d["chemistry"];
        let inv = &c["inventory"];
        ui.heading("Brain and plasma exposure");
        ui.label(format!(
            "ChEMBL 37   ·   {} activity records   ·   {} assays   ·   {} documents",
            inv["n"], inv["assays"], inv["documents"]
        ));
        small(ui,"Compare concentrations under the same protocol. Total drug includes bound drug. Unbound ratios depend on free concentrations in each compartment.");
        ui.add_space(8.);
        block(ui, |ui| {
            ui.strong("Matched rat observations");
            appearance::sections(ui, "ratio_study", "Protocol", &mut self.study, &STUDIES);
            let x = &c["examples"][self.study];
            ui.label(format!(
                "Sprague-Dawley rat   ·   {}   ·   {} complete pairs",
                word(&x["protocol"]),
                x["pairs"]
            ));
            small(
                ui,
                &format!(
                    "Medians include all complete pairs. {} of {} also pass the structure screen.",
                    x["structureReadyPairs"], x["pairs"]
                ),
            );
            columns(ui, |i, ui| {
                let (paired, all) = if i == 0 {
                    ("pairedTotal", "total")
                } else {
                    ("pairedUnbound", "unbound")
                };
                let v = &x[paired];
                ui.weak(["Total brain / plasma", "Unbound brain / plasma"][i]);
                ui.label(
                    egui::RichText::new(format!("{:.3}", num(&v["median"])))
                        .size(23.)
                        .strong(),
                );
                small(
                    ui,
                    &format!(
                        "Paired median   ·   range {:.3}–{:.3}",
                        num(&v["minimum"]),
                        num(&v["maximum"])
                    ),
                );
                small(
                    ui,
                    &format!(
                        "All numeric observations   {} / {}",
                        x[all]["n"],
                        x[["totalRows", "unboundRows"][i]]
                    ),
                );
            });
            ui.add_space(4.);
            bar(ui, "Unbound ratio below total", &x["lower"], &x["pairs"]);
            ui.label(format!(
                "Unbound results   ·   {} undetermined   ·   {} absent",
                x["explicitMissingUnbound"], x["absentUnbound"]
            ));
            if self.study == 0 {
                let source = &atlas()["friden"];
                small(ui, &format!("Table S6 · {} pairs have one rat. {} rows cite earlier work. {} unbound values reappear in a later compilation.",
                    source["smallerReportedN"]["1"], source["earlierSourceFlag"], source["morales"]["citedS6"]));
            } else {
                small(ui, word(&x["interpretation"]));
            }
            ui.collapsing("Study source and limits",|ui|{
                ui.label(format!("{}   ·   DOI {}",word(&x["document"]),word(&x["doi"])));
                ui.label(format!("Total {}   ·   Unbound {}",word(&x["totalId"]),word(&x["unboundId"])));
                small(ui,"A snapshot after dosing may precede equilibrium. Avoid pooling times, inferring transport mechanisms or extrapolating to human exposure.");
            });
        });
        block(ui, |ui| {
            ui.strong("All protocols   ·   Candidates for review");
            appearance::sections(
                ui,
                "ratio_endpoint",
                "Measure",
                &mut self.endpoint,
                &OPTIONS,
            );
            let v = &c["views"][self.endpoint];
            let n = &v["inventory"]["n"];
            ui.label(
                [
                    "BPR   ·   Total brain / plasma",
                    "K(p,uu,brain)   ·   Unbound brain / plasma",
                ][self.endpoint],
            );
            bar(ui, "Assay screen", &v["screen"]["n"], n);
            bar(ui, "Also passed structure screen", &v["structure"]["n"], n);
            ui.label(format!(
                "Rat {}   ·   Mouse {}   ·   {} distinct compound IDs   ·   {} documents",
                v["rat"]["n"],
                v["mouse"]["n"],
                v["structure"]["molecules"],
                v["structure"]["documents"]
            ));
            small(ui,&format!("{} shared parent keys with BBB development. Protocol and identity review remains open. No new training labels.",v["parentOverlap"]));
            ui.collapsing("Why records were set aside",|ui|{
                ui.strong("Assay screen");
                exclusions(ui,&v["reasons"]);
                ui.strong("Structure screen on retained records");
                exclusions(ui,&v["chemicalReview"]);
                small(ui,"First applicable reason per stage. Missing values stay separate from zeros. The earlier assay catalog used different search terms and may overlap.");
            });
        });
        block(ui, |ui| replication(ui, self.endpoint));
        let q = review();
        let reasons = &q["disposition"];
        block(ui, |ui| {
            ui.strong("Can we pair the two measurements?");
            bar(
                ui,
                "Ready for protocol review",
                &reasons["protocolReview"],
                &q["bothEndpoints"],
            );
            ui.label(format!(
                "{} documents   ·   {} reported compounds   ·   {} parent keys",
                q["reviewDocuments"], q["reviewMolecules"], q["reviewParents"]
            ));
            small(ui,&format!("{} review candidates come from the featured assays. {} come from other assays. Confirm dose, timing, route and methods before comparing.",q["inAnchorAssays"],q["outsideAnchorAssays"]));
            ui.collapsing("How records were grouped",|ui|{
                ui.label(format!("{} of {} rows lack usable species or strain information. The rest form {} groups by exact document, source, record, molecule, species and strain.",q["unknownContextRows"],q["rows"],q["groups"]));
                ui.label(format!("Only total {}   ·   Only unbound {}   ·   Both {}",reasons["totalOnly"],reasons["unboundOnly"],q["bothEndpoints"]));
                ui.label(format!("Among groups with both endpoints, {} have multiple results on one side, {} lack a numeric result, {} need assay review and {} need identity review.",reasons["ambiguous"],reasons["missingMeasurement"],reasons["assayReview"],reasons["identityReview"]));
                small(ui,"Post hoc inventory across both measures. Similar parent structures cannot establish an experimental match.");
            });
        });
        small(ui,"Adapted from ChEMBL 37, EMBL-EBI   ·   CC BY-SA 3.0 Unported   ·   License and source hashes in export");
    }

    pub(super) fn models(&mut self, ui: &mut Ui) {
        let d = learning();
        ui.heading("Does molecular pretraining help?");
        ui.label(format!(
            "{} development compounds   ·   {} groups   ·   {} negatives",
            d["n"], d["groups"], d["negatives"]
        ));
        small(ui,"The encoder learned to recover hidden fingerprint bits. BBB screening criteria remain unmet. The active 0.24 predictor was unchanged and outside this comparison.");
        ui.add_space(8.);
        appearance::sections(ui, "transfer_encoder", "Encoder", &mut self.arm, &ENCODERS);
        appearance::sections(ui, "transfer_ref", "Reference", &mut self.control, &REFS);
        let r = KEYS[self.control];
        let baseline = row(r);
        let model = row(self.candidate());
        let comparison = &model["comparisons"][r];
        columns(ui, |i, ui| {
            let (name, item) = [(REFS[self.control], baseline), (ENCODERS[self.arm], model)][i];
            let m = &item["metrics"];
            block(ui, |ui| {
                ui.strong(name);
                if count(&m["tn"]) + count(&m["fn"]) == 0 {
                    ui.strong(format!("{name} made no negative calls"));
                }
                for (label, key) in [
                    ("False positives", "eligibleFPR"),
                    ("True positives", "eligibleRecall"),
                    ("Decisions", "coverage"),
                ] {
                    bar(ui, label, &m[key]["numerator"], &m[key]["denominator"]);
                }
                ui.label(format!(
                    "{} deferred   ·   {} false negatives   ·   {} true negatives",
                    m["uncertain"], m["fn"], m["tn"]
                ));
                small(
                    ui,
                    &format!(
                        "ROC AUC {:.3}   ·   Brier {:.3}",
                        num(&item["auc"]),
                        num(&item["brier"])
                    ),
                );
            });
        });
        block(ui, |ui| {
            ui.strong("Where did the false positives go?");
            let t = &comparison["transitions"]["trueNegativeClass"];
            ui.label(format!("Earlier false positives   {}   ·   Corrected {}   ·   Deferred {}   ·   Still positive {}",baseline["metrics"]["fp"],t[1][0],t[1][2],t[1][1]));
            ui.label(format!(
                "{} new false positives came from prior negatives or deferrals.",
                count(&t[0][1]) + count(&t[2][1])
            ));
            let positives = &comparison["transitions"]["truePositiveClass"][1];
            ui.label(format!("Earlier true positives   {}   ·   Lost to negative {}   ·   Deferred {}   ·   Still positive {}", baseline["metrics"]["tp"], positives[0],positives[2],positives[1]));
            small(ui,"All eligible compounds count in these rates. Deferrals earn no credit for correct decisions.");
            ui.collapsing("Paired differences and uncertainty",|ui|{
                ui.label("Encoder minus reference   ·   percentage points   ·   95% intervals");
                for (name,k) in [("False positive rate","eligibleFPR"),("Recall","eligibleRecall"),("Coverage","coverage")]{
                    let ci=&comparison["delta"][k]["ci"];
                    if let (Some(lo),Some(hi))=(ci[0].as_f64(),ci[1].as_f64()){
                        let delta=num(&model["metrics"][k]["rate"])-num(&baseline["metrics"][k]["rate"]);
                        line(ui,name,format!("{:+.1}   ({:+.1} to {:+.1})",100.*delta,100.*lo,100.*hi));
                    }else{ui.label(format!("{name} interval unavailable"));}
                }
                small(ui,"10,000 paired group resamples with fixed predictions. Intervals exclude refitting uncertainty. Five historical folds reused. No independent validation.");
            });
            ui.collapsing("Decision rules and calibration",|ui|{
                ui.label("Low structural similarity defers first. Otherwise ≤0.35 calls negative, ≥0.70 calls positive and intermediate scores defer.");
                for (label,k) in [("Precision","precision"),("Positive coverage","positiveCoverage"),("Negative coverage","negativeCoverage")] {
                    line(ui,label,metric(&model["metrics"][k]));
                }
                ui.label("Screening requires both call directions in every fold, ≤20% false positive rate, ≥85% precision, ≥80% recall and ≥75% coverage overall and in each class.");
                ui.label(format!("Brier must beat fit prevalence ({:.3}). The upper 95% interval bound for the change in false positive rate must be below zero against both full and untrained controls.", num(&d["prevalenceBrier"])));
                ui.label(format!("Folds missing a call direction   {} / 5",list(&model["missingDirectionFolds"]).len()));
                if self.arm==1 {ui.label("Logit calibration left one fold unable to reach the negative cutoff. Across all folds the calibrated model made no negative calls.");}
            });
        });
        block(ui, |ui| {
            let z = &d["zinc"];
            ui.strong("ZINC-22   ·   Masked fingerprint reconstruction");
            ui.label(format!(
                "{} returned   ·   {} training parents   ·   {} held out",
                z["received"], z["fit"]["n"], z["held"]["n"]
            ));
            small(ui,"512 fingerprint bits compressed to 16 features. Lower masked loss means better reconstruction. ZINC supplied structures without BBB labels.");
            ui.collapsing("Initialization and exclusions",|ui|{
                for x in list(&d["pretraining"]){
                    ui.label(format!("Seed {}   ·   loss {:.4} vs {:.4} frequency baseline",x["seed"],num(&x["maskedLoss"]),num(&x["frequencyLoss"])));
                    small(ui,&format!("Before calibration   ·   recall {}   ·   {} false positives   ·   {} deferred",metric(&x["eligibleRecall"]),x["fp"],x["deferred"]));
                }
                ui.label(format!("{} of {} decisions varied across initializations, including deferrals.",d["variableCalls"],d["n"]));
                exclusions(ui,&z["excluded"]);
                small(ui,"One server sample. Overlap screening covers usable public keys only. No reserved cohorts were opened.");
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filters_and_expanded_evidence_fit_in_both_palettes() {
        for w in [340., 540., 664., 665., 920.] {
            for scale in [1., 2.] {
                for dark in [true, false] {
                    let mut panel = crate::ui_test::Panel::new(w);
                    panel.scale(scale);
                    for page in [8, 9] {
                        let mut state = Evidence {
                            page,
                            high: true,
                            ..Default::default()
                        };
                        let mut s = String::new();
                        let mut draw = |ui: &mut Ui| {
                            ui.visuals_mut().dark_mode = dark;
                            ui.ctx().style_mut(|s| s.animation_time = 0.);
                            state.show(ui, &mut s);
                        };
                        panel.show(&mut draw);
                        let check = |p: &crate::ui_test::Panel| {
                            for (label, rect, clip) in &p.labels {
                                assert!(
                                    rect.right() <= w + 1.
                                        && rect.left() >= -1.
                                        && rect.right() <= clip.right() + 1.,
                                    "{label} on {page} at {w} scale {scale} {rect:?} {clip:?}"
                                );
                            }
                        };
                        if page == 8 {
                            panel.click("Study source and limits", &mut draw);
                            panel.click("Why records were set aside", &mut draw);
                            panel.click("How records were grouped", &mut draw);
                            check(&panel);
                            panel.section(STUDIES[0], STUDIES[1], &mut draw);
                            panel.show(&mut draw);
                            panel.label("0.225");
                            panel.label("BPR   ·   Total brain / plasma");
                            panel.label("25 of 971 structures");
                            panel.click("Which membrane was measured?", &mut draw);
                            panel.label("Opposite sides of the cutoff");
                            panel.label("Follow-up only");
                            check(&panel);
                            panel.section(OPTIONS[0], OPTIONS[1], &mut draw);
                            panel.show(&mut draw);
                            panel.label("K(p,uu,brain)   ·   Unbound brain / plasma");
                            panel.label("17 of 448 structures");
                            panel.click("How were the rat comparisons checked?", &mut draw);
                            panel.label("Includes a review article");
                            panel.label("Orozco et al. · Rat exposure");
                            panel.label("Genotype conflict · Withheld");
                            panel.label("0.225");
                            check(&panel);
                        } else {
                            for label in [
                                "Paired differences and uncertainty",
                                "Decision rules and calibration",
                                "Initialization and exclusions",
                            ] {
                                panel.click(label, &mut draw);
                            }
                            panel.show(&mut draw);
                            panel.label("Precision");
                            check(&panel);
                            for pair in REFS.windows(2) {
                                panel.section(pair[0], pair[1], &mut draw);
                                panel.show(&mut draw);
                                check(&panel);
                            }
                            panel.section(ENCODERS[0], ENCODERS[1], &mut draw);
                            panel.show(&mut draw);
                            panel.label("Calibrated made no negative calls");
                            check(&panel);
                            panel.section(ENCODERS[1], ENCODERS[0], &mut draw);
                            panel.show(&mut draw);
                            assert!(!panel
                                .labels
                                .iter()
                                .any(|p| p.0 == "Calibrated made no negative calls"));
                        }
                        let packet = state.packet();
                        let x = &packet["transferSelection"];
                        if page == 8 {
                            assert_eq!(x["document"], "CHEMBL6074702");
                            assert_eq!(x["endpoint"], "unbound");
                        } else {
                            assert_eq!(x["reference"], "raw");
                            assert_eq!(x["candidate"], "learned");
                        }
                        assert_eq!(packet["selection"]["cutoffScope"], "BBB development only");
                        assert_eq!(packet["selection"]["positive"], 0.85);
                        assert_eq!(packet["brainExposure"]["chemistry"]["binaryLabelsAdded"], 0);
                        assert_eq!(packet["representationLearning"]["promoted"], false);
                        assert_eq!(packet["primary"], "0.24");
                        assert_eq!(packet["independentValidation"], false);
                    }
                }
            }
        }
    }
}
