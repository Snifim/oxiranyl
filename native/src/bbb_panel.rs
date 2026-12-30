//! Separate the historical classifier, the provisional challenger and measured references.
use super::*;
use base64::{engine::general_purpose::STANDARD, Engine};

const ENDPOINTS: [(&str, &str); 5] = [
    ("pampa", "GI PAMPA"),
    ("pgp", "P-gp substrate"),
    ("bcrp", "BCRP substrate"),
    ("logBB", "Total logBB"),
    ("kpuu", "Rat Kp,uu"),
];

fn bounded(v: &J) -> bool {
    v.as_f64().is_some_and(|n| (0.0..=1.0).contains(&n))
}

fn valid(r: &J, record: usize) -> bool {
    if !matches!(
        r["schema"].as_str(),
        Some("oxiranyl-bbb/4" | "oxiranyl-bbb/5")
    ) || !component_contract(r)
        || r["record"] != record + 1
        || !r["values"].is_object()
    {
        return false;
    }
    if r["status"] == "Withheld" {
        return r["reason"].is_string()
            && r["score"].is_null()
            && r["label"].is_null()
            && r["panel"].is_null()
            && r["research091"].is_null() && r["logD74"].is_null();
    }
    static PRIOR: std::sync::OnceLock<J> = std::sync::OnceLock::new();
    let previous = PRIOR.get_or_init(|| {
        serde_json::from_str(include_str!("../../benchmarks/mac-bbb-024.json")).unwrap()
    });
    let score = num(&r["score"]);
    let expected = if num(&r["overlap"]["nearestSimilarity"]) < num(&r["policy"]["domainThreshold"])
    {
        "Uncertain"
    } else if score >= 0.70 {
        "Likely BBB+"
    } else if score <= 0.45 {
        "Likely BBB−"
    } else {
        "Uncertain"
    };
    if r["status"] != "Exploratory"
        || !research_data::valid(r)
        || !bounded(&r["score"])
        || r["label"] != expected
        || !bounded(&r["policy"]["domainThreshold"])
        || r["policyComparison"] != *previous
        || previous["rule"]["similarity"] != r["policy"]["domainThreshold"]
        || !r["overlap"]["usedForFit"].is_boolean()
        || !r["values"]["formula"].is_string()
        || !r["comparison"]["all"].is_object()
        || !bounded(&r["overlap"]["nearestSimilarity"])
        || r["policy"]["uncertaintyBand"] != serde_json::json!([0.45, 0.70])
    {
        return false;
    }
    if r["schema"] == "oxiranyl-bbb/4" {
        return panel_valid(r, &r["panel"], "panel");
    }
    ["neighbors", "transport", "candidate"]
        .iter()
        .all(|k| r[*k].is_null() || panel_valid(r, &r[*k], k))
}

fn component_contract(r: &J) -> bool {
    let keys = ["neighbors", "transport", "candidate", "research"];
    if r["schema"] == "oxiranyl-bbb/4" {
        return r.get("components").is_none() && keys[..3].iter().all(|k| r.get(*k).is_none());
    }
    if r.get("panel").is_some() || r["components"].as_object().map(|m| m.len()) != Some(keys.len())
    {
        return false;
    }
    keys.iter().all(|&k| {
        let state = r["components"][k].as_str();
        let expected = match state {
            Some("Not requested") => false,
            Some("Withheld") if r["status"] == "Withheld" => false,
            Some("Unavailable") if r["status"] == "Exploratory" => false,
            Some("Available") if r["status"] == "Exploratory" => true,
            _ => return false,
        };
        let present = |name: &str| {
            if expected {
                r[name].is_object()
            } else {
                r.get(name).is_none()
            }
        };
        if k == "research" {
            present("research091") && present("logD74")
        } else {
            present(k)
        }
    })
}

fn panel_valid(r: &J, p: &J, part: &str) -> bool {
    if p["schema"] != "oxiranyl-bbb-panel/1"
        || p["sha256"] != archive()["bundle"]
        || p["rule"] != archive()["rule"]
        || p["evidence"]["models"] != archive()["models"]
        || p["evidence"]["comparison"] != archive()["comparison"]
    {
        return false;
    }
    if p["status"] == "Withheld" {
        return part == "panel"
            && p["reason"].is_string()
            && p["outputs"].is_null()
            && p["label"].is_null()
            && p.get("neighbors").is_none();
    }
    let good = |k: &str| {
        let v = &p["outputs"][k];
        if !bounded(&v["similarity"])
            || !bounded(&v["floor"])
            || !v["overlap"].is_boolean()
            || !v["supported"].is_boolean()
            || v["supported"] != (num(&v["similarity"]) >= num(&v["floor"]))
            || v["floor"] != archive()["models"][k]["similarityFloor"]
            || v["n"] != archive()["models"][k]["fit"]
        {
            return false;
        }
        if v["supported"] == false && k != "bbb" {
            return v["value"].is_null();
        }
        match k {
            "kpuu" => v["value"].as_f64().is_some_and(|x| x > 0. && x.is_finite()),
            "logBB" => v["value"].as_f64().is_some_and(f64::is_finite),
            _ => bounded(&v["value"]),
        }
    };
    if p["status"] != "Exploratory" {
        return false;
    }
    let refs = list(&p["neighbors"]);
    let references = refs.len() == 3 && refs.iter().all(|v| valid_neighbor(&r["smiles"], v));
    let count = p["outputs"].as_object().map(|v| v.len());
    if part == "neighbors" {
        return references && count == Some(0) && p["label"].is_null();
    }
    let transport = || ENDPOINTS.iter().all(|(k, _)| good(k));
    if part == "transport" {
        return transport()
            && count == Some(ENDPOINTS.len())
            && p["label"].is_null()
            && p["neighbors"].is_null();
    }
    if !good("bbb")
        || (part == "panel" && (!transport() || !references || count != Some(6)))
        || (part == "candidate" && (count != Some(1) || !p["neighbors"].is_null()))
    {
        return false;
    }
    let b = &p["outputs"]["bbb"];
    let label = if b["supported"] == false {
        "Uncertain"
    } else if num(&b["value"]) >= num(&p["rule"]["positive"]) {
        "Likely BBB+"
    } else if num(&b["value"]) <= num(&p["rule"]["negative"]) {
        "Likely BBB−"
    } else {
        "Uncertain"
    };
    p["label"] == label && p["reason"].is_string()
}

// Similarity 1 can also occur for different graphs. Compare the exact
// canonical strings supplied by the same worker policy, including stereo.
fn valid_neighbor(query: &J, v: &J) -> bool {
    v["name"].is_string() && v["row"].is_string()
        && v["smiles"].as_str().is_some_and(|s| !s.is_empty())
        && query.as_str().is_some_and(|s| !s.is_empty())
        && bounded(&v["similarity"]) && v["logBB"].is_number()
        && v["sameGraph"] == (&v["smiles"] == query)
        && (v["sameGraph"] != true || v["similarity"].as_f64() == Some(1.))
}

#[test]
fn graph_identity_requires_agreement_even_for_fingerprint_ties() {
    use serde_json::json;
    let query = json!("C[C@H](O)Cl");
    let mut v = json!({"row":"1","name":"A","smiles":"C[C@@H](O)Cl",
                       "logBB":0.,"sameGraph":true,"similarity":1.});
    assert!(!valid_neighbor(&query, &v));
    v["sameGraph"] = false.into();
    assert!(valid_neighbor(&query,&v));
    v["smiles"] = query.clone();
    assert!(!valid_neighbor(&query,&v));
    v["sameGraph"] = true.into();
    assert!(valid_neighbor(&query,&v));
    v["similarity"] = 0.99.into();
    assert!(!valid_neighbor(&query,&v));
    v["smiles"] = json!("C[C@H](O)Cl.[Na+]");
    assert!(!valid_neighbor(&query,&v));
}

pub(super) fn archive() -> &'static J {
    static DATA: std::sync::OnceLock<J> = std::sync::OnceLock::new();
    DATA.get_or_init(|| {
        serde_json::from_str(include_str!("../../benchmarks/mac-bbb-025.json"))
            .expect("Panel report")
    })
}

impl App {
    pub fn accept_bbb(&mut self, ctx: &egui::Context, mut r: J) {
        self.bbb_images.clear();
        self.bbb = J::Null;
        #[cfg(target_os = "macos")]
        let same = r["sha256"] == document::source_hash(&self.source);
        #[cfg(not(target_os = "macos"))]
        let same = true;
        if !same || !valid(&r, self.record) {
            self.bbb_error = Some(if r.is_null() {
                self.jobs.status.clone()
            } else {
                "Incomplete or inconsistent BBB result. Check the installed worker and try again."
                    .into()
            });
            return;
        }
        if let Some(pictures) = r.as_object_mut().and_then(|m| m.remove("drawings")) {
            self.bbb_images = list(&pictures)
                .iter()
                .take(3)
                .map(|v| {
                    let data = v.as_str().filter(|s| s.len() == 360 * 216 * 4)?;
                    let rgb = STANDARD
                        .decode(data)
                        .ok()
                        .filter(|b| b.len() == 360 * 216 * 3)?;
                    Some(ctx.load_texture(
                        "BBB reference",
                        egui::ColorImage::from_rgb([360, 216], &rgb),
                        egui::TextureOptions::LINEAR,
                    ))
                })
                .collect();
        }
        self.bbb_error = None;
        r["reporting"] = bbb_reporting::report(&r, &archive()["comparison"]);
        r["exportedBy"] = provenance::record();
        self.bbb = r;
    }
}

pub fn review(ui: &mut Ui, result: &J) {
    let a = archive();
    let c = &a["comparison"];
    let chart = |ui: &mut Ui| {
        bbb_reporting::calibration(
            ui,
            bbb_reporting::candidate_score(result),
            &c["candidateCommon"]["bins"],
        )
    };
    if ui.available_width() >= 830. {
        ui.columns(2, |cols| {
            summary(&mut cols[0], c);
            chart(&mut cols[1]);
        });
    } else {
        if bbb_reporting::candidate_score(result).is_some() {
            chart(ui);
            ui.separator();
            summary(ui, c);
        } else {
            summary(ui, c);
            ui.separator();
            chart(ui);
        }
    }
    bbb_reporting::details(ui, result, c);
    ui.collapsing("Uncertainty and paired 95% intervals", |ui|{
        for (key,label) in [("precision","Precision"),("falsePositiveRate","False positive rate"),("positiveRecall","Recall"),("coverage","Coverage")] {
            let d=&c["paired95"][key]["difference"];
            ui.label(format!("{label}   {:+.1} to {:+.1} pp",100.*num(&d[0]),100.*num(&d[1])));
        }
        small(ui,"Change in percentage points, paired 95% intervals from 1,000 scaffold resamples. Each includes zero. Recall and false positive rate use all eligible positives and negatives. Coverage counts definitive calls.");
        let x=&c["baselineCommon"];
        let y=&c["candidateCommon"];
        ui.label(format!("{} scored by both   ·   ROC AUC {:.3} → {:.3}   ·   Brier {:.3} → {:.3}",x["n"],num(&x["auc"]),num(&y["auc"]),num(&x["brier"]),num(&y["brier"])));
        small(ui,"Lower Brier loss is better. The new model fits a sigmoid on out-of-fold scores. Calibration can change with chemical series and class prevalence.");
    });
}
fn summary(ui: &mut Ui, c: &J) {
    ui.heading("Compare model performance");
    small(ui,"B3DB   ·   1,424 records   ·   557 excluded   ·   867 eligible   ·   851 scored by both. Independent validation is pending.");
    let mut rows = vec![];
    for (label, key) in [
        ("False positives", "fp"),
        ("False positive rate", "falsePositiveRate"),
        ("Precision", "precision"),
        ("Recall", "positiveRecall"),
        ("Coverage", "coverage"),
        ("Deferred", "uncertain"),
    ] {
        let format = |v: &J| {
            if v.is_u64() {
                v.to_string()
            } else {
                format!("{:.1}%", 100. * num(v))
            }
        };
        rows.push(vec![
            label.into(),
            format(&c["baseline"][key]),
            format(&c["candidate"][key]),
        ]);
    }
    table::show(
        ui,
        "bbb_challenger",
        &["Measure", "0.24", "0.25"],
        &rows,
        None,
    );
    ui.label("0.24 retained · Candidate missed both targets.");
    small(ui,"389 negatives · 478 positives. Candidate decisions covered 667 of 1,424 original entries (46.8%).");
    ui.collapsing("Uncertainty and exclusions",|ui|{
        ui.label("Paired scaffold 95% intervals for change in percentage points");
        ui.label("Precision −1.3 to +2.9 · False-positive rate −5.9 to +3.4");
        small(ui,"Both include zero. Previously examined cohort. Of 200 candidate deferrals, 16 lacked usable features. Excluded entries are outside the eligible denominator.");
    });
    small(ui,"Both models predict historical BBB labels. The primary score is raw. The candidate uses sigmoid calibration.");
    small(
        ui,
        "Recall and false positive rate include all eligible members of the corresponding class.",
    );
}

fn support_line(v: &J) -> String {
    format!(
        "Similarity {}   ·   minimum ≈ {:.3}   ·   n = {}",
        bbb_reporting::shown(num(&v["similarity"]), &[num(&v["floor"])]),
        num(&v["floor"]),
        v["n"]
    )
}

pub fn card(ui: &mut Ui, r: &J, recent: bool) {
    let colors = appearance::colors(ui);
    egui::Frame::new()
        .fill(colors.raised)
        .corner_radius(12.)
        .inner_margin(12.)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            let p = if r["schema"] == "oxiranyl-bbb/5" {
                &r["candidate"]
            } else {
                &r["panel"]
            };
            let v = &p["outputs"]["bbb"];
            small(
                ui,
                if recent {
                    "0.25   ·   candidate"
                } else {
                    "0.24   ·   current model"
                },
            );
            if recent && p["status"] == "Withheld" {
                ui.heading("Withheld");
                ui.label(p["reason"].as_str().unwrap_or_default());
                return;
            }
            let (label, score, lo, hi, overlap) = if recent {
                (
                    &p["label"],
                    num(&v["value"]),
                    num(&p["rule"]["negative"]),
                    num(&p["rule"]["positive"]),
                    v["overlap"] == true,
                )
            } else {
                (
                    &r["label"],
                    num(&r["score"]),
                    0.45,
                    0.70,
                    r["overlap"]["usedForFit"] == true,
                )
            };
            ui.horizontal_wrapped(|ui| {
                ui.heading(label.as_str().unwrap_or_default());
                ui.label(format!(
                    "{} {}",
                    if recent { "Calibrated" } else { "Raw" },
                    bbb_reporting::shown(score, &[lo, hi, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 0.9])
                ));
            });
            let (rect, _) =
                ui.allocate_exact_size(egui::vec2(ui.available_width(), 18.), egui::Sense::hover());
            let bar = rect.shrink2(egui::vec2(4., 6.));
            let at = |s: f64| bar.left() + s as f32 * bar.width();
            ui.painter().rect_filled(bar, 3., colors.secondary);
            ui.painter().rect_filled(
                egui::Rect::from_x_y_ranges(at(lo)..=at(hi), bar.y_range()),
                0.,
                colors.control,
            );
            ui.painter()
                .circle_filled(egui::pos2(at(score), rect.center().y), 4.5, colors.ink);
            small(
                ui,
                &format!(
                    "0    ·    BBB− ≤ {lo:.2}    ·    uncertain    ·    ≥ {hi:.2} BBB+    ·    1"
                ),
            );
            let info = if recent {
                support_line(v)
            } else {
                format!(
                    "Similarity {}   ·   minimum ≈ {:.3}   ·   n = 1928",
                    bbb_reporting::shown(
                        num(&r["overlap"]["nearestSimilarity"]),
                        &[num(&r["policy"]["domainThreshold"])]
                    ),
                    num(&r["policy"]["domainThreshold"])
                )
            };
            small(ui, &info);
            if overlap {
                ui.strong("Training parent match");
            }
            if recent && v["supported"] == false
                || !recent
                    && num(&r["overlap"]["nearestSimilarity"])
                        < num(&r["policy"]["domainThreshold"])
            {
                ui.label("Low similarity overrides the score.");
            }
        });
}

fn decision_difference(a:Option<&str>,b:Option<&str>)->Option<&'static str>{
    let (a,b)=(a?,b?);
    match (a,b) {
        ("Likely BBB+","Likely BBB−")|("Likely BBB−","Likely BBB+")=>Some("Opposing classifications · Review the domain and chemical state"),
        ("Uncertain","Likely BBB+"|"Likely BBB−")=>Some("0.24 deferred · Only 0.25 made a call"),
        ("Likely BBB+"|"Likely BBB−","Uncertain")=>Some("0.25 deferred · Only 0.24 made a call"),
        _=>None,
    }
}
#[test]
fn deferral_is_not_an_opposing_prediction(){
    assert!(decision_difference(Some("Likely BBB+"),Some("Uncertain")).unwrap().contains("deferred"));
    assert!(decision_difference(Some("Likely BBB−"),Some("Likely BBB+")).unwrap().contains("Opposing"));
    assert_eq!(decision_difference(Some("Uncertain"),None),None);
}
pub fn results(ui: &mut Ui, r: &J) {
    let p = if r["schema"] == "oxiranyl-bbb/5" {
        &r["candidate"]
    } else {
        &r["panel"]
    };
    if ui.available_width() >= 610. {
        ui.columns(2, |cols| {
            card(&mut cols[0], r, false);
            card(&mut cols[1], r, true);
        });
    } else {
        card(ui, r, false);
        card(ui, r, true);
    }
    ui.add_space(6.);
    if let Some(row) = bbb_reporting::primary_range(r,&archive()["comparison"]) {
        ui.strong(format!("0.24 score band  {}   ·   {} of {} labeled BBB+",
            row["range"].as_str().unwrap_or_default(),row["positive"],row["bin"]["n"]));
        small(ui, "Previously examined B3DB records scored by both models. This frequency cannot predict an individual’s brain exposure.");
        if row["sparse"]==true {ui.label("Sparse band · Fewer than 30 records.");}
    }
    if r["overlap"]["usedForFit"]==true || p["outputs"]["bbb"]["overlap"]==true {
        let matched=match (r["overlap"]["usedForFit"]==true,p["outputs"]["bbb"]["overlap"]==true){
            (true,true)=>"0.24 and 0.25",(true,false)=>"0.24",_=>"0.25"
        };
        ui.strong(format!("{matched} training parent match · Charge state or stereochemistry may differ."));
    }
    if let Some(note)=decision_difference(r["label"].as_str(),p["label"].as_str()) {
        ui.strong(note);
    }
    small(
        ui,
        "0.25 missed its precision target. Review both fitting overlaps before comparing calls.",
    );
}
pub fn transport(ui: &mut Ui, p: &J) {
    if p["status"] != "Exploratory" || !p["outputs"]["pampa"].is_object() {
        return;
    }
    ui.heading("Transport and exposure");
    small(ui,"Expand a row for its definition and test error. Outside domain means insufficient similarity for an estimate.");
    small(ui,"GI PAMPA models a gastrointestinal membrane. Brain-lipid permeability and brain exposure require separate evidence.");
    for (k, name) in ENDPOINTS {
        let v = &p["outputs"][k];
        let text = match (k, v["value"].as_f64()) {
            (_, None) => "Outside domain".to_owned(),
            ("logBB", Some(n)) => format!("{n:+.2}   ·   log ratio"),
            ("kpuu", Some(n)) => format!("{n:.3}   ·   ratio"),
            (_, Some(n)) => format!("{n:.3}   ·   score"),
        };
        ui.push_id(k,|ui| {
            ui.collapsing(format!("{name}     {text}"),|ui|{
                let desc=match k{
                    "pampa"=>"NCATS AID 1508612 · GI PAMPA at pH 7.4, 30 minutes. The score estimates the High class (>100 × 10⁻⁶ cm/s). It has no units. The brain-lipid assay uses a different membrane and threshold.",
                    "pgp"|"bcrp"=>"Substrate classification only. Inhibition, transport rate and net brain uptake are separate questions.",
                    "logBB"=>"Estimated log₁₀ total brain to blood concentration ratio. Source conditions vary.",
                    _=>"Estimated unbound brain to plasma ratio in rats. Only 14 held-out structures. Error is reported in log₁₀ units.",
                };
                ui.label(desc);
                small(ui,&support_line(v));
                let t=&archive()["models"][k]["test"];
                if t["auc"].is_number(){
                    small(ui,&format!("Held out {}   ·   ROC AUC {:.3}   ·   Brier {:.3}",t["n"],num(&t["auc"]),num(&t["brier"])));
                }else{
                    small(ui,&format!("Held out {}   ·   Mean absolute error {:.3} log units",t["n"],num(&t["mae"])));
                }
            });
        });
        if v["overlap"] == true {
            small(ui, "Training parent match");
        }
    }
    small(ui,"Test errors include all scored test rows before similarity screening. P-gp, BCRP and rat models use Daood et al. data for noncommercial research.");
}

pub fn references(ui: &mut Ui, r: &J, images: &[Option<egui::TextureHandle>]) {
    let p = if r["schema"] == "oxiranyl-bbb/5" {
        &r["neighbors"]
    } else {
        &r["panel"]
    };
    if p["status"] != "Exploratory" {
        return;
    }
    ui.heading("Measured neighbors");
    small(ui,"Three nearest stereochemical fingerprints in the curated B3DB logBB table. Values belong to the reference compounds. Includes held-out logBB records. Similarity is Tanimoto on a 0–1 scale.");
    for (i, row) in list(&p["neighbors"]).iter().enumerate() {
        ui.separator();
        ui.push_id(i, |ui| {
            let summary = |ui: &mut Ui| {
                if row["sameGraph"] == true {
                    ui.strong("Same input structure");
                }
                ui.label(egui::RichText::new(row["name"].as_str().unwrap_or_default()).strong());
                ui.label(format!("logBB {:+.2}", num(&row["logBB"])));
                small(
                    ui,
                    &format!(
                        "Similarity {:.3}   ·   row {}",
                        num(&row["similarity"]),
                        row["row"].as_str().unwrap_or_default()
                    ),
                );
            };
            let picture = |ui: &mut Ui| {
                if let Some(Some(tex)) = images.get(i) {
                    let w = ui.available_width().min(190.);
                    ui.add(egui::Image::new((tex.id(), egui::vec2(w, w * 0.6))).corner_radius(8.));
                }
            };
            if ui.available_width() >= 460. && images.get(i).is_some_and(Option::is_some) {
                ui.horizontal(|ui| {
                    picture(ui);
                    ui.vertical(summary);
                });
            } else {
                summary(ui);
                picture(ui);
            }
            ui.collapsing("Reference structure", |ui| {
                ui.add(
                    egui::Label::new(row["smiles"].as_str().unwrap_or_default())
                        .wrap()
                        .selectable(true),
                );
            });
        });
    }
}

#[test]
fn review_fits_narrow_widths() {
    for width in [340., 440., 900.] {
        for scale in [1., 2.] {
            let mut ui = crate::ui_test::Panel::new(width);
            ui.scale(scale);
            ui.show(|u| review(u, &J::Null));
            assert!(ui.labels.iter().any(|l| l.0 == "Compare model performance"));
            assert!(
                ui.labels.iter().all(|l| l.1.right() <= width + 1.),
                "clipped at {width}"
            );
        }
    }
}

#[test]
fn reject_untrusted_results() {
    let mut r = serde_json::json!({"schema":"oxiranyl-bbb/4","status":"Withheld","record":1,"reason":"Example","values":{}});
    assert!(valid(&r, 0));
    assert!(!valid(&r, 1));
    r["score"] = J::from(0.1);
    assert!(!valid(&r, 0));
    r["status"] = J::from("Exploratory");
    assert!(!valid(&r, 0));
}

#[test]
fn layout_keeps_reference_and_model_cards_in_bounds() {
    let mut r = serde_json::json!({"label":"Likely BBB+","score":0.84,"panel":{"status":"Exploratory","label":"Uncertain","rule":archive()["rule"],"outputs":{},"neighbors":[]}});
    let example = serde_json::json!({"name":"A synthetic reference with a very long compound name that should wrap on a narrow screen","logBB":0.3,"similarity":0.6,"row":"1","smiles":"CCO"});
    r["panel"]["neighbors"] = serde_json::json!([example.clone(), example.clone(), example]);
    for key in ["bbb", "pampa", "pgp", "bcrp", "logBB", "kpuu"] {
        r["panel"]["outputs"][key] = serde_json::json!({"value":0.4,"similarity":0.5,"floor":0.2,"n":300,"supported":true,"overlap":false});
    }
    for width in [340., 440., 900.] {
        for scale in [1., 2.] {
            let mut panel = crate::ui_test::Panel::new(width);
            panel.scale(scale);
            panel.show(|ui| {
                results(ui, &r);
                transport(ui, &r["panel"]);
            });
            assert!(panel.labels.iter().any(|l| l.0 == "Transport and exposure"));
            for (s, b, _) in &panel.labels {
                assert!(b.right() <= width + 1., "clipped at {width} {s} {b:?}")
            }
            assert!(panel
                .labels
                .iter()
                .any(|l| l.0.contains("gastrointestinal membrane")));
            panel.click("GI PAMPA     0.400   ·   score", |ui| {
                results(ui, &r);
                transport(ui, &r["panel"]);
            });
            panel.show(|ui| {
                results(ui, &r);
                transport(ui, &r["panel"]);
            });
            assert!(panel.labels.iter().any(|l| l.0.contains("AID 1508612")));
            for (s, b, _) in &panel.labels {
                assert!(b.right() <= width + 1., "{width} {scale} {s}");
            }
            let mut outside = r.clone();
            let gi = &mut outside["panel"]["outputs"]["pampa"];
            gi["supported"] = J::from(false);
            gi["similarity"] = J::from(0.1);
            gi.as_object_mut().unwrap().remove("value");
            panel.show(|ui| {
                results(ui, &outside);
                transport(ui, &outside["panel"]);
            });
            assert!(panel
                .labels
                .iter()
                .any(|l| l.0.contains("GI PAMPA") && l.0.contains("Outside domain")));
            outside["panel"]["status"] = J::from("Withheld");
            panel.show(|ui| {
                results(ui, &outside);
                transport(ui, &outside["panel"]);
            });
            assert!(!panel.labels.iter().any(|l| l.0.contains("GI PAMPA")));
            panel.show(|ui| references(ui, &r, &[None, None, None]));
            for (s, b, _) in &panel.labels {
                assert!(b.right() <= width + 1., "clipped at {width} {s} {b:?}")
            }
        }
    }
}

#[test]
fn shared_component_fixtures() {
    let rows: J = serde_json::from_str(include_str!("../../tests/components_0200.json")).unwrap();
    for row in list(&rows) {
        let mut r = row.clone();
        let compatible = if r["schema"] == "oxiranyl-bbb/4" {
            let p = &mut r["panel"];
            p["sha256"] = archive()["bundle"].clone();
            p["rule"] = archive()["rule"].clone();
            p["evidence"] = serde_json::json!({"models":archive()["models"],"comparison":archive()["comparison"]});
            component_contract(&r) && panel_valid(&r, &r["panel"], "panel")
        } else {
            component_contract(&r)
        };
        assert_eq!(row["ok"], compatible, "{row}");
    }
}
