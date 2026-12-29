//! Local academic diagnostics. This page cannot change a primary call.
use super::*;
use std::sync::OnceLock;
mod development;
pub(crate) use development::{Evidence, read_assay};

fn report() -> &'static J {
    static BBB: OnceLock<J> = OnceLock::new();
    BBB.get_or_init(|| data::json(include_str!("../../benchmarks/mac-bbb-091.json")))
}
fn logd() -> &'static J {
    static D: OnceLock<J> = OnceLock::new();
    D.get_or_init(|| data::json(include_str!("../../benchmarks/logd-091.json")))
}
fn rate(v: &J) -> bool {
    v.as_f64().is_some_and(|x| (0.0..=1.).contains(&x))
}
fn absent(v: &J) -> bool {
    v.is_object()
        && matches!(v["status"].as_str(), Some("Withheld" | "Unavailable"))
        && v["reason"].is_string()
        && v.as_object().is_some_and(|m| m.len() == 2)
}

pub(super) fn valid(r: &J) -> bool {
    // Old archives predate both optional fields.
    if r.get("research091").is_none() && r.get("logD74").is_none() {
        return true;
    }
    let b = &r["research091"];
    let d = &r["logD74"];
    let m = &report()["model"];
    let expected = if num(&b["nearestSimilarity"]) >= num(&m["rule"]["similarity"])
        && num(&b["score"]) >= num(&m["rule"]["positive"])
    {
        "Likely BBB+"
    } else {
        "Uncertain"
    };
    let reason = if num(&b["nearestSimilarity"]) < num(&m["rule"]["similarity"]) {
        "Low structural similarity to the fitting set."
    } else if expected == "Likely BBB+" {
        "At or above the exploratory positive cutoff."
    } else {
        "Between the two decision cutoffs."
    };
    if !absent(b)
        && !(b["status"] == "Exploratory"
            && b["modelSHA256"] == report()["bundle"]
            && b["reason"] == reason
            && b["source"] == "BBBP-Atlas · CADD Research Group, College of Pharmaceutical Sciences, Zhejiang University"
            && b["endpoint"] == "Historical BBB class, 2D. Academic research only. No human exposure estimate."
            && b["fit"] == m["fit"]
            && b["calibration"] == m["calibration"]
            && b["algorithm"] == m["algorithm"]
            && b["rule"] == m["rule"]
            && b["decisionEnabled"] == false
            && b["historicalCall"] == expected
            && b["usedForFit"].is_boolean()
            && b["usedForCalibration"].is_boolean()
            && !(b["usedForFit"] == true && b["usedForCalibration"] == true)
            && rate(&b["nearestSimilarity"])
            && rate(&b["score"])
            && b["scoreRange"]
                .as_array()
                .is_some_and(|v| v.len() == 2 && v.iter().all(rate))
            && (num(&b["scoreRange"][0]) - num(&m["scoreRange"][0])).abs() < 1e-10
            && (num(&b["scoreRange"][1]) - num(&m["scoreRange"][1])).abs() < 1e-10
            && (num(&b["scoreRange"][0])..=num(&b["scoreRange"][1])).contains(&num(&b["score"])))
    {
        return false;
    }
    if absent(d) {
        return true;
    }
    let supported = num(&d["similarity"]) >= num(&logd()["floor"]);
    d["modelSHA256"] == logd()["digest"]
        && d["sourceSHA256"] == logd()["source"]
        && d["source"] == "AstraZeneca · ChEMBL via MoleculeNet"
        && d["endpoint"] == "Experimental octanol/water logD at pH 7.4"
        && d["units"] == "log10 ratio"
        && d["pH"] == 7.4
        && d["floor"] == logd()["floor"]
        && d["fit"] == logd()["fit"]
        && rate(&d["similarity"])
        && d["usedForFit"].is_boolean()
        && (if supported {
            d["status"] == "Exploratory" && d["estimate"].is_number()
        } else {
            d["status"] == "Outside domain" && d["estimate"].is_null()
        })
        && d["neighbors"].as_array().is_some_and(|rows| {
            rows.len() == 3
                && rows[0]["similarity"] == d["similarity"]
                && rows
                    .windows(2)
                    .all(|w| num(&w[0]["similarity"]) >= num(&w[1]["similarity"]))
                && rows.iter().all(|v| {
                    rate(&v["similarity"])
                        && v["observed"].is_number()
                        && v["chembl"].as_str().is_some_and(|s| {
                            s.strip_prefix("CHEMBL")
                                .is_some_and(|id| id.parse::<u64>().is_ok())
                        })
                })
        })
}
fn block(ui: &mut Ui, body: impl FnOnce(&mut Ui)) {
    egui::Frame::new()
        .fill(appearance::colors(ui).raised)
        .corner_radius(12.)
        .inner_margin(14.)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            body(ui)
        });
    ui.add_space(8.);
}
fn matched(v: &J) -> &'static str {
    if v == true {
        "yes"
    } else {
        "no"
    }
}
fn unavailable(ui: &mut Ui, v: &J) -> bool {
    if v.is_null() || absent(v) {
        ui.label(v["reason"].as_str().unwrap_or(
            "No 0.91 result in this record. Run Predict BBB with the academic bundle installed.",
        ));
        true
    } else {
        false
    }
}
fn limits(ui: &mut Ui) {
    ui.strong("Research only   ·   Negative call unreachable");
    let model = &report()["model"];
    ui.label(format!(
        "Calibrated range {:.3}–{:.3}   ·   Negative ≤ {:.2}   ·   Positive ≥ {:.2}",
        num(&model["scoreRange"][0]),
        num(&model["scoreRange"][1]),
        num(&model["rule"]["negative"]),
        num(&model["rule"]["positive"])
    ));
    small(ui, "Only 0.24 supplies the primary decision.");
}
fn credit(ui: &mut Ui) {
    small(ui,"BBBP-Atlas · CADD Research Group, College of Pharmaceutical Sciences, Zhejiang University · Academic research only");
}
pub(super) fn predictions(ui: &mut Ui, r: &J) {
    let d = &r["logD74"];
    let b = &r["research091"];
    block(ui, |ui| {
        ui.heading("Octanol / water distribution   ·   pH 7.4");
        if unavailable(ui, d) {
            return;
        }
        if let Some(x) = d["estimate"].as_f64() {
            ui.heading(format!("Predicted logD   {x:+.2}"));
        } else {
            ui.strong("Estimate withheld   ·   Outside domain");
        }
        ui.label(format!(
            "Closest similarity {}   ·   Minimum 0.350   ·   Parent in fit  {}",
            bbb_reporting::shown(num(&d["similarity"]), &[0.35]),
            matched(&d["usedForFit"])
        ));
        small(ui,"Includes the effect of ionization in the measured endpoint. No pKa or individual species are inferred. This estimate does not change the BBB prediction.");
        let rows = d["neighbors"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| {
                vec![
                    v["chembl"].as_str().unwrap().to_owned(),
                    format!("{:.3}", num(&v["similarity"])),
                    format!("{:+.2}", num(&v["observed"])),
                ]
            })
            .collect::<Vec<_>>();
        comparison(
            ui,
            "logd-neighbors",
            &["Fit reference", "Similarity", "Measured logD"],
            &rows,
        );
        small(ui,"AstraZeneca · ChEMBL via MoleculeNet. These measurements belong to the references. Mean absolute error was 0.69 across 548 supported test records.");
    });
    block(ui, |ui| {
        ui.heading("Historical BBB labels   ·   0.91");
        if unavailable(ui, b) {
            return;
        }
        let high = num(&b["rule"]["positive"]);
        let floor = num(&b["rule"]["similarity"]);
        ui.strong(format!(
            "Primary 0.24   ·   {}",
            r["label"].as_str().unwrap_or("Unavailable")
        ));
        ui.label(if b["historicalCall"] == "Uncertain" {
            "0.91 diagnostic   ·   Deferred"
        } else {
            "0.91 diagnostic   ·   Positive under the research rule"
        });
        limits(ui);
        ui.label(format!(
            "Diagnostic score {}   ·   Similarity {}   ·   Minimum ≈ {:.3}",
            bbb_reporting::shown(num(&b["score"]), &[high]),
            bbb_reporting::shown(num(&b["nearestSimilarity"]), &[floor]),
            num(&b["rule"]["similarity"])
        ));
        ui.label(format!(
            "Parent match   ·   Fit {}   ·   Calibration {}",
            matched(&b["usedForFit"]),
            matched(&b["usedForCalibration"])
        ));
        small(ui, b["reason"].as_str().unwrap_or(""));
        ui.collapsing("Check this score against historical labels", |ui|{
            let bins=&report()["comparison"]["candidateCommon"]["bins"];
            bbb_reporting::calibration(ui,b["score"].as_f64(),bins);
            small(ui,"Previously inspected B3DB cohort · 856 available scores. These frequencies include records below the similarity threshold.");
        });
        small(ui,"2D model with 2,464 fitting and 274 calibration records. Scores do not give the probability of human brain penetration. See Validation → Data & evidence.");
        credit(ui);
    });
}
// Keep each measurement next to its heading even when the inspector is open.
fn comparison(ui: &mut Ui, id: &str, headers: &[&str], rows: &[Vec<String>]) {
    if ui.available_width() >= 460. {
        table::show(ui, id, headers, rows, None);
        return;
    }
    for (i, row) in rows.iter().enumerate() {
        if i > 0 {
            ui.separator();
        }
        ui.strong(&row[0]);
        ui.horizontal_wrapped(|ui| {
            for (label, cell) in headers[1..].iter().zip(&row[1..]) {
                ui.label(format!("{label}  {cell}"));
            }
        });
    }
}
fn pct(x: &J) -> String {
    x.as_f64()
        .map(|v| format!("{:.1}%", v * 100.))
        .unwrap_or_else(|| "Undefined".into())
}
pub(super) fn inventory(ui: &mut Ui) {
    let r = report();
    let c = &r["comparison"];
    let a = &c["baseline"];
    let b = &c["candidate"];
    let d = logd();
    title(ui, "Data & evidence");
    small(ui,"Retrospective comparison   ·   867 eligible B3DB records of 1,424   ·   478 positive and 389 negative");
    ui.add_space(8.);
    block(ui, |ui| {
        limits(ui);
        let pair =
            |label: &str, k: &str| vec![label.to_owned(), a[k].to_string(), b[k].to_string()];
        let metric = |label: &str, k: &str| vec![label.to_owned(), pct(&a[k]), pct(&b[k])];
        let byclass = |name: &str, k: &str| {
            let t = &c["transitions"];
            vec![
                name.into(),
                pct(&t["baseline"][k]["rate"]),
                pct(&t["candidate"][k]["rate"]),
            ]
        };
        let rows = vec![
            pair("True positives", "tp"),
            pair("False positives", "fp"),
            pair("True negatives", "tn"),
            pair("False negatives", "fn"),
            pair("Deferred", "uncertain"),
            metric("Coverage", "coverage"),
            byclass("Positive coverage", "positiveCoverage"),
            byclass("Negative coverage", "negativeCoverage"),
            metric("Positive predictive value", "precision"),
            metric("Negative predictive value", "npv"),
        ];
        comparison(
            ui,
            "comparison091",
            &["Historical labels", "0.24 primary", "0.91 research"],
            &rows,
        );
        ui.label("The research model made 92 fewer false positives and deferred 252 more cases. All 426 calls were positive. Deferrals include 347 intermediate scores, 83 low similarities and 11 feature failures.");
        small(ui,"At a positive cutoff of 0.70 the new model made 261 false positives at 78.3% coverage. No threshold was changed after comparison.");
        ui.collapsing("Where did the false positives go?",|ui|{
            let t=&c["transitions"]["trueNegativeClass"];
            let rows=["Negative","Positive","Deferred"].iter().enumerate().map(|(i,k)|
                vec![k.to_string(),t[i][0].to_string(),t[i][1].to_string(),t[i][2].to_string()]).collect::<Vec<_>>();
            small(ui,"Only the 389 records labeled BBB−. Rows show the primary decision. Columns show the research rule.");
            comparison(ui,"transitions091",&["0.24 decision","Negative","Positive","Deferred"],&rows);
            ui.label("Of 228 previous false positives, 119 remained positive and 109 were deferred. None became a correct negative. Another 17 records became false positives.");
        });
        ui.collapsing("Paired differences and calibration",|ui|{
            let rows=[("False positive rate","falsePositiveRate"),("Positive recall","positiveRecall"),("Precision","precision"),("Coverage","coverage")].map(|(name,k)|{
                let diff=&c["paired95"][k]["difference"];
                vec![name.to_owned(),pct(&a[k]),pct(&b[k]),format!("{:+.1} to {:+.1}",100.*num(&diff[0]),100.*num(&diff[1]))]
            });
            comparison(ui,"paired091",&["Measure","0.24","0.91","95% Δ (pp)"],&rows);
            small(ui,"0.91 minus 0.24 in percentage points. Paired scaffold bootstrap over 674 groups. Recall and false positive rate include deferrals in their denominators.");
            ui.label("856 common scores   ·   ROC AUC 0.660 → 0.680   ·   Brier loss 0.262 → 0.290");
            small(ui,"In the 0.80–0.90 bin (620 records) the mean score was 0.864 and only 61.8% had positive labels. Lower Brier loss is better. Original study independence is unknown. This cohort was inspected during previous builds.");
        });
    });
    block(ui, |ui| {
        ui.heading("Training sources");
        ui.label("9,116 historical labels → 251 eligible Atlas rows → 187 new parents across fit and calibration");
        small(ui,"4,902 matched prior parents, 3,921 were unsupported or unresolved and 42 shared comparison scaffolds. Experimental provenance of the binary labels is unverified.");
        ui.label("Model fit   ·   1,533 B3DB   ·   762 Martins   ·   169 Atlas");
        small(ui,"274 records reserved for calibration. A separate 1,574 logBB records were audited for overlap only. No transport, exposure or logD labels enter this classifier.");
        let overlap = &r["audit"]["priorOverlap"];
        ui.label(format!("Conflicting labels   ·   {} of {} shared parents, including {} retained for development.",overlap["discordant"],overlap["parents"],overlap["discordantRetained"]));
        small(ui,"Post-fit audit across sources. Matching ignores stereochemistry and neutralizes charges. The disagreements need review.");
        credit(ui);
    });
    block(ui, |ui| {
        ui.heading("logD at pH 7.4   ·   ChEMBL");
        ui.label(format!(
            "{} rows   ·   {} unsupported   ·   {} fit   ·   {} held out",
            d["rows"], d["audit"]["unsupported"], d["fit"], d["test"]
        ));
        ui.label(format!(
            "Mean absolute error   {:.2}   ·   Median baseline {:.2}",
            num(&d["mae"]),
            num(&d["medianMAE"])
        ));
        small(ui,"548 of 652 held-out compounds reached 0.35 similarity. Error on those compounds was 0.69 log units. This split tests one source only.");
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn diagnostic_page_reflows_and_keeps_both_cutoffs_visible() {
        for width in [340., 540., 920.] {
            for scale in [1., 2.] {
                let mut panel = crate::ui_test::Panel::new(width);
                panel.scale(scale);
                panel.show(inventory);
                assert!(panel
                    .labels
                    .iter()
                    .any(|(s, _, _)| s.contains("0.35") && s.contains("0.85")));
                for (s, b, _) in &panel.labels {
                    assert!(b.right() <= width + 1., "clipped at {width} {s} {b:?}");
                }
            }
        }
    }
    #[test]
    fn archive_is_balanced_and_old_records_are_optional() {
        assert!(valid(&serde_json::json!({})));
        let c = &report()["comparison"];
        for key in ["baseline", "candidate"] {
            let v = &c[key];
            assert_eq!(
                ["tn", "tp", "fn", "fp", "uncertain"]
                    .iter()
                    .map(|k| num(&v[*k]))
                    .sum::<f64>(),
                num(&c["eligible"])
            );
        }
        let missing = serde_json::json!({"status":"Unavailable","reason":"No file"});
        let mut r = serde_json::json!({"research091":missing,"logD74":missing});
        assert!(valid(&r));
        r["logD74"]["estimate"] = 1.into();
        assert!(!valid(&r));
        assert_eq!(c["candidate"]["npv"], J::Null);
        let m = &report()["model"];
        for i in 0..=1 {
            let x = num(&m["sigmoid"][0]) * (i as f64) + num(&m["sigmoid"][1]);
            assert!((1. / (1. + (-x).exp()) - num(&m["scoreRange"][i])).abs() < 1e-10);
        }
        assert!(num(&m["scoreRange"][0]) > num(&m["rule"]["negative"]));
    }
}
