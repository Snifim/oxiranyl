//! Derived display and export fields. The pinned archive remains unchanged.
use super::*;
use serde_json::json;

pub fn shown(x: f64, limits: &[f64]) -> String {
    let rounded = (x * 1000.).round() / 1000.;
    for &limit in limits {
        if rounded == (limit * 1000.).round() / 1000. && x != limit {
            return format!("{} {}", if x < limit { "<" } else { ">" }, limit);
        }
    }
    format!("{x:.3}")
}

fn interval(lower: f64) -> String {
    if lower == 0.9 {
        "0.90 – 1.00".into()
    } else {
        format!("{lower:.2} – <{:.2}", lower + 0.1)
    }
}

fn bin(score: Option<f64>, bins: &J) -> Option<usize> {
    let x = score.filter(|x| (0.0..=1.).contains(x))?;
    // Compare to exact decimal edges, including the closed right edge at 1.
    list(bins).iter().position(|v| {
        let lo = num(&v["lower"]);
        x >= lo && (lo == 0.9 || x < ((lo * 10.).round() + 1.) / 10.)
    })
}

fn counts(m: &J) -> J {
    let n = |k: &str| m[k].as_u64().expect("pinned model counts");
    let (tp, fp, tn, miss) = (n("tp"), n("fp"), n("tn"), n("fn"));
    let pos = tp + miss + n("uncertainPositive");
    let neg = n("n") - pos;
    let rate = |a: u64, b: u64| json!({"numerator":a,"denominator":b,"rate":(b!=0).then(||a as f64/b as f64)});
    json!({"coverage":rate(tp+fp+tn+miss,n("n")),"negativeCoverage":rate(fp+tn,neg),
        "positiveCoverage":rate(tp+miss,pos),"calledSpecificity":rate(tn,tn+fp),
        "calledSensitivity":rate(tp,tp+miss),"calledPrecision":rate(tp,tp+fp),
        "eligibleFalsePositiveRate":rate(fp,neg),"eligibleRecall":rate(tp,pos),
        "eligibleTrueNegativeRate":rate(tn,neg),"deferredPositive":n("uncertainPositive"),
        "deferredNegative":n("uncertain")-n("uncertainPositive"),"deferred":n("uncertain")})
}

pub(super) fn primary_range(r: &J, c: &J) -> Option<J> {
    let bins = &c["baselineCommon"]["bins"];
    let b = &bins[bin(r["score"].as_f64(), bins)?];
    let n=b["n"].as_u64().filter(|&n| n>0)?;
    let observed=b["observed"].as_f64().filter(|x| (0.0..=1.).contains(x))?;
    Some(json!({"range":interval(num(&b["lower"])),"bin":b,"positive":(observed*n as f64).round() as u64,"sparse":n<30}))
}

pub(super) fn candidate_score(r: &J) -> Option<f64> {
    let key = if r["schema"] == "oxiranyl-bbb/5" {
        if r["components"]["candidate"] != "Available" {
            return None;
        }
        "candidate"
    } else {
        "panel"
    };
    r[key]["outputs"]["bbb"]["value"].as_f64()
}

pub fn report(r: &J, c: &J) -> J {
    let score = candidate_score(r);
    let bins = &c["candidateCommon"]["bins"];
    let row = bin(score, bins).map(|i| {
        let v = &bins[i];
        json!({"range":interval(num(&v["lower"])),"bin":v,"sparse":num(&v["n"])<30.})
    });
    let failures = &c["featureFailures"];
    let below = &c["simBelow"];
    json!({"schema":"oxiranyl-bbb-report/1","primary":"0.24","candidate":"0.25",
        "endpoint":"Historical binary labels. Scores do not establish human brain exposure.",
        "calibration":"Primary raw forest score. Candidate sigmoid calibration. Lower bounds inclusive, upper bounds exclusive except 1. Sparse means fewer than 30 examples.",
        "cohort":"Previously examined B3DB comparison","eligible":c["eligible"],"excluded":c["excluded"],
        "jointlyScored":c["candidateCommon"]["n"],"candidateRange":row,"primaryRange":primary_range(r,c),
        "candidateDeferrals":{"featureFailure":failures,"lowSimilarity":below,
            "intermediateScore":num(&c["candidate"]["uncertain"]) as u64-num(failures) as u64-num(below) as u64},
        "primaryDeferralReasons":null,"baseline":counts(&c["baseline"]),"challenger":counts(&c["candidate"]),
        "transitions":null,"transitionStatus":"Unavailable. No paired per-record calls in the archive."})
}

pub fn calibration(ui: &mut Ui, score: Option<f64>, bins: &J) {
    let current = bin(score, bins);
    let colors = appearance::colors(ui);
    ui.heading("Candidate calibration");
    if let Some(i) = current {
        let b = &bins[i];
        let x = score.unwrap();
        let limits = (0..=10).map(|k| k as f64 / 10.).collect::<Vec<_>>();
        ui.strong(format!(
            "Your score {}   ·   {}   ·   {:.1}% labeled BBB+ among {} records",
            shown(x, &limits),
            interval(num(&b["lower"])),
            100. * num(&b["observed"]),
            b["n"]
        ));
    } else {
        small(ui, "No candidate score selected. No interval highlighted.");
    }
    if ui.available_width() >= 414. {
        small(
            ui,
            "Bars show the observed BBB+ fraction. Ticks mark the mean score.",
        );
    }
    let wide = ui.available_width() >= 414.;
    for (i, b) in std::iter::once(None)
        .chain(list(bins).iter().map(Some))
        .enumerate()
    {
        let active = i > 0 && current == Some(i - 1);
        let (rect, response) =
            ui.allocate_exact_size(egui::vec2(ui.available_width(), 24.), egui::Sense::hover());
        if active || response.hovered() || i % 2 == 1 {
            ui.painter().rect_filled(
                rect,
                5,
                if active {
                    colors.selected
                } else if response.hovered() {
                    colors.hover
                } else {
                    colors.zebra
                },
            );
        }
        let width = if wide {
            rect.width() * 0.68
        } else {
            rect.width()
        };
        let (cells, obs, mean) = if let Some(b) = b {
            let n = num(&b["n"]);
            let mean = num(&b["mean"]);
            let obs = num(&b["observed"]);
            (
                [
                    format!(
                        "{}{}",
                        if active { "● " } else { "" },
                        interval(num(&b["lower"]))
                    ),
                    format!("{n:.0}{}", if n < 30. { "*" } else { "" }),
                    format!("{mean:.3}"),
                    format!("{:.1}%", 100. * obs),
                ],
                obs,
                mean,
            )
        } else {
            (
                ["Range".into(), "Count".into(), "Mean".into(), "BBB+".into()],
                0.,
                0.,
            )
        };
        for (j, s) in cells.iter().enumerate() {
            let x = rect.left() + [0., 0.53, 0.75, 1.][j] * width;
            let align = if j == 0 {
                egui::Align2::LEFT_CENTER
            } else {
                egui::Align2::RIGHT_CENTER
            };
            ui.painter().text(
                egui::pos2(x + if j == 0 { 5. } else { -5. }, rect.center().y),
                align,
                s,
                egui::FontId::proportional(if width < 300. { 11. } else { 12. }),
                if i == 0 { colors.secondary } else { colors.ink },
            );
        }
        if wide {
            let bar = egui::Rect::from_x_y_ranges(
                rect.left() + width + 14. ..=rect.right() - 10.,
                rect.shrink(8.).y_range(),
            );
            if i == 0 {
                for (x, a, t) in [
                    (bar.left(), egui::Align2::LEFT_CENTER, "0%"),
                    (bar.right(), egui::Align2::RIGHT_CENTER, "100%"),
                ] {
                    ui.painter().text(
                        egui::pos2(x, bar.center().y),
                        a,
                        t,
                        egui::FontId::proportional(11.),
                        colors.secondary,
                    );
                }
            } else {
                let at = |n: f64| bar.left() + bar.width() * n as f32;
                ui.painter().rect_filled(bar, 3, colors.control);
                ui.painter()
                    .rect_filled(bar.with_max_x(at(obs)), 3, colors.secondary);
                ui.painter()
                    .vline(at(mean), bar.expand(4.).y_range(), (2., colors.ink));
            }
        }
    }
    small(ui,"● Selected range    * Fewer than 30 records. Only nonempty intervals are shown. Group frequencies cannot establish an individual outcome.");
}

pub fn details(ui: &mut Ui, r: &J, c: &J) {
    ui.add_space(8.);
    ui.collapsing("Calls, deferrals and denominators",|ui|{
        let summary=report(r,c);
        let mut rows=Vec::new();
        for (label,key) in [("All calls","coverage"),("Coverage among negatives","negativeCoverage"),("Coverage among positives","positiveCoverage"),
            ("Specificity on calls","calledSpecificity"),("Sensitivity on calls","calledSensitivity"),("Precision","calledPrecision"),
            ("False positives / negatives","eligibleFalsePositiveRate"),("True negatives / negatives","eligibleTrueNegativeRate"),("Recall on all positives","eligibleRecall")]{
            let fmt=|v:&J|v["rate"].as_f64().map_or_else(||"Unavailable".into(),
                |rate|format!("{}/{} · {:.1}%",v["numerator"],v["denominator"],rate*100.));
            rows.push(vec![label.into(),fmt(&summary["baseline"][key]),fmt(&summary["challenger"][key])]);
        }
        table::show(ui,"bbb_denominators",&["Measure","0.24","0.25"],&rows,None);
        small(ui,"Coverage is grouped by true class. Specificity and sensitivity on calls omit deferred cases. The models can call different subsets.");
        let d=&summary["candidateDeferrals"];
        ui.label(format!("Candidate deferrals   ·   {} feature failures   ·   {} below similarity floor   ·   {} intermediate scores",d["featureFailure"],d["lowSimilarity"],d["intermediateScore"]));
        small(ui,"Primary deferral reasons and individual transitions are unavailable. Totals alone cannot distinguish a corrected error from a new deferral.");
    });
}

#[test]
fn calibration_boundaries_support_and_margins() {
    let c = &super::bbb_panel::archive()["comparison"];
    let bins = &c["candidateCommon"]["bins"];
    for (x, i) in [
        (0., 0),
        (0.1, 1),
        (0.3, 3),
        (0.799999, 7),
        (0.8, 8),
        (0.803, 8),
        (0.9, 9),
        (1., 9),
    ] {
        assert_eq!(bin(Some(x), bins), Some(i));
    }
    for x in [None, Some(f64::NAN), Some(1.1)] {
        assert_eq!(bin(x, bins), None);
    }
    let report_for = |x| report(&json!({"panel":{"outputs":{"bbb":{"value":x}}}}), c);
    let d = report_for(0.803);
    assert_eq!(d["candidateRange"]["bin"]["n"], 345);
    assert_eq!(d["baseline"]["calledSpecificity"]["denominator"], 280);
    assert_eq!(d["challenger"]["calledSpecificity"]["denominator"], 269);
    assert_eq!(d["candidateDeferrals"]["intermediateScore"], 159);
    assert!(d["transitions"].is_null());
    assert_eq!(report_for(0.10)["candidateRange"]["sparse"], true);
    assert!(report(&J::Null, c)["candidateRange"].is_null());
    assert_eq!(shown(0.6999, &[0.7]), "< 0.7");
    assert_eq!(shown(0.45001, &[0.45]), "> 0.45");
    assert_eq!(shown(0.7, &[0.7]), "0.700");
}

#[test]
fn primary_band_matches_the_archived_frequency_and_keeps_the_raw_score() {
    let c=&bbb_panel::archive()["comparison"];
    for b in list(&c["baselineCommon"]["bins"]){
        let r=json!({"score":b["lower"]});
        let range=primary_range(&r,c).unwrap();
        assert_eq!(&range["bin"],b);
        assert!((num(&range["positive"])/num(&b["n"])-num(&b["observed"])).abs()<1e-8);
    }
    assert!(primary_range(&json!({}),c).is_none());
    assert!(primary_range(&json!({"score":1.1}),c).is_none());
}

#[test]
fn archived_candidate_highlight_requires_a_score_from_this_result() {
    let mut r = json!({"schema":"oxiranyl-bbb/5","components":{"candidate":"Not requested"},
        "candidate":{"outputs":{"bbb":{"value":0.35}}},"panel":{"outputs":{"bbb":{"value":0.91}}}});
    assert_eq!(candidate_score(&r), None);
    r["components"]["candidate"] = "Available".into();
    assert_eq!(candidate_score(&r), Some(0.35));
    r["schema"] = "oxiranyl-bbb/4".into();
    assert_eq!(candidate_score(&r), Some(0.91));
}
