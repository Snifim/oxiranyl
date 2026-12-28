//! Frozen development outcomes. No scoring weights are embedded here.
use super::*;

pub(super) fn data_result() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../../benchmarks/bbb-balance-0100.json")))
}
pub(super) fn intake() -> &'static J {
    static R: OnceLock<J> = OnceLock::new();
    R.get_or_init(|| data::json(include_str!("../../../../benchmarks/endpoint-0100.json")))
}
const NAMES: [&str; 4] = [
    "Balanced logistic",
    "Extra trees",
    "Blend",
    "Calibrated blend",
];
pub(super) fn selection(choice: usize) -> &'static J {
    &data_result()["rows"][choice + 1]["method"]
}
fn result(ui: &mut Ui, title: &str, row: &J) {
    block(ui, |ui| {
        ui.label(egui::RichText::new(title).size(16.).strong());
        ui.add_space(4.);
        let m = &row["paired"]["candidate"];
        for (name, key) in [
            ("False positives", "eligibleFPR"),
            ("Positives found", "eligibleRecall"),
            ("Negative coverage", "negativeCoverage"),
            ("Positive coverage", "positiveCoverage"),
            ("Precision", "precision"),
        ] {
            let value = &m[key];
            if ui.available_width() >= 280. {
                ui.horizontal(|ui| {
                    ui.label(name);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.monospace(metric(value));
                    });
                });
            } else {
                ui.label(format!("{name}   {}", metric(value)));
            }
            if let Some(x) = value["rate"].as_f64() {
                let (rect, _) = ui.allocate_exact_size(
                    egui::vec2(ui.available_width(), 4.),
                    egui::Sense::hover(),
                );
                let palette = appearance::colors(ui);
                ui.painter().rect_filled(rect, 2., palette.rule);
                if x > 0. {
                    let mut fill = rect;
                    fill.set_width(rect.width() * x as f32);
                    ui.painter().rect_filled(fill, 2., palette.secondary);
                }
            }
        }
        ui.monospace(format!(
            "AUC {:.3}    Brier {:.6}",
            num(&row["auc"]),
            num(&row["brier"])
        ));
        let c = &row["counts"];
        ui.label(format!("True negatives {}   ·   False negatives {}",c[0][0],c[1][0]));
        small(
            ui,
            &format!("Deferred   {} negative  ·  {} positive", c[0][2], c[1][2]),
        );
    });
}
pub(super) fn show(ui: &mut Ui, choice: &mut usize) {
    let d = data_result();
    let rows = &d["rows"];
    ui.label(
        egui::RichText::new("False positives and recall")
            .size(21.)
            .strong(),
    );
    ui.label("Development comparison   ·   132 molecules in 108 groups   ·   18 negatives");
    small(ui,"0.24 remains active. These experiments reuse the 0.92 development splits. No alternative met all criteria.");
    neural_panel(ui);
    ui.add_space(6.);
    appearance::sections(ui, "research_arm", "Alternative", choice, &NAMES);
    let row = &rows[*choice + 1];
    if ui.available_width() > 660. {
        ui.columns(2, |cols| {
            result(&mut cols[0], "0.92 raw comparator", &rows[0]);
            result(&mut cols[1], NAMES[*choice], row);
        });
    } else {
        result(ui, "0.92 raw comparator", &rows[0]);
        result(ui, NAMES[*choice], row);
    }
    let diff = |i: usize| {
        row["counts"][i][1].as_i64().unwrap() - rows[0]["counts"][i][1].as_i64().unwrap()
    };
    ui.label(
        egui::RichText::new(format!(
            "Change from 0.92    {:+} false positives    ·    {:+} true positives",
            diff(0),
            diff(1)
        ))
        .strong(),
    );
    let fail = list(&row["failed"])
        .iter()
        .filter_map(J::as_str)
        .map(|k| match k {
            "eligibleRecall" => "recall",
            "negativeCoverage" => "negative coverage",
            "positiveCoverage" => "positive coverage",
            "coverage" => "overall coverage",
            "uncertain FPR improvement" => "uncertain false positive reduction",
            other => other,
        })
        .collect::<Vec<_>>()
        .join("  ·  ");
    ui.strong(format!("Criteria missed   {fail}"));
    small(ui,"False positives and positives found use all eligible negatives and positives respectively. Coverage counts calls. Precision uses positive calls only.");
    ui.collapsing("Paired differences and uncertainty",|ui|{
        for (label,key) in [("False positive rate","eligibleFPR"),("Recall","eligibleRecall"),("Coverage","coverage"),("Brier","brier")] {
            let ci=&row["interval"][key]["ci"];
            let undefined=&row["interval"][key]["undefined"];
            if let (Some(lo),Some(hi))=(ci[0].as_f64(),ci[1].as_f64()){
                ui.label(format!("{label}    {lo:+.4} to {hi:+.4}    ·    {undefined} undefined"));
            }else{
                ui.label(format!("{label}    Withheld   ·   {undefined} undefined"));
            }
        }
        small(ui,"Alternative minus comparator. 95% intervals from 10,000 paired group resamples with fixed predictions. They omit refitting uncertainty. Lower Brier is better.");
        ui.label(format!("Training prevalence baseline    Brier {:.6}    ·    Alternative minus prevalence {:+.6}",
            num(&d["prevalenceBrier"]),num(&row["brier"])-num(&d["prevalenceBrier"])));
    });
    ui.collapsing("Can we add more data?",|ui|{
        let c=&intake()["catalog"];
        ui.label(format!("{} assays   ·   {} publications   ·   {} observations admitted",c["assays"],c["publications"],c["recordsAdmitted"]));
        ui.label(format!("{} papers mention ratios of interest. {} have unbound exposure wording. {} appear in both lists.",c["ratioPapers"],c["unboundWording"],c["both"]));
        small(ui,"Publication metadata can identify sources. Values need rights, defined matrices, species, sampling time and matched chemical identity. Total and unbound exposure answer separate questions.");
    });
}
#[test]
fn development_comparisons_have_defined_denominators() {
    for (i, id) in ["balanced", "trees", "blend", "calibrated"]
        .iter()
        .enumerate()
    {
        assert_eq!(selection(i), *id);
    }
    for row in list(&data_result()["rows"]) {
        let m = &row["paired"]["candidate"];
        assert_eq!(m["eligibleFPR"]["denominator"], 18);
        assert_eq!(m["eligibleRecall"]["denominator"], 114);
        assert!(m["precision"]["rate"].is_number());
        assert!(!list(&row["failed"]).is_empty());
    }
}

pub(super) fn neural() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| data::json(include_str!("../../../../benchmarks/bbb-neural-0102.json")))
}
fn neural_panel(ui: &mut Ui) {
    let d = neural();
    ui.collapsing("Neural network · Research only", |ui| {
        ui.label("One fewer false positive and 13 fewer true positives than 0.92. The neural model made four more false positives than matched logistic regression. It missed the recall, false positive and Brier criteria.");
        ui.label("Of nine previous false positives, eight stayed positive and one was deferred. Seven deferred negatives became correct calls.");
        small(ui, "False positives use all 18 negatives. True positives use all 114 positives. Every row accounts for 132 parents, including deferrals.");
        for (title, row) in ["0.92 comparator", "Matched logistic", "Neural ensemble", "Calibrated ensemble"]
            .into_iter().zip(list(&d["rows"])) {
            let m = &row["metrics"];
            ui.separator();
            ui.strong(title);
            ui.label(format!("{} false positives   ·   {} true positives   ·   {} deferred", m["fp"],m["tp"],m["uncertain"]));
            ui.label(format!("{} true negatives   ·   {} false negatives",m["tn"],m["fn"]));
            small(ui, &format!("Brier {:.3}   ·   AUC {:.3}   ·   Negative average precision {:.3}",
                num(&row["brier"]),num(&row["auc"]),num(&row["negativeAP"])));
            for (key,label) in [("raw","0.92"),("logistic","logistic")] {
                let interval = &row["intervals"][key]["eligibleFPR"]["ci"];
                if let (Some(a),Some(b)) = (interval[0].as_f64(),interval[1].as_f64()) {
                    ui.label(format!("FPR change vs {label}   {:+.1} to {:+.1} percentage points",100.*a,100.*b));
                }
            }
        }
        small(ui, "95% intervals use 10,000 paired group resamples with fixed predictions. Training variability is excluded. Lower Brier is better.");
        ui.label(format!("{} of {} calls varied across three initializations. Prevalence baseline Brier {:.3}.",d["seedCallDisagreements"],d["n"],num(&d["prevalenceBrier"])));
        small(ui, "Ten descriptors, hidden layers of four and two units. False-positive reduction remains uncertain. Check the exported plan and failed criteria before interpreting this comparison.");
    });
}

#[test]
fn neural_aggregate_counts_and_scope() {
    let d=neural();
    assert_eq!(d["primary"],"0.24");
    assert_eq!(d["promoted"],false);
    let rows=list(&d["rows"]);
    assert_eq!(rows.len(),4);
    for row in rows {
        let m=&row["metrics"];
        assert_eq!(["tp","fp","tn","fn","uncertain"].iter().map(|key|m[*key].as_u64().unwrap()).sum::<u64>(),132);
        assert!(!list(&row["failed"]).is_empty());
    }
    assert_eq!(rows[0]["metrics"]["tp"],102);
    assert_eq!(rows[0]["metrics"]["fp"],9);
    assert_eq!(rows[2]["transitions"]["raw"]["trueNegativeClass"][1],serde_json::json!([0,8,1]));
    assert_eq!(rows[2]["transitions"]["raw"]["trueNegativeClass"][2],serde_json::json!([7,0,2]));
    assert_eq!(rows[2]["metrics"]["tp"],89);
    assert_eq!(rows[2]["metrics"]["fp"],8);
    assert_eq!(rows[2]["metrics"]["eligibleFPR"]["denominator"],18);
    assert!(rows[2]["intervals"]["raw"]["eligibleFPR"]["ci"][1].as_f64().unwrap() >= 0.);
}
