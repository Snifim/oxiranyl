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
