//! Fixed development comparison. No project molecule or live inference is read.
use super::*;

const NAMES: [&str; 3] = ["Fingerprint", "0.92 raw", "Descriptors"];
const KEYS: [&str; 3] = ["bits", "raw", "descriptors"];
const CALLS: [&str; 3] = ["Negative", "Positive", "Deferred"];

pub(super) fn data_result() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| data::json(include_str!("../../../../benchmarks/paired-0110.json")))
}
pub(super) fn selection(index: usize, class: usize) -> J {
    serde_json::json!({"reference":KEYS[index],"actualClass":class})
}

fn metric_pair(ui: &mut Ui, name: &str, pair: &J, metric: &str) {
    let (a, b) = (&pair["baseline"][metric], &pair["candidate"][metric]);
    ui.label(format!(
        "{name}   {}/{} → {}/{}",
        a["numerator"], a["denominator"], b["numerator"], b["denominator"]
    ));
    if let Some(ci) = pair["delta"][metric]["ci"].as_array() {
        small(
            ui,
            &format!(
                "95% interval for change   {:+.1} to {:+.1} pp",
                100. * num(&ci[0]),
                100. * num(&ci[1])
            ),
        );
    }
}

pub(super) fn show(ui: &mut Ui, index: &mut usize, class: &mut usize) {
    let data = data_result();
    ui.heading("Which errors changed?");
    small(ui,"Historical BBB labels · 132 development molecules in 108 groups. The installed 0.24 predictor was outside this comparison.");
    appearance::sections(ui, "fusion_reference", "Reference", index, &NAMES);
    let p = &data["comparisons"][KEYS[*index]];
    block(ui, |ui| {
        ui.strong(format!("{} → equal-weight blend", NAMES[*index]));
        small(ui,"The blend averages fingerprint and descriptor scores. All eligible molecules count, including deferrals.");
        metric_pair(ui, "False positives", p, "eligibleFPR");
        metric_pair(ui, "True positives", p, "eligibleRecall");
        metric_pair(ui, "Decisions", p, "coverage");
        metric_pair(ui, "Coverage on negatives", p, "negativeCoverage");
        metric_pair(ui, "Coverage on positives", p, "positiveCoverage");
        ui.label(format!(
            "Brier score   {:.4} → {:.4}",
            num(&data["brier"][KEYS[*index]]),
            num(&data["brier"]["fusion"])
        ));
        small(ui,"Lower Brier is better. Intervals use 10,000 paired group resamples of fixed predictions. pp = percentage points.");
    });
    appearance::sections(
        ui,
        "fusion_class",
        "Labels",
        class,
        &["18 negatives", "114 positives"],
    );
    let matrix = &p[["trueNegativeClass", "truePositiveClass"][*class]];
    let wrong = 1 - *class;
    block(ui, |ui| {
        ui.strong(format!(
            "{} errors corrected · {} deferred instead",
            matrix[wrong][*class], matrix[wrong][2]
        ));
        ui.label(format!(
            "{} errors persisted · {} new errors",
            matrix[wrong][wrong],
            matrix[*class][wrong].as_u64().unwrap() + matrix[2][wrong].as_u64().unwrap()
        ));
        small(ui,"Read across each row from the reference decision to the blend. Each cell counts molecules.");
        for i in 0..4 {
            ui.columns(4, |cols| {
                for (j, col) in cols.iter_mut().enumerate() {
                    if i == 0 || j == 0 {
                        small(
                            col,
                            if i + j == 0 {
                                "From ↓"
                            } else {
                                CALLS[i + j - 1]
                            },
                        );
                    } else {
                        let n = matrix[i - 1][j - 1].as_u64().unwrap();
                        let fraction = n as f32 / if *class == 0 { 18. } else { 114. };
                        col.label(n.to_string());
                        col.add(
                            egui::ProgressBar::new(fraction)
                                .desired_width(col.available_width())
                                .desired_height(4.),
                        );
                    }
                }
            });
        }
        small(
            ui,
            "Bar lengths use the full selected class. A deferral is an unanswered case.",
        );
    });
    ui.strong("Research only · criteria missed");
    ui.label("This blend missed recall, coverage and Brier requirements. No independent test or improvement over 0.24 has been established.");
    ui.collapsing("Decision rules and limitations",|ui|{
        ui.label("Negative at or below 0.35. Positive at or above 0.70. Intermediate scores and insufficient similarity defer. No threshold tuning.");
        for issue in list(&data["failed"]){ui.label(issue.as_str().unwrap());}
    });
}

#[test]
fn tables_change_denominator_and_preserve_counts() {
    for index in 0..3 {
        for (class, count) in [18, 114].into_iter().enumerate() {
            let table = &data_result()["comparisons"][KEYS[index]]
                [["trueNegativeClass", "truePositiveClass"][class]];
            assert_eq!(
                list(table)
                    .iter()
                    .flat_map(list)
                    .map(|n| n.as_u64().unwrap())
                    .sum::<u64>(),
                count
            );
            for w in [340., 800.] {
                let mut panel = crate::ui_test::Panel::new(w);
                panel.show(|ui| show(ui, &mut index.clone(), &mut class.clone()));
                for (s, r, _) in &panel.labels {
                    assert!(r.right() <= w + 1., "{s} {r:?}");
                }
            }
        }
    }
}
