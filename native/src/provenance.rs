//! Record the exporter separately from the engine that produced a saved study.
use super::*;
pub fn record() -> J {
    serde_json::from_str(include_str!(concat!(env!("OUT_DIR"), "/build.json"))).unwrap()
}
pub fn label() -> String {
    format!(
        "{} UTC · {}{}",
        env!("OXIRANYL_DATE"),
        env!("OXIRANYL_GIT"),
        env!("OXIRANYL_STATE")
    )
}
pub fn show(ui: &mut Ui) {
    small(
        ui,
        &format!(
            "Built {} UTC{}",
            env!("OXIRANYL_DATE"),
            env!("OXIRANYL_STATE")
        ),
    );
    ui.add(
        egui::Label::new(
            egui::RichText::new(env!("OXIRANYL_GIT"))
                .small()
                .monospace(),
        )
        .wrap()
        .selectable(true),
    )
    .on_hover_text("Git commit");
}
pub fn export(value: &J) -> Vec<u8> {
    let mut obj = value.clone();
    obj["exportedBy"] = record();
    serde_json::to_vec_pretty(&obj).unwrap()
}
#[test]
fn build_stamp_matches_binary_and_keeps_original_provenance() {
    let stamp = record();
    assert_eq!(stamp["application"], env!("CARGO_PKG_VERSION"));
    assert_eq!(stamp["build"], env!("OXIRANYL_BUILD"));
    assert_eq!(stamp["gitCommit"], env!("OXIRANYL_GIT"));
    assert_eq!(stamp["buildDateUTC"].as_str().unwrap().len(), 10);
    let legacy = serde_json::json!({"application":"prior"});
    let copy: J = serde_json::from_slice(&export(&legacy)).unwrap();
    assert_eq!(copy["application"], "prior");
    assert_eq!(copy["exportedBy"], stamp);
    assert!(legacy.get("exportedBy").is_none());
}
