//! Read-only comparison of the three previously saved parent poses.
use super::*;
use std::sync::OnceLock;

const REPORT: &str = include_str!("../../benchmarks/cp17-pymol.json");

fn report() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| data::json(REPORT))
}

fn same_runs(cp: &J, evidence: &J) -> bool {
    let runs = &cp["variants"]["parent"]["runs"];
    let rows = &evidence["controls"];
    cp["sha256"] == evidence["inputs"]["8p0t.cif.gz"]
        && cp["chain"] == evidence["author"]
        && cp["reference"] == evidence["component"]
        && evidence["independentSearch"] == false
        && evidence["fitted"] == false
        && evidence["atoms"] == 44
        && rows.as_array().is_some_and(|a| a.len() == 3)
        && runs.as_array().is_some_and(|a| a.len() == 3)
        && (0..3).all(|i: usize| {
            let (r, row) = (&runs[i], &rows[i]);
            r["seed"] == row["seed"]
                && r["rmsd"] == row["saved"]
                && r["clashes"] == row["savedClashes"]
                && row["passes"] == false
                && row["pymol"]
                    .as_f64()
                    .is_some_and(|v| v > 2. && (v - num(&r["rmsd"])).abs() < 0.0001)
        })
}

fn element_count(atoms: &J, element: &str) -> usize {
    list(atoms).iter().filter(|a| *a == element).count()
}

fn identity(ui: &mut Ui, cp: &J, tv: &J) {
    ui.strong("Covalent docking on hold");
    let free = &cp["variants"]["parent"]["atoms"];
    let bound = &tv["atoms"];
    let expected = element_count(free, "C") + 4;
    let deposited = element_count(bound, "C");
    if expected != deposited {
        ui.label(format!("CP-17 plus threonine accounts for {expected} carbons. The deposited X5C model has {deposited}."));
    }
    small(
        ui,
        "X5C assigns carbon to C46 next to C45. The proposed mapping expects oxygen there. Product identity needs review. No covalent search was run.",
    );
}

pub fn show(
    ui: &mut Ui,
    cp: &J,
    tv: &J,
    pose: &mut usize,
    overlay: &mut bool,
    status: &mut String,
) {
    let evidence = report();
    if !same_runs(cp, evidence) {
        ui.label("Saved run identifiers or measurements differ. Comparison unavailable.");
        return;
    }
    ui.heading("CP-17 pose recovery");
    small(ui, "RMSD in Å   ·   44 shared atoms   ·   No fitting");
    let rows: Vec<Vec<String>> = list(&evidence["controls"])
        .iter()
        .map(|row| {
            vec![
                row["seed"].to_string(),
                format!("{:.4}", num(&row["saved"])),
                format!("{:.4}", num(&row["pymol"])),
            ]
        })
        .collect();
    table::show(
        ui,
        "cp17-readback",
        &["Seed", "Oxiranyl", "PyMOL"],
        &rows,
        Some(pose),
    );
    ui.checkbox(overlay, "Overlay deposited X5C");
    ui.label("All three poses missed the 2 Å cutoff.");
    small(
        ui,
        "PyMOL measured the same saved Vina poses. It did not predict new poses.",
    );
    ui.separator();
    identity(ui, cp, tv);
    ui.collapsing("Method and controls", |ui| {
        ui.label(format!("PyMOL {}   ·   8P0T   ·   β5 chain L", evidence["pymolVersion"].as_str().unwrap()));
        small(ui, "The comparison uses the better of two equivalent phenyl assignments. Moving the reference by 3 Å returned 3 Å. The archived noncovalent runs omitted catalytic Thr1.");
        small(ui, "An exact agreement here checks geometry only. It cannot establish affinity or the reaction product.");
    });
    if ui.button("Save comparison…").clicked() {
        *status = save("CP-17 comparison.json", REPORT.as_bytes());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn comparison_rejects_a_changed_frame_or_ranking() {
        let mut cp = data::json(include_str!("../../chemflow/web/tv-results.json"));
        assert!(same_runs(&cp, report()));
        cp["variants"]["parent"]["runs"]
            .as_array_mut()
            .unwrap()
            .swap(0, 1);
        assert!(!same_runs(&cp, report()));
        cp["variants"]["parent"]["runs"]
            .as_array_mut()
            .unwrap()
            .swap(0, 1);
        cp["reference"] = serde_json::json!("FA");
        assert!(!same_runs(&cp, report()));
    }
    #[test]
    fn comparison_selects_saved_pose_and_shows_identity_hold() {
        let cp = data::json(include_str!("../../chemflow/web/tv-results.json"));
        let tv = data::json(include_str!("../../chemflow/web/tv20s.json"));
        let (mut pose, mut overlay, mut status) = (0, false, String::new());
        let mut panel = crate::ui_test::Panel::new(297.);
        let mut draw = |ui: &mut Ui| show(ui, &cp, &tv, &mut pose, &mut overlay, &mut status);
        panel.click("17002", &mut draw);
        panel.click("Overlay deposited X5C", &mut draw);
        panel.label("Covalent docking on hold");
        panel
            .label("CP-17 plus threonine accounts for 44 carbons. The deposited X5C model has 45.");
        assert_eq!(pose, 2);
        assert!(overlay);
    }
}
