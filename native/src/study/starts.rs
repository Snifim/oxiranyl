//! Keep conformer selection separate from search randomization and reference comparison.
use super::*;
use crate::document::source_hash;
use std::sync::atomic::{AtomicU64, Ordering};

static SERIAL: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(super) struct Survey {
    pending: Option<u64>,
    pub(super) result: J,
    notice: String,
}

fn valid(data: &J) -> bool {
    let pool = list(&data["pool"]);
    let selected = list(&data["selected"]);
    let failed = list(&data["failed"]);
    if selected.len() != 3
        || selected[0] != 1700
        || selected[1] == selected[2]
        || !data["failed"].is_array()
        || pool.len() + failed.len() != 16
        || data["ringAtoms"].as_u64().unwrap_or(0) < 3
    {
        return false;
    }
    let mut seen = std::collections::BTreeSet::new();
    pool.iter().chain(failed).all(|r| {
        r["seed"]
            .as_u64()
            .is_some_and(|v| (1700..=1715).contains(&v) && seen.insert(v))
    }) && pool.iter().all(|r| {
        ["relative", "fromDefault", "separation"]
            .iter()
            .all(|k| r[*k].as_f64().is_some_and(|x| x.is_finite() && x >= 0.0))
    }) && selected[1] != 1700
        && selected[2] != 1700
        && selected
            .iter()
            .all(|s| pool.iter().any(|r| r["seed"] == *s))
}

impl Wizard {
    pub(super) fn survey_job(&mut self) -> J {
        let id = SERIAL.fetch_add(1, Ordering::Relaxed);
        self.starts = Survey {
            pending: Some(id),
            ..Default::default()
        };
        json!({"action":"study_starts","request":id,"ligand":self.ligand,
          "suffix":suffix(&self.ligand_file),"record":self.record})
    }

    pub(super) fn receive_starts(&mut self, data: J, jobs: &Jobs) {
        let Some(id) = self.starts.pending.take() else {
            return;
        };
        if data.is_null() || jobs.cancel.load(Ordering::Relaxed) {
            self.starts.notice = if jobs.cancel.load(Ordering::Relaxed) {
                "Comparison canceled.".into()
            } else {
                format!("Could not compare starts. {}", jobs.status)
            };
        } else if data["request"] == id
            && data["source"] == source_hash(&self.ligand)
            && data["record"] == self.record
            && data["suffix"] == suffix(&self.ligand_file)
            && valid(&data)
        {
            self.starts.result = data;
            self.starts.notice.clear();
        } else {
            self.starts.notice =
                "Starting geometry results discarded. Compare again for this ligand.".into();
        }
    }

    pub(super) fn start_controls(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        let current = self.start_seed.unwrap_or(1700);
        let mut seed = current;
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.label("3D start seed");
            ui.add(egui::DragValue::new(&mut seed).range(1700..=1715));
            if ui.button("Default").clicked() {
                seed = 1700;
            }
            if ui.button("Compare ring starts").clicked() {
                jobs.submit(self.survey_job());
            }
        });
        small(ui,"A ring can keep its starting shape throughout a search. Compare 16 ligand-only starts, then select one. Vina search seeds stay separate.");
        if !self.starts.notice.is_empty() {
            ui.label(&self.starts.notice);
            small(
                ui,
                "Retry the comparison or continue with the current start.",
            );
        }
        let r = &self.starts.result;
        if !r.is_null() {
            small(
                ui,
                &format!(
                    "{} ring atoms · {} of 16 converged",
                    r["ringAtoms"],
                    list(&r["pool"]).len()
                ),
            );
            for (name, id) in ["Default", "Low energy alternative", "Ring diversity"]
                .iter()
                .zip(list(&r["selected"]))
            {
                let row = list(&r["pool"]).iter().find(|v| v["seed"] == *id).unwrap();
                if ui
                    .selectable_label(*id == seed, format!("{id}  ·  {name}"))
                    .clicked()
                {
                    seed = id.as_u64().unwrap();
                }
                small(
                    ui,
                    &format!(
                        "ΔE {:.2} kcal/mol · {:.2} Å from default",
                        row["relative"].as_f64().unwrap(),
                        row["fromDefault"].as_f64().unwrap()
                    ),
                );
            }
            small(ui,"ΔE uses the lowest MMFF94 energy in this pool. RMSD fits all ring atoms. Similar starts can repeat. Neither value predicts affinity.");
            ui.collapsing("All starts and failures", |ui| {
                for row in list(&r["pool"]) {
                    ui.label(format!(
                        "{}  ·  {:.2} kcal/mol  ·  {:.2} Å",
                        row["seed"],
                        row["relative"].as_f64().unwrap(),
                        row["fromDefault"].as_f64().unwrap()
                    ));
                }
                for row in list(&r["failed"]) {
                    ui.label(format!(
                        "{}  ·  {}",
                        row["seed"],
                        row["reason"].as_str().unwrap_or("Failed")
                    ));
                }
            });
        }
        if seed != current {
            self.start_seed = (seed != 1700).then_some(seed);
            let error = std::mem::take(&mut self.error);
            self.invalidate();
            self.error = error;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bound_response_and_seed_lifetime() {
        let mut w = Wizard {
            ligand: "c1ccccc1".into(),
            ligand_file: "Input.smi".into(),
            ..Default::default()
        };
        let mut jobs = Jobs::default();
        let mut d = w.survey_job();
        assert!(d.get("coordinates").is_none() && d.get("reference").is_none());
        d["source"] = json!(source_hash(&w.ligand));
        d["ringAtoms"] = json!(6);
        d["pool"] = json!((1700..=1715)
            .map(|s| json!({"seed":s,"relative":0,"fromDefault":0,"separation":0}))
            .collect::<Vec<_>>());
        d["failed"] = json!([]);
        d["selected"] = json!([1700, 1709, 1715]);
        w.receive_starts(d.clone(), &jobs);
        assert_eq!(w.starts.result, d);
        let mut bad = d.clone();
        bad["pool"][1]["seed"] = json!(1715);
        assert!(!valid(&bad));
        for width in [280., 420.] {
            let mut panel = crate::ui_test::Panel::new(width);
            panel.show(|ui| w.start_controls(ui, &mut jobs));
            for (name, r, clip) in &panel.labels {
                assert!(
                    r.right() <= clip.right() + 1. && r.left() >= clip.left() - 1.,
                    "clip {name}"
                );
            }
        }
        w.start_seed = Some(1715);
        w.invalidate();
        let mut copy: Wizard = serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
        assert_eq!(copy.payload(&jobs, "study_review")["embeddingSeed"], 1715);
        assert!(copy.starts.result.is_null());
        copy.reset_starts();
        assert_eq!(copy.payload(&jobs, "study_review")["embeddingSeed"], 1700);
        d["request"] = w.survey_job()["request"].clone();
        w.record = 1;
        w.receive_starts(d, &jobs);
        assert!(w.starts.result.is_null());
        assert!(w.error.is_empty() && !w.starts.notice.is_empty());
        for seed in [1700, 1715] {
            w.start_seed = Some(seed);
            for cancel in [false, true] {
                jobs.cancel.store(cancel, Ordering::Relaxed);
                w.survey_job();
                w.receive_starts(J::Null, &jobs);
                assert!(!w.starts.notice.is_empty() && w.error.is_empty());
                assert_eq!(w.payload(&jobs, "study_review")["embeddingSeed"], seed);
            }
        }
    }
}
