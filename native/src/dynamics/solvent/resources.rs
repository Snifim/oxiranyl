//! The compute mode is part of the study. The pause timer applies to one start or resume.
use super::*;

const QUIET: &str = "Quiet · 2 threads";
const STANDARD: &str = "Standard · 4 threads";

pub(super) fn available(choice: &str, report: &J) -> bool {
    if matches!(choice, "CPU" | "Quiet") {
        return true;
    }
    let name = if choice == "Auto" {
        raw(&report["recommended"])
    } else {
        choice
    };
    matches!(name, "CPU" | "OpenCL" | "Metal")
        && raw(&report["checksum"]).len() == 64
        && list(&report["rows"])
            .iter()
            .any(|r| r["platform"] == name && r["passed"] == true)
}

pub(super) fn mode_name(plan: &J) -> &'static str {
    match raw(&plan["backend"]) {
        "OpenCL" => "Apple GPU · OpenCL",
        "Metal" => "Apple GPU · Metal",
        _ if plan["threads"] == 2 => QUIET,
        _ => STANDARD,
    }
}

pub(super) fn mode(ui: &mut Ui, choice: &mut &'static str, report: &J, approved: &mut bool) {
    let previous = *choice;
    ui.horizontal_wrapped(|ui| {
        for (key, label) in [
            ("Quiet", QUIET),
            ("CPU", STANDARD),
            ("Auto", "Automatic"),
            ("OpenCL", "Apple GPU · OpenCL"),
            ("Metal", "Apple GPU · Metal"),
        ] {
            if key == "Metal"
                && !list(&report["host"]["platforms"])
                    .iter()
                    .any(|p| p == "Metal")
            {
                continue;
            }
            if ui
                .add_enabled(
                    available(key, report),
                    egui::SelectableLabel::new(*choice == key, label),
                )
                .clicked()
            {
                *choice = key;
            }
        }
    });
    if previous != *choice {
        *approved = false;
    }
    if !available("Auto", report) {
        muted(
            ui,
            "Open Mac compute to compare devices and enable tested options.",
        );
    }
    let actual = if *choice == "Auto" {
        raw(&report["recommended"])
    } else {
        *choice
    };
    if *choice == "Auto" {
        ui.strong(format!("Automatic → {actual} · synthetic benchmark"));
    }
    muted(
        ui,
        match actual {
            "Quiet" => "Quiet requests two threads and can take longer.",
            "OpenCL" => "Apple GPU · single precision. Results can differ from CPU runs.",
            "Metal" => "Apple GPU · mixed precision. Results can differ from CPU runs.",
            _ => "Standard uses four CPU threads.",
        },
    );
    muted(
        ui,
        "Serious or critical thermal pressure pauses work at a checkpoint.",
    );
}

fn device_card(ui: &mut Ui, row: &J, baseline: f64) {
    ui.group(|ui| {
        ui.set_width((ui.available_width() - 2.).max(200.));
        let cpu = row["platform"] == "CPU";
        let label = if cpu {
            "CPU · 4 threads".to_owned()
        } else {
            format!(
                "{} · {} · {}",
                raw(&row["device"]),
                raw(&row["platform"]),
                raw(&row["precision"])
            )
        };
        ui.strong(label);
        if let Some(speed) = row["nsDay"].as_f64() {
            ui.heading(format!("{speed:.2} ns/day"));
            if cpu {
                ui.label("Reference for speed, energy and forces");
            } else if baseline > 0. {
                ui.label(format!("{:.2}× CPU throughput", speed / baseline));
            }
            let rates = list(&row["rates"])
                .iter()
                .map(|r| format!("{:.2}", num(r)))
                .collect::<Vec<_>>()
                .join(" · ");
            muted(ui, format!("Trials · {rates} ns/day"));
            muted(
                ui,
                format!("Setup and warm-up · {:.2} s", num(&row["setupSeconds"])),
            );
        }
        if row["passed"] == true {
            ui.label("Checks passed · restart verified");
        } else {
            ui.colored_label(ui.visuals().error_fg_color, "Unavailable · check failed");
            ui.label(raw(&row["error"]));
        }
        if row["energyError"].is_number() {
            muted(
                ui,
                format!(
                    "|ΔE| per particle · {:.3e} kJ/mol",
                    num(&row["energyError"])
                ),
            );
            muted(
                ui,
                format!("Relative force error · {:.3e}", num(&row["forceError"])),
            );
        }
    });
}

impl Study {
    pub(super) fn compute_ui(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        ui.heading("Mac compute");
        let report = &self.hardware;
        let host = &report["host"];
        muted(
            ui,
            format!(
                "{}  ·  macOS {}  ·  OpenMM {}",
                raw(&host["chip"]),
                raw(&host["os"]),
                raw(&host["openmm"])
            ),
        );
        if !list(&host["platforms"]).iter().any(|p| p == "Metal") {
            muted(ui,"Native Metal dynamics is unavailable in this runtime. The viewer still uses Metal.");
        }
        if report["stale"] == true {
            ui.label("The saved comparison is outdated or unreadable. Compare again before selecting a GPU.");
        }
        let rows = list(&report["rows"]);
        if !rows.is_empty() {
            heading(
                ui,
                &format!("Automatic selection · {}", raw(&report["recommended"])),
            );
            let cpu = rows
                .iter()
                .find(|r| r["platform"] == "CPU")
                .map_or(0., |r| num(&r["nsDay"]));
            let stamp = raw(&report["createdUTC"]);
            let stamp = stamp
                .get(..16)
                .map(|v| format!("{} UTC", v.replace('T', " ")))
                .unwrap_or_default();
            muted(
                ui,
                format!(
                    "Synthetic helix · {} particles · {} K · {stamp}",
                    report["particles"], report["kelvin"]
                ),
            );
            for pair in rows.chunks(2) {
                if pair.len() == 2 && ui.available_width() > 620. {
                    ui.columns(2, |columns| {
                        for (col, r) in columns.iter_mut().zip(pair) {
                            device_card(col, r, cpu);
                        }
                    });
                } else {
                    for r in pair {
                        device_card(ui, r, cpu);
                    }
                }
            }
            muted(ui,"1 fs reference · Median of three warmed integration windows. Timings exclude preparation, checkpoint I/O and analysis. Larger systems can rank differently.");
            muted(ui,"Same starting coordinates · |ΔE| ≤ 0.01 kJ/mol per particle · relative force error ≤ 1%. These short checks cannot establish equilibration or binding.");
            ui.horizontal_wrapped(|ui| {
                if ui.button("Use Automatic").clicked() && available("Auto", report) {
                    self.form.compute = "Auto";
                    self.approved = false;
                    self.page = 0;
                }
                if ui.button("Export comparison…").clicked() {
                    if let Ok(bytes) = serde_json::to_vec_pretty(report) {
                        jobs.status = crate::jobs::save("mac-compute.json", &bytes);
                    }
                }
            });
        }
        ui.separator();
        ui.label("Run a local comparison");
        muted(ui,"Uses only a synthetic helix in water. Runs short dynamics on the CPU and available GPUs. A new result replaces this Mac’s previous comparison.");
        ui.checkbox(&mut self.benchmark_ok, "Authorize this synthetic benchmark");
        if ui
            .add_enabled(
                self.benchmark_ok && !jobs.busy(),
                egui::Button::new("Compare CPU and GPU"),
            )
            .clicked()
        {
            self.send(json!({"op":"benchmark","confirmed":true}));
        }
    }
}

pub(super) fn timer(ui: &mut Ui, minutes: &mut u32, approved: &mut bool) {
    let previous = *minutes;
    ui.label("Pause after");
    ui.horizontal_wrapped(|ui| {
        ui.selectable_value(minutes, 0, "Off");
        for m in [5, 15, 30, 60] {
            ui.selectable_value(minutes, m, format!("{m} min"));
        }
    });
    if previous != *minutes {
        *approved = false;
    }
    if *minutes == 0 {
        muted(
            ui,
            "Stop resumes from the last checkpoint. Up to 5 ps may need repeating.",
        );
    } else {
        muted(ui, "Each start or resume starts a fresh timer. Preparation counts. Work pauses at the next checkpoint, which can take longer.");
    }
}

fn duration(seconds: u64) -> String {
    match seconds {
        0..=59 => format!("{seconds} s"),
        60..=3599 => format!("{} min {} s", seconds / 60, seconds % 60),
        _ => format!("{} h {} min", seconds / 3600, seconds % 3600 / 60),
    }
}

pub(super) fn progress(ui: &mut Ui, data: &J) {
    if data["thermal"].is_string() {
        ui.horizontal_wrapped(|ui| {
            if let Some(speed) = data["nsDay"].as_f64() {
                ui.strong(format!("{speed:.2} ns/day"));
            }
            let pct = |key: &str| {
                data[key]
                    .as_f64()
                    .map_or_else(|| "—".to_owned(), |v| format!("{v:.0}%"))
            };
            ui.label(format!("Worker CPU {}", pct("cpuPercent")));
            ui.label(format!("Mac GPU {}", pct("gpuPercent")));
            ui.label(format!("Thermal · {}", raw(&data["thermal"])));
        });
        muted(
            ui,
            "CPU is per core. GPU includes other apps. Meters refresh with progress.",
        );
    }
    ui.horizontal_wrapped(|ui| {
        ui.label(mode_name(&data["plan"]));
        if let Some(elapsed) = data["elapsedSeconds"].as_u64() {
            muted(ui, format!("{} elapsed", duration(elapsed)));
            let limit = data["pauseMinutes"].as_u64().unwrap_or(0) * 60;
            if limit > 0 {
                if elapsed >= limit {
                    ui.label("Pausing at next checkpoint");
                } else {
                    ui.label(format!("Pause timer · {}", duration(limit - elapsed)));
                }
            }
        }
        if let Some(eta) = data["etaSeconds"].as_u64() {
            muted(
                ui,
                format!("Est. {} left in batch without pauses", duration(eta)),
            );
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;

    #[test]
    fn requires_current_comparison_and_consent_for_acceleration() {
        let mut s = Study::default();
        s.form.compute = "OpenCL";
        s.approved = true;
        assert!(s.start_request().is_none());
        s.hardware = json!({"checksum":"a".repeat(64),"recommended":"OpenCL",
            "host":{"platforms":["CPU","OpenCL"]},
            "rows":[{"platform":"CPU","passed":true,"nsDay":10.},
                {"platform":"OpenCL","device":"Apple M5","passed":true,"nsDay":24.}]});
        let mut panel = Panel::new(440.);
        let mut jobs = Jobs::default();
        panel.click("Use Automatic", |ui| s.compute_ui(ui, &mut jobs));
        assert_eq!(s.form.compute, "Auto");
        assert!(s.start_request().is_none());
        panel.click("Authorize this batch on this Mac", |ui| {
            s.protocol(ui, &jobs)
        });
        let request = s.start_request().unwrap();
        assert_eq!(request["compute"], "Auto");
        assert_eq!(request["comparison"], s.hardware["checksum"]);
        panel.click("Apple GPU · OpenCL", |ui| s.protocol(ui, &jobs));
        assert_eq!(s.form.compute, "OpenCL");
        assert!(!s.approved);
        s.hardware["rows"][1]["passed"] = false.into();
        assert!(!available("OpenCL", &s.hardware));
        assert!(!available("Auto", &s.hardware));
        assert!(!available("Metal", &s.hardware));
        assert!(s.session.is_none());
    }

    #[test]
    fn new_batch_clicks_revoke_consent_and_preserve_protocol() {
        for width in [360., 720.] {
            let mut panel = Panel::new(width);
            let mut study = Study::default();
            let jobs = Jobs::default();
            let mut expected = study.batch_plan();
            assert_eq!(expected["threads"], 4);
            panel.click("Authorize this batch on this Mac", |ui| {
                study.protocol(ui, &jobs)
            });
            assert!(study.approved);
            panel.click(QUIET, |ui| study.protocol(ui, &jobs));
            assert!(!study.approved);
            expected["threads"] = 2.into();
            assert_eq!(study.batch_plan(), expected);
            for (button, minutes) in [
                ("5 min", 5),
                ("15 min", 15),
                ("30 min", 30),
                ("60 min", 60),
                ("Off", 0),
            ] {
                study.approved = true;
                panel.click(button, |ui| study.protocol(ui, &jobs));
                assert_eq!(study.pause_minutes, minutes);
                assert!(!study.approved);
                assert_eq!(study.batch_plan(), expected);
                for (name, r, clip) in &panel.labels {
                    assert!(
                        r.right() <= clip.right() + 1.,
                        "Clipped {name} at {width}: {r:?} {clip:?}"
                    );
                }
            }
            panel.click(STANDARD, |ui| study.protocol(ui, &jobs));
            assert_eq!(study.batch_plan()["threads"], 4);
            assert!(study.session.is_none());
        }
    }

    #[test]
    fn paused_study_keeps_legacy_mode_and_allows_timer_changes() {
        let mut panel = Panel::new(440.);
        let jobs = Jobs::default();
        let mut study = Study::default();
        let mut plan = study.batch_plan();
        plan.as_object_mut().unwrap().remove("threads");
        assert_eq!(mode_name(&plan), STANDARD);
        study.result = json!({"plan":plan,"step":500,"leg":1,"key":"test","pausedAfterMinutes":5});
        panel.click("Authorize remaining runs", |ui| study.summary_ui(ui, &jobs));
        assert!(study.resume_ok);
        panel.click("15 min", |ui| study.summary_ui(ui, &jobs));
        assert_eq!(study.pause_minutes, 15);
        assert!(!study.resume_ok);
        panel.label("View completed runs");
        panel.label("Resume batch");
        assert_eq!(study.result["plan"], plan);
        assert!(study.session.is_none());
    }

    #[test]
    fn progress_distinguishes_pause_time_from_remaining_work() {
        let mut panel = Panel::new(380.);
        let mut d =
            json!({"plan":{"threads":2},"elapsedSeconds":285,"pauseMinutes":5,"etaSeconds":4080});
        panel.show(|ui| progress(ui, &d));
        panel.label(QUIET);
        panel.label("Pause timer · 15 s");
        panel.label("Est. 1 h 8 min left in batch without pauses");
        d["elapsedSeconds"] = 301.into();
        panel.show(|ui| progress(ui, &d));
        panel.label("Pausing at next checkpoint");
    }
}
