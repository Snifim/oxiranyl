//! CPU mode is part of the study. The pause timer applies to one start or resume.
use super::*;

const QUIET: &str = "Quiet · 2 threads";
const STANDARD: &str = "Standard · 4 threads";

pub(super) fn mode_name(plan: &J) -> &'static str {
    match plan["threads"].as_u64() {
        Some(2) => QUIET,
        Some(4) | None => STANDARD,
        _ => "Unknown CPU mode",
    }
}

pub(super) fn mode(ui: &mut Ui, quiet: &mut bool, approved: &mut bool) {
    let previous = *quiet;
    ui.horizontal_wrapped(|ui| {
        ui.selectable_value(quiet, true, QUIET);
        ui.selectable_value(quiet, false, STANDARD);
    });
    if previous != *quiet {
        *approved = false;
    }
    muted(
        ui,
        "Quiet uses fewer CPU threads and can take longer. The mode stays with this batch.",
    );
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
            "Stop at any time and resume from the last saved checkpoint.",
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
                assert!(panel
                    .labels
                    .iter()
                    .all(|(_, r, clip)| r.right() <= clip.right() + 1.));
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
