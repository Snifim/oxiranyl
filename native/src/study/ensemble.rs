//! Each receptor retains a frozen, separately reviewed job and independent study.
use super::*;

struct State {
    title: String,
    request: J,
    plan: J,
    result: J,
    status: String,
}
#[derive(Default)]
pub(crate) struct Ensemble {
    states: Vec<State>,
    active: Option<usize>,
    confirm: bool,
    stop: bool,
    pub(super) locked: bool,
    pub(super) note: String,
}
fn compatible(a: &J, b: &J) -> bool {
    [
        "ligandSHA256",
        "record",
        "ligandPDBQTSHA256",
        "vinaSHA256",
        "settings",
        "center",
        "size",
        "smiles",
        "charge",
        "topology",
    ]
    .iter()
    .all(|&k| !a[k].is_null() && a[k] == b[k])
}
impl Ensemble {
    pub(super) fn add(&mut self, title: String, mut payload: J, plan: &J) -> Result<(), String> {
        if self.states.len() >= 4
            || self.locked
            || payload["confirmed"] != true
            || payload["review"] != plan["review"]
            || !plan["review"].is_string()
            || !plan["receptorSHA256"].is_string()
        {
            return Err("Review each state separately. Up to four per ensemble.".into());
        }
        if self
            .states
            .iter()
            .any(|s| s.plan["receptorSHA256"] == plan["receptorSHA256"])
        {
            return Err("This prepared receptor is already in the ensemble.".into());
        }
        if self.states.iter().any(|s| !compatible(&s.plan, plan)) {
            return Err("Match the ligand, prepared atom map, Vina version, settings and box across states.".into());
        }
        payload["confirmed"] = false.into();
        self.states.push(State {
            title,
            request: payload,
            plan: plan.clone(),
            result: J::Null,
            status: "Reviewed".into(),
        });
        self.confirm = false;
        Ok(())
    }
    fn launch(&mut self, jobs: &mut Jobs, i: usize) {
        let s = &mut self.states[i];
        let mut job = s.request.take();
        job["confirmed"] = true.into();
        self.active = Some(i);
        s.status = "Running".into();
        jobs.submit(job);
    }
    pub(crate) fn finish(&mut self, jobs: &mut Jobs, data: J) {
        let i = self.active.take().unwrap();
        let s = &mut self.states[i];
        let valid = data["review"]["review"] == s.plan["review"];
        let passed = valid && !list(&data["poses"]).is_empty() && data["status"] != "Incomplete";
        s.status = if passed {
            format!("{} poses", list(&data["poses"]).len())
        } else if valid {
            "Incomplete".into()
        } else {
            "Failed".into()
        };
        if valid {
            s.result = data
        }
        if !passed || self.stop {
            self.note = format!("Stopped at state {}. {}", i + 1, jobs.status);
            for rest in &mut self.states[i + 1..] {
                rest.status = "Not run".into();
                rest.request = J::Null;
            }
        } else if i + 1 < self.states.len() {
            self.launch(jobs, i + 1)
        } else {
            self.note = "Finished. Open each state to inspect and save its separate study.".into();
        }
    }
    pub(crate) fn running(&self) -> bool {
        self.active.is_some()
    }
    pub(crate) fn cancel(&mut self) {
        if self.running() {
            self.stop = true;
        }
    }
}
impl App {
    pub(super) fn ensemble_ui(&mut self, ui: &mut Ui) {
        let e = &mut self.ensemble;
        if e.states.is_empty() && e.note.is_empty() {
            return;
        }
        let mut view = None;
        ui.group(|ui|{
            ui.strong(format!("Receptor ensemble   ·   {} / 4",e.states.len()));
            small(ui,"Same ligand, settings and box. Each state is docked separately. Scores across receptors do not measure selectivity.");
            for (i,s) in e.states.iter().enumerate(){
                ui.label(format!("{}   {}   ·   {}",i+1,s.title,s.status));
                if let Some(hash)=s.plan["receptorSHA256"].as_str(){small(ui,hash.get(..12).unwrap_or(hash));}
                if !s.result.is_null() {
                    ui.horizontal_wrapped(|ui|{
                        if ui.button("Open").clicked(){view=Some(i)}
                        if ui.button("Save…").clicked(){
                            self.jobs.status=jobs::save(&format!("state-{}.json",i+1),&serde_json::to_vec(&s.result).unwrap());
                        }
                        if let Some(score)=s.result["poses"][0]["score"].as_f64(){ui.label(format!("First pose   {score:.3} kcal/mol"));}
                    });
                }
            }
            if !e.note.is_empty(){ui.label(&e.note);}
            if !e.locked && e.states.len()>=2{
                ui.checkbox(&mut e.confirm,"I verified a common frame and authorize all queued searches");
                if ui.add_enabled(e.confirm,primary_button(ui,"Dock ensemble")).clicked(){
                    e.locked=true;e.confirm=false;e.note.clear();e.launch(&mut self.jobs,0);
                }
            }
            if !e.running() && ui.button("Clear ensemble").on_hover_text("Removes queued inputs and unsaved ensemble results.").double_clicked(){*e=Default::default();}
            small(ui,"Double-click Clear ensemble to discard the in-memory queue.");
        });
        if let Some(v) = view {
            let data = self.ensemble.states[v].result.clone();
            self.study_reply("study_restore", data);
        }
    }
}
#[test]
fn ensemble_preserves_review_and_rejects_incomparable_states() {
    let mut e = Ensemble::default();
    let mut p = json!({"review":"p","ligandSHA256":"l","record":0,"ligandPDBQTSHA256":"lp",
        "vinaSHA256":"v","settings":{},"center":[0,0,0],"size":12,"smiles":"CO","charge":0,"topology":{},"receptorSHA256":"a"});
    let request = json!({"confirmed":true,"review":"p"});
    assert!(e.add("a".into(), request.clone(), &p).is_ok());
    assert_eq!(e.states[0].request["confirmed"], false);
    assert!(e.add("a".into(), request.clone(), &p).is_err());
    p["receptorSHA256"] = "b".into();
    p["size"] = 13.into();
    assert!(e.add("b".into(), request.clone(), &p).is_err());
    p["size"] = 12.into();
    assert!(e.add("b".into(), request, &p).is_ok());
}
