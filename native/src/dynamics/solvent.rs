//! Solvated studies have their own worker and on-disk checkpoints.
//! Existing geometry previews and vacuum results never become physical inputs.
use super::{session::Session, *};
use egui::RichText;
use std::time::Duration;
mod playback;
mod report;
use playback::Playback;

fn raw(v: &J) -> &str {
    v.as_str().unwrap_or("")
}
fn count(v: &J) -> usize {
    v.as_u64().unwrap_or(0) as usize
}
fn total(p: &J) -> usize {
    list(&p["temperatures"]).len() * count(&p["replicates"])
}
fn label(row: &J) -> String {
    format!("{} K  ·  seed {}", row["temperature"], row["seed"])
}
fn scale(v: &J, k: &str) -> f64 {
    v[k].as_f64().unwrap_or_default()
}
fn plan_name(p: &J) -> String {
    if p["model"] == "1IEP" {
        format!("1IEP    Run {} · pose {}", p["run"], p["rank"])
    } else {
        "Helix + peptide".into()
    }
}
fn muted(ui: &mut Ui, s: impl Into<String>) {
    ui.label(
        RichText::new(s)
            .small()
            .color(appearance::colors(ui).secondary),
    );
}
fn heading(ui: &mut Ui, s: &str) {
    ui.add_space(5.);
    ui.strong(s);
    ui.add_space(3.);
}
fn metric(ui: &mut Ui, caption: &str, value: String) {
    ui.vertical(|ui| {
        muted(ui, caption);
        ui.label(RichText::new(value).size(16.).strong());
    });
}
fn readouts(ui: &mut Ui, m: &J) {
    if m["kelvin"].is_number() {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 22.;
            metric(ui, "Temperature", format!("{:.1} K", num(&m["kelvin"])));
            metric(ui, "Pressure", format!("{:.1} bar", num(&m["bar"])));
            metric(ui, "Density", format!("{:.3} g/mL", num(&m["density"])));
            metric(
                ui,
                "Potential",
                format!("{:.1} kJ/mol", num(&m["potential"])),
            );
        });
    }
}
#[derive(Clone, PartialEq)]
struct Plan {
    helix: bool,
    run: usize,
    rank: usize,
    dual: bool,
    a: i32,
    b: i32,
    salt: i32,
    seed: i32,
    repeats: i32,
    equil: i32,
    steps: i32,
    intervals: i32,
}
impl Default for Plan {
    fn default() -> Self {
        Self {
            helix: false,
            run: 1,
            rank: 1,
            dual: true,
            a: 298,
            b: 350,
            salt: 150,
            seed: 42,
            repeats: 2,
            equil: 1000,
            steps: 2000,
            intervals: 50,
        }
    }
}
impl Plan {
    fn as_json(&self) -> J {
        let (model, run, rank) = if self.helix {
            ("helix", 1, 1)
        } else {
            ("1IEP", self.run, self.rank)
        };
        let ts = if self.dual {
            vec![self.a, self.b]
        } else {
            vec![self.a]
        };
        json!({"model":model,"run":run,"rank":rank,"salt":self.salt,"temperatures":ts,
            "seed":self.seed,"replicates":self.repeats,"steps":self.steps,"intervals":self.intervals,"equil":self.equil})
    }
    fn valid(&self) -> bool {
        (!self.dual || self.a != self.b) && self.steps % self.intervals == 0
    }
    fn form(&mut self, ui: &mut Ui) {
        heading(ui, "Starting structure");
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.helix, false, "Imatinib · ABL");
            ui.selectable_value(&mut self.helix, true, "Helix control");
        });
        if !self.helix {
            ui.horizontal_wrapped(|ui| {
                ui.label("Run");
                ui.add(egui::DragValue::new(&mut self.run).range(1..=6));
                ui.label("Pose");
                let max = [4, 4, 4, 5, 4, 5][self.run - 1];
                self.rank = self.rank.min(max);
                ui.add(egui::DragValue::new(&mut self.rank).range(1..=max));
            });
            muted(ui,"Saved 1IEP chain A · ff14SB · HIE · charged termini · STI +1 · GAFF2 with estimated terms.");
        } else {
            muted(ui, "Synthetic 24-residue helix and GCG peptide · ff14SB.")
        }
        heading(ui, "Run design");
        ui.horizontal_wrapped(|ui| {
            if ui.button("Quick check").clicked() {
                self.equil = 1000;
                self.steps = 2000;
                self.intervals = 50;
            }
            if ui.button("100 ps").clicked() {
                self.equil = 50000;
                self.steps = 100000;
                self.intervals = 200;
            }
            if ui.button("1 ns").clicked() {
                self.equil = 100000;
                self.steps = 1000000;
                self.intervals = 500;
            }
        });
        ui.checkbox(&mut self.dual, "Pair two temperatures by seed");
        egui::Grid::new("protocol")
            .num_columns(2)
            .spacing([16., 7.])
            .show(ui, |ui| {
                for (s, v, range) in [
                    ("Temperature A · K", &mut self.a, 275..=375),
                    ("Temperature B · K", &mut self.b, 275..=375),
                    ("Replicates per temperature", &mut self.repeats, 1..=4),
                    ("First seed", &mut self.seed, 1..=100000000),
                    ("NaCl · mM", &mut self.salt, 0..=300),
                    ("Steps per NVT / NPT stage", &mut self.equil, 25..=1000000),
                    ("Sampling steps", &mut self.steps, 20..=10000000),
                    ("Sampling intervals", &mut self.intervals, 2..=500),
                ] {
                    if !self.dual && s.starts_with("Temperature B") {
                        continue;
                    }
                    ui.label(s);
                    ui.add_sized([96., 26.], egui::DragValue::new(v).range(range));
                    ui.end_row();
                }
            });
        if !self.valid() {
            ui.colored_label(
                ui.visuals().error_fg_color,
                "Use distinct temperatures and a step count divisible by intervals.",
            );
        }
    }
}
#[derive(Default)]
pub(crate) struct Study {
    form: Plan,
    session: Option<Session>,
    progress: J,
    result: J,
    catalog: J,
    note: String,
    approved: bool,
    page: usize,
    selected: String,
    bit: u8,
    playback: Playback,
    resume_ok: bool,
    diagnostic: usize,
    swapping: bool,
}
impl Study {
    fn send(&mut self, job: J) {
        if self.session.is_some() {
            return;
        }
        self.approved = false;
        self.resume_ok = false;
        self.playback.play = false;
        self.progress = J::Null;
        self.note = "Opening local worker…".to_owned();
        let mut session = Session::solvent();
        match session.submit(job) {
            Ok(()) => self.session = Some(session),
            Err(e) => self.note = e,
        }
    }
    pub(crate) fn poll(&mut self, ctx: &egui::Context) {
        let Some(w) = self.session.as_mut() else {
            return;
        };
        ctx.request_repaint_after(Duration::from_millis(80));
        let Some(reply) = w.poll("") else { return };
        match reply {
            Ok(mut data) if data["preview"].is_object() => {
                self.note.clear();
                self.progress = data["preview"].take();
                return;
            }
            Ok(data) if data["studies"].is_array() => {
                self.catalog = data;
                self.note.clear();
                self.page = 1;
            }
            Ok(mut data) => {
                let views = data["views"].take();
                match Playback::new(&data, &views) {
                    Ok(mut playback) => {
                        if self.swapping {
                            playback.cam = self.playback.cam.clone();
                            playback.water = self.playback.water;
                            playback.full = self.playback.full;
                            playback.frame =
                                self.playback.frame.min(playback.len().saturating_sub(1));
                        }
                        self.playback = playback;
                        self.note.clear();
                        if !self.swapping {
                            self.page = 2;
                            self.bit = 1;
                            self.diagnostic = 0;
                            self.selected = if data["names"]["A:318"].is_string() {
                                "A:318".into()
                            } else {
                                list(&data["residues"])
                                    .first()
                                    .map(raw)
                                    .unwrap_or("")
                                    .to_owned()
                            };
                        }
                        self.result = data;
                    }
                    Err(e) => self.note = e,
                }
            }
            Err(e) => self.note = e,
        }
        self.progress = J::Null;
        self.session = None;
        self.swapping = false;
    }
    fn setup(&mut self, ui: &mut Ui, jobs: &Jobs) {
        let old = self.form.clone();
        ui.heading("Solvent MD");
        muted(
            ui,
            "Start from a saved pose. Your open refinement stays separate.",
        );
        ui.add_space(9.);
        if ui.available_width() < 735. {
            self.form.form(ui);
            if old != self.form {
                self.approved = false;
            }
            ui.separator();
            self.protocol(ui, jobs);
            return;
        }
        ui.columns(2, |c| {
            c[0].group(|ui| {
                ui.set_width((ui.available_width() - 2.).max(300.));
                self.form.form(ui);
            });
            if old != self.form {
                self.approved = false;
            }
            self.protocol(&mut c[1], jobs);
        });
    }
    fn protocol(&mut self, r: &mut Ui, jobs: &Jobs) {
        r.group(|ui|{
                ui.set_width((ui.available_width()-2.).max(300.));
                let p=self.form.as_json();
                heading(ui,"Protocol");
                ui.label(format!("{} runs   ·   {:.3} ps sampled per run", total(&p),self.form.steps as f64*0.001));
                muted(ui,format!("Seeds {}–{} · 1 fs per step",self.form.seed,self.form.seed+self.form.repeats-1));
                for (name,details) in [
                    ("1   Prepare and minimize","TIP3P water · Na⁺ / Cl⁻ · periodic PME · 1 nm cutoff".to_owned()),
                    ("2   Equilibrate",format!("{:.3} ps at fixed volume, then {:.3} ps at 1 bar. Each run starts from the same minimum.",self.form.equil as f64*0.001,self.form.equil as f64*0.001)),
                    ("3   Sample at 1 bar",format!("{} frames per run · Langevin dynamics · flexible solute",self.form.intervals+1))]{
                    heading(ui,name);muted(ui,details);
                }
                ui.separator();
                ui.label("Exploratory · inspect temperature, pressure and density before interpreting results.");
                if self.form.equil<50000{muted(ui,"Short preparation. Use for workflow checks only.");}
                muted(ui,format!("{} integration steps across this batch. Longer studies can take hours or days on CPU.",total(&p)*(self.form.steps+2*self.form.equil) as usize));
                muted(ui,"Checkpoints save locally. Stop at any time and resume from the last completed checkpoint.");
                ui.checkbox(&mut self.approved,"Authorize this batch on this Mac");
                if ui.horizontal(|ui|ui.add_enabled(self.approved&&self.form.valid()&&!jobs.busy(),crate::primary_button(ui,"Start batch"))).inner.clicked(){
                    self.send(json!({"op":"start","plan":p,"confirmed":true}));
                }
            });
    }
    fn history(&mut self, ui: &mut Ui) {
        ui.heading("Local studies");
        muted(ui,"Saved automatically in Application Support → Oxiranyl → SolventMD. Reopening does not run dynamics.");
        if list(&self.catalog["studies"]).is_empty() {
            ui.label("No saved batches yet.");
        }
        let mut load = None;
        for row in list(&self.catalog["studies"]) {
            ui.group(|ui| {
                if row["damaged"] == true {
                    ui.label("Unreadable local study · retained for recovery");
                    return;
                }
                let p = &row["plan"];
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Open").clicked() {
                        load = Some(row["key"].clone())
                    }
                    ui.strong(plan_name(p));
                    ui.label(format!(
                        "{} / {} runs complete  ·  {} steps",
                        row["leg"],
                        total(p),
                        p["steps"]
                    ));
                    muted(ui, raw(&row["key"]));
                });
            });
        }
        if let Some(k) = load {
            self.send(json!({"op":"load","key":k}));
        }
    }
    fn running(&mut self, ui: &mut Ui) {
        let d = &self.progress;
        if !d.is_object() {
            ui.spinner();
            return;
        }
        let p = &d["plan"];
        let runs = total(p);
        let job = count(&d["leg"]);
        let length = 2 * count(&p["equil"]) + count(&p["steps"]);
        let frac = (job * length + count(&d["step"])) as f32 / (runs * length).max(1) as f32;
        ui.heading(format!(
            "{}   ·   run {} of {}",
            raw(&d["phase"]),
            (job + 1).min(runs),
            runs
        ));
        ui.add(egui::ProgressBar::new(frac).show_percentage());
        let replica = count(&p["replicates"]).max(1);
        let idx = job.min(runs.saturating_sub(1));
        ui.label(format!(
            "Target {} K   ·   seed {}   ·   step {} / {}",
            p["temperatures"][idx / replica],
            count(&p["seed"]) + idx % replica,
            d["step"],
            length
        ));
        let i = &d["info"];
        if i.is_object() {
            ui.label(format!(
                "{} particles   ·   {} waters   ·   {} Na⁺   ·   {} Cl⁻",
                i["particles"], i["water"], i["sodium"], i["chloride"]
            ));
        }
        ui.add_space(10.);
        readouts(ui, &d["metrics"]);
        muted(
            ui,
            "Instantaneous readings. A temperature setting does not guarantee equilibration.",
        );
        if ui.button("Stop and keep checkpoint").clicked() {
            self.session = None;
            self.progress = J::Null;
            self.swapping = false;
            self.note = "Stopped. Open Local studies to resume the latest committed step.".into();
        }
    }
    pub fn ui(
        &mut self,
        ui: &mut Ui,
        renderer: &Arc<render::Renderer>,
        jobs: &mut Jobs,
        layout: &mut crate::analysis_panel::Layout,
    ) {
        if self.session.is_some() {
            if !self.note.is_empty() {
                ui.label(&self.note);
            }
            self.running(ui);
            return;
        }
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.page, 0, "New batch");
            if ui
                .selectable_label(self.page == 1, "Local studies")
                .clicked()
            {
                self.send(json!({"op":"catalog"}));
            }
            if self.result.is_object() {
                ui.selectable_value(&mut self.page, 2, "Summary");
                if !list(&self.result["runs"]).is_empty() {
                    ui.selectable_value(&mut self.page, 3, "Contacts");
                    ui.selectable_value(&mut self.page, 4, "Compare in 3D");
                    if ui.button("Export report…").clicked() {
                        if let Ok(bytes) = serde_json::to_vec_pretty(&self.result) {
                            jobs.status = save("solvent-report.json", &bytes);
                        }
                    }
                }
            }
        });
        if !self.note.is_empty() {
            ui.colored_label(ui.visuals().error_fg_color, &self.note);
        }
        ui.add_space(10.);
        if self.page == 4 {
            self.compare_ui(ui, renderer, layout);
            return;
        }
        egui::ScrollArea::vertical()
            .id_salt(("solvent", self.page))
            .show(ui, |ui| match self.page {
                0 => self.setup(ui, jobs),
                1 => self.history(ui),
                2 => self.summary_ui(ui, jobs),
                _ => self.contacts_ui(ui),
            });
    }
}

// Opt-in GUI verification. The worker uses an isolated directory for this flag.
impl Study {
    pub(crate) fn check(&mut self, step: usize, first: bool) -> bool {
        if first {
            match step {
                1 => {
                    let p = Plan {
                        equil: 25,
                        steps: 50,
                        intervals: 5,
                        repeats: 1,
                        ..Default::default()
                    };
                    self.send(json!({"op":"start","confirmed":true,"plan":p.as_json()}));
                }
                3 => {
                    self.page = 3;
                    self.bit = 8;
                }
                4 => {
                    self.page = 4;
                    self.playback.frame = 2;
                    self.playback.water = true;
                }
                5 => {
                    self.send(json!({"op":"catalog"}));
                }
                6 => {
                    self.send(json!({"op":"load","key":self.result["key"],"left":1,"right":0}));
                }
                _ => (),
            }
        }
        if self.session.is_some() {
            return step == 1 && self.progress["info"].is_object();
        }
        assert!(self.note.is_empty(), "{}", self.note);
        if step >= 2 {
            assert_eq!(list(&self.result["runs"]).len(), 2);
            assert_eq!(self.result["summary"][1]["pairs"], 1);
            assert_eq!(self.playback.len(), 6);
            assert_eq!(self.result["names"]["A:318"], "MET");
        }
        if step == 5 {
            assert!(!list(&self.catalog["studies"]).is_empty())
        }
        true
    }
}
#[test]
fn solvent_plan_requires_paired_temperatures_and_regular_samples() {
    let mut p = Plan::default();
    assert!(p.valid());
    assert_eq!(total(&p.as_json()), 4);
    p.b = p.a;
    assert!(!p.valid());
    p.dual = false;
    assert!(p.valid());
    p.steps += 1;
    assert!(!p.valid());
}

// The design harness may only reopen an existing isolated display fixture.
impl Study {
    pub(crate) fn capture_state(&self) -> Vec<u8> {
        serde_json::to_vec(&(&self.result, self.playback.points().collect::<Vec<_>>())).unwrap()
    }
    pub(crate) fn display_check(&mut self, page: usize, first: bool) -> bool {
        if first && page == 0 {
            self.send(json!({"op":"catalog"}));
            return false;
        }
        if self.session.is_some() {
            return false;
        }
        assert!(self.note.is_empty(), "{}", self.note);
        if !self.result.is_object() {
            let studies = list(&self.catalog["studies"]);
            assert_eq!(
                studies.len(),
                1,
                "Provide exactly one saved display fixture"
            );
            self.send(json!({"op":"load","key":studies[0]["key"]}));
            return false;
        }
        self.page = page + 2;
        true
    }
}
