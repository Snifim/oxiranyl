//! Solvated studies have their own worker and on-disk checkpoints.
//! Existing geometry previews and vacuum results never become physical inputs.
use super::{session::Session, *};
use egui::RichText;
use std::time::Duration;
mod breakdown;
mod probe;
mod vectors;
use breakdown::Fit;
mod explore;
mod handoff;
mod links;
mod evidence;
mod replicates;
mod sampling;
use explore::*;
mod playback;
mod report;
mod inspector;
mod resources;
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
fn plan_name(p: &J) -> String {
    if p["model"] == "docking" {
        format!("{}    Run {} · pose {}",raw(&p["formula"]),p["run"],p["rank"])
    } else if p["model"] == "1IEP" {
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
    compute: &'static str,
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
    full_trajectory: bool,
    dt: i32,
    hmr: bool,
}
impl Default for Plan {
    fn default() -> Self {
        Self {
            compute: "CPU",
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
            full_trajectory: false,
            dt: 1,
            hmr: false,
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
        let mut p = json!({"model":model,"timestepFs":self.dt,"run":run,"rank":rank,"salt":self.salt,"temperatures":ts,
            "threads":if self.compute == "Quiet" {2} else {4},
            "seed":self.seed,"replicates":self.repeats,"steps":self.steps,"intervals":self.intervals,"equil":self.equil});
        if self.full_trajectory {p["fullTrajectory"]=true.into();}
        if self.dt == 4 && self.hmr { p["hmr"] = true.into(); }
        p
    }
    fn valid(&self) -> bool {
        (!self.dual || self.a != self.b) && self.steps % self.intervals == 0
            && (self.dt == 1 || self.dt == 2 || (self.dt == 4 && self.hmr))
    }
    fn change_step(&mut self, dt: i32) -> bool {
        let (e, s) = (self.equil*self.dt, self.steps*self.dt);
        if !matches!(dt,1|2|4) || e%dt != 0 || s%dt != 0 ||
            !(25..=1000000).contains(&(e/dt)) || !(20..=10000000).contains(&(s/dt)) ||
            (s/dt)%self.intervals != 0 { return false; }
        self.equil = e/dt;
        self.steps = s/dt;
        self.dt = dt;
        self.hmr = false;
        true
    }
    fn form(&mut self, ui: &mut Ui, custom: bool) {
        if !custom {
            heading(ui, "Bundled examples");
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

        }
        heading(ui, "Run design");
        ui.horizontal_wrapped(|ui| {
            if ui.button("Quick check").clicked() {
                self.equil = 1000 / self.dt;
                self.steps = 2000 / self.dt;
                self.intervals = 50;
            }
            if ui.button("100 ps").clicked() {
                self.equil = 50000 / self.dt;
                self.steps = 100000 / self.dt;
                self.intervals = 200;
            }
            if ui.button("1 ns").clicked() {
                self.equil = 100000 / self.dt;
                self.steps = 1000000 / self.dt;
                self.intervals = 500;
            }
        });
        heading(ui, "Integration step");
        ui.horizontal_wrapped(|ui| {
            for (step,name) in [(1,"1 fs · Reference"),(2,"2 fs"),(4,"4 fs · Experimental")] {
                let mut next = self.clone();
                let enabled = next.change_step(step);
                if ui.add_enabled(enabled, egui::SelectableLabel::new(self.dt==step, name))
                    .on_disabled_hover_text("Choose a duration preset to preserve sample times at this step.")
                    .clicked() && self.dt!=step { *self = next; }
            }
        });
        if self.dt == 4 {
            muted(ui,"3 Da solute hydrogens with mass transferred from bonded atoms. Kinetics may change.");
            ui.checkbox(&mut self.hmr,"Use experimental hydrogen mass repartitioning");
        }
        if self.dt > 1 {
            muted(ui,"Preserves duration and sample times. Pressure moves every 24 fs. Check stability against 1 fs.");
        }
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
        if (self.dual && self.a == self.b) || self.steps % self.intervals != 0 {
            ui.colored_label(
                ui.visuals().error_fg_color,
                "Use distinct temperatures and a step count divisible by intervals.",
            );
        }
    }
}
#[derive(Default)]
pub(crate) struct Study {
    pub(crate) resolve_project: bool,
    pub(crate) return_pose: Option<(usize, J, J)>,
    pub(crate) return_abl: Option<(usize, usize)>,
    form: Plan,
    transfer: Option<handoff::Transfer>,
    examples_open: bool,
    link: links::Link,
    session: Option<Session>,
    progress: J,
    result: J,
    catalog: J,
    note: String,
    export_notice: String,
    approved: bool,
    page: usize,
    selected: String,
    bit: u8,
    playback: Playback,
    explore: Explore,
    resume_ok: bool,
    pause_minutes: u32,
    hardware: J,
    benchmark_ok: bool,
    probed: bool,
    diagnostic: usize,
    sampling_field: usize,
    swapping: bool,
}
impl Study {
    fn send(&mut self, job: J) {
        if self.session.is_some() {
            return;
        }
        self.approved = false;
        self.resume_ok = false;
        self.benchmark_ok = false;
        self.playback.play = false;
        self.progress = J::Null;
        self.export_notice.clear();
        self.note = "Opening local worker…".to_owned();
        let mut session = Session::solvent();
        match session.submit(job) {
            Ok(()) => self.session = Some(session),
            Err(e) => {
                self.note = e;
                self.explore.cursor = None;
                self.playback.cancel_swap();
                self.swapping = false;
            }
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
            Ok(data) if data["package"].is_object() => {
                self.note = self.transfer.as_mut().ok_or_else(||"Send the pose again.".to_owned())
                    .and_then(|t|t.accept(data)).err().unwrap_or_default();
            }
            Ok(data) if data["trajectory"].is_object() => {
                self.note.clear();
                let receipt=&data["trajectory"];
                self.export_notice=format!("Saved {} frames in SolventMD · {}",receipt["frames"],raw(&receipt["file"]));
                #[cfg(target_os="macos")]
                if let Some(home)=std::env::var_os("HOME") {
                    let folder=std::path::PathBuf::from(home).join("Library/Application Support/Oxiranyl/SolventMD");
                    if let Ok(mut child)=std::process::Command::new("/usr/bin/open").arg(folder).spawn(){
                        std::thread::spawn(move||{let _=child.wait();});
                    }
                }
            }
            Ok(data) if data["studies"].is_array() => {
                self.catalog = data;
                self.note.clear();
                self.page = 1;
            }
            Ok(mut data) if data["compute"].is_object() => {
                self.hardware = data["compute"].take();
                self.note.clear();
                if !resources::available(self.form.compute, &self.hardware) {
                    self.form.compute = "CPU";
                }
            }
            Ok(mut data) if data["inspector"].is_object() => {
                if data["viewRevision"] == self.result["viewRevision"]
                    && raw(&data["inspector"]["key"]) == self.selected
                    && list(&data["inspector"]["rows"]).len() == list(&self.result["runs"]).len() {
                    self.result["inspector"] = data["inspector"].take();
                    self.note.clear();
                    self.page = 7;
                } else {
                    self.note = "Study or selection changed. Open the residue again.".into();
                }
            }
            Ok(data) if data["probe"].is_object() && data["runs"].is_null() => {
                self.accept_probe(data);
            }
            Ok(mut data) if data["motion"].is_object() && data["runs"].is_null() => {
                if data["viewRevision"] == self.result["viewRevision"]
                    && list(&data["motion"]["rows"]).len() == list(&self.result["runs"]).len()
                {
                    self.result["motion"] = data["motion"].take();
                    self.result["probe"] = J::Null;
                    self.playback.invalidate_probe();
                    self.note.clear();
                } else {
                    self.note = "Study changed. Reopen it before changing the reference.".into();
                }
            }
            Ok(mut data) => {
                let views = data["views"].take();
                let from = if self.swapping { &self.result } else { &data };
                let decoded =
                    if self.swapping && data["viewRevision"] != self.result["viewRevision"] {
                        Err("Reopen the study to refresh its saved samples.".to_owned())
                    } else {
                        Playback::new(from, &views)
                    };
                match decoded {
                    Ok(mut playback) => {
                        if self.swapping {
                            playback.cam = self.playback.cam.clone();
                            playback.other_cam = self.playback.other_cam.clone();
                            playback.separate = self.playback.separate;
                            playback.framing = self.playback.framing;
                            playback.overlay = self.playback.overlay;
                            playback.reference = self.playback.reference;
                            playback.trail = self.playback.trail;
                            playback.water = self.playback.water;
                            playback.full = self.playback.full;
                            playback.focus = self.playback.focus;
                            playback.rate = self.playback.rate;
                            if self
                                .explore
                                .cursor
                                .is_some_and(|i| !playback.sample.contains(&i))
                            {
                                self.explore.cursor = None;
                                self.note = "Exact snapshot unavailable.".into();
                                self.playback.cancel_swap();
                                self.session = None;
                                self.swapping = false;
                                return;
                            }
                            playback.frame =
                                self.playback.frame.min(playback.len().saturating_sub(1));
                        }

                        self.playback = playback;
                        self.note.clear();
                        if !self.swapping {
                            self.page = 2;
                            self.bit = 1;
                            self.explore = Explore::default();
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
                        if !self.swapping {
                            self.explore.sync(&data, &self.selected);
                            self.result = data;
                        }
                    }
                    Err(e) => {
                        self.note = e;
                        self.explore.cursor = None;
                        self.playback.cancel_swap();
                        self.swapping = false;
                    }
                }
            }
            Err(e) => {
                self.note = e;
                self.explore.cursor = None;
                self.playback.cancel_swap();
                self.swapping = false;
            }
        }
        self.progress = J::Null;
        self.session = None;
        self.swapping = false;
    }
    fn setup(&mut self, ui: &mut Ui, jobs: &Jobs, renderer:&Arc<render::Renderer>) {
        let old = self.form.clone();
        ui.heading("New solvent study");
        if self.transfer.is_none() {
            self.source_picker(ui);
            if !self.examples_open {
                if ui.button("Use a bundled example…").clicked() {
                    self.examples_open = true;
                    self.approved = false;
                }
                return;
            }
            ui.horizontal_wrapped(|ui| {
                ui.strong(self.input_label());
                if ui.button("Close example setup").clicked() {
                    self.examples_open=false;
                    self.approved=false;
                }
            });
            if !self.examples_open {return;}
        } else {
            ui.strong(self.input_label());
            muted(ui,"Public or synthetic inputs only · Original docking study unchanged");
        }
        ui.add_space(7.);
        if !self.prepare_ui(ui, jobs, renderer) { return; }
        if ui.available_width() < 735. {
            self.form.form(ui,self.transfer.is_some());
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
                self.form.form(ui,self.transfer.is_some());
            });
            if old != self.form {
                self.approved = false;
            }
            self.protocol(&mut c[1], jobs);
        });
    }
    fn input_label(&self) -> String {
        if let Some(t)=&self.transfer { t.source_summary() }
        else if self.form.helix { "Example · Synthetic helix control".into() }
        else { format!("Example · 1IEP imatinib · run {} · pose {}", self.form.run, self.form.rank) }
    }
    fn protocol(&mut self, r: &mut Ui, jobs: &Jobs) {
        r.group(|ui|{
                ui.set_width((ui.available_width()-2.).max(300.));
                heading(ui,"Batch preview");
                if ui.checkbox(&mut self.form.full_trajectory,"Save all atoms and periodic box vectors").changed() {
                    self.approved=false;
                }
                if self.form.full_trajectory {
                    let frames=(self.form.intervals+1)*self.form.repeats*if self.form.dual {2} else {1};
                    muted(ui,format!("{frames} samples  ·  {:.1} MB per 10,000 atoms plus checkpoints. Export as ZIP after a run.",frames as f64*0.12));
                }
                let p=self.batch_plan();
                let a=self.form.seed;
                let seeds=(a..a+self.form.repeats).map(|s|s.to_string()).collect::<Vec<_>>().join("   ·   ");
                for k in list(&p["temperatures"]){
                    ui.horizontal(|ui|{ui.strong(format!("{k} K"));muted(ui,format!("Seeds   {seeds}"));});
                }
                ui.label(format!("{} runs   ·   {:.3} ps sampled per run", total(&p),(self.form.steps*self.form.dt) as f64*0.001));
                muted(ui,format!("{} fs per step   ·   {} mM NaCl   ·   OpenMM",self.form.dt,self.form.salt));
                for (name,details) in [
                    ("1   Prepare and minimize","TIP3P water · Na⁺ / Cl⁻ · periodic PME · 1 nm cutoff".to_owned()),
                    ("2   Equilibrate",format!("{:.3} ps at fixed volume, then {:.3} ps at 1 bar. Each run starts from the same minimum.",(self.form.equil*self.form.dt) as f64*0.001,(self.form.equil*self.form.dt) as f64*0.001)),
                    ("3   Sample at 1 bar",format!("{} frames per run · Langevin dynamics · flexible solute",self.form.intervals+1))]{
                    heading(ui,name);muted(ui,details);
                }
                ui.separator();
                ui.label("Exploratory · inspect temperature, pressure and density before interpreting results.");
                if self.form.equil*self.form.dt<50000{muted(ui,"Short preparation. Use for workflow checks only.");}
                muted(ui,format!("{} integration steps across this batch. Longer studies can take hours or days on CPU.",total(&p)*(self.form.steps+2*self.form.equil) as usize));
                heading(ui,"Compute on this Mac");
                resources::mode(ui, &mut self.form.compute, &self.hardware, &mut self.approved);
                resources::timer(ui, &mut self.pause_minutes, &mut self.approved);
                let ready=self.transfer.as_ref().is_none_or(|t|t.can_start()) &&
                    resources::available(self.form.compute, &self.hardware);
                if !ready {
                    self.approved=false;
                    if self.transfer.as_ref().is_some_and(|t| !t.can_start()){
                        ui.label("Review chemistry and prepare this pose first.");
                    }else{ui.label("Select an available compute device.");}
                }
                ui.strong(self.input_label());
                ui.add_enabled_ui(ready, |ui|{ui.checkbox(&mut self.approved,"Authorize this batch on this Mac");});
                if ui.horizontal(|ui|ui.add_enabled(ready&&self.approved&&self.form.valid()&&!jobs.busy(),crate::primary_button(ui,"Start batch"))).inner.clicked(){
                    self.start_batch();
                }
            });
    }
    fn batch_plan(&self) -> J {
        let p=self.form.as_json();
        if let Some(t)=&self.transfer { t.plan(p) } else { p }
    }
    fn start_request(&self) -> Option<J> {
        if !self.approved || !self.form.valid() || !resources::available(self.form.compute, &self.hardware) {
            return None;
        }
        let mut job=json!({"op":"start","plan":self.batch_plan(),"confirmed":true,
                           "pauseMinutes":self.pause_minutes});
        if !matches!(self.form.compute, "Quiet" | "CPU") {
            job["compute"] = self.form.compute.into();
            job["comparison"] = self.hardware["checksum"].clone();
        }
        if let Some(t)=&self.transfer {
            if !t.can_start() {return None;}
            t.attach(&mut job);
        }
        Some(job)
    }
    fn start_batch(&mut self) {
        if let Some(job) = self.start_request() {
            self.send(job);
        }
    }
    fn history(&mut self, ui: &mut Ui) {
        ui.heading("Local studies");
        muted(ui,"Open a saved batch to view Summary and Evidence. No simulation will start.");
        let mut load = None;
        for i in self.filtered_catalog(ui) {
            let row=&self.catalog["studies"][i];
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
                        "{} / {} runs complete  ·  {:.3} ps per run  ·  {} steps × {} fs  ·  {}",
                        row["leg"],
                        total(p),
                        num(&p["steps"])*num(&p["timestepFs"])*0.001,
                        p["steps"], p["timestepFs"],
                        resources::mode_name(p)
                    ));
                    if let Some(hash)=raw(&row["source"]["archive"]).get(..10) {
                        muted(ui, format!("Archive {hash}  ·  Pose {}",raw(&row["source"]["pose"])));
                    }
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
        if d["benchmark"] == true {
            ui.heading("Mac compute comparison");
            ui.horizontal_wrapped(|ui| {
                ui.spinner();
                ui.label(raw(&d["phase"]));
                muted(ui, format!("Thermal pressure · {}",raw(&d["thermal"])));
            });
            if ui.button("Cancel comparison").clicked() {
                self.session = None;
                self.progress = J::Null;
            }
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
        if matches!(
            raw(&d["phase"]),
            "Building water box" | "Minimizing" | "Checking restart"
        ) {
            ui.horizontal_wrapped(|ui| {
                ui.spinner();
                muted(
                    ui,
                    "Preparing the system. Step progress starts with integration.",
                );
            });
        } else {
            ui.add(egui::ProgressBar::new(frac).show_percentage());
        }
        resources::progress(ui, d);
        if d["savedStep"].is_number() {
            let ps = num(&p["timestepFs"]) * 0.001;
            muted(ui,format!("{} fs step   ·   {:.3} ps into run   ·   {:.3} ps since last checkpoint",
                p["timestepFs"], num(&d["step"])*ps,
                (num(&d["step"])-num(&d["savedStep"])).max(0.)*ps));
        }
        if ui.button("Stop and keep checkpoint").clicked() {
            self.session = None;
            self.progress = J::Null;
            self.swapping = false;
            self.note = "Stopped. Open Local studies to resume the latest committed step.".into();
            return;
        }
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
        if d["metrics"].is_object() { readouts(ui, &d["metrics"]); }
        else { muted(ui, "Next readings at the scheduled sample."); }
        muted(
            ui,
            "Instantaneous readings. A temperature setting does not guarantee equilibration.",
        );
    }
    pub(crate) fn can_show_result(&self,compare:bool)->bool {
        self.available() && self.result.is_object() && (!compare||!list(&self.result["runs"]).is_empty())
    }
    pub(crate) fn show_result(&mut self,compare:bool) {
        if self.can_show_result(compare){
            let previous=self.page;
            self.page=if compare{4}else{9};
            self.changed_page(previous);
        }
    }
    fn navigation(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        let previous = self.page;
        if self.page == 0 || self.page == 6 {
            use appearance::{Pane,views};
            if let Some(next) = views(ui,"solvent_setup","Setup",self.page,&[
                Pane::new(0,"New batch","Configure a batch without starting it"),
                Pane::new(6,"Mac compute","Inspect available devices"),
            ]) {
                self.page=next;
                if next == 6 {
                    self.probed = true;
                    self.send(json!({"op":"devices"}));
                }
            }
        } else if self.page == 1 {
            if ui.button("Refresh local studies").clicked() {
                self.open_local();
            }
        } else if self.result.is_object() {
            self.analysis_actions(ui, jobs);
        }
        self.changed_page(previous);
    }
    fn analysis_actions(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        if self.result.is_object() {
            let runs = !list(&self.result["runs"]).is_empty();
            let mut pages = vec![(2,"Summary"), (9,"Evidence")];
            if runs {
                pages.extend([(10,"Sampling"),(3,"Contacts")]);
                if !self.selected.is_empty() { pages.push((7,"Inspector")); }
                pages.extend([(5,"Motion"),(8,"Atom analysis"),(4,"Compare in 3D")]);
            }
            let label = pages.iter().find(|v| v.0 == self.page).map_or("Choose view", |v| v.1);
            ui.label("Batch view");
            appearance::dropdown(ui,"batch_view",180.,label,|ui|{
                for (page,title) in pages {
                    if ui.selectable_label(self.page == page,title).clicked() {
                        match page {
                            7 => self.open_inspector(),
                            8 => self.open_probe(),
                            _ => self.page=page,
                        }
                        ui.memory_mut(|m|m.close_popup());
                    }
                }
            });
            if runs {
                if self.result["plan"]["fullTrajectory"]==true && ui.button("Export all atoms…")
                    .on_hover_text("Write a verified analysis ZIP in the local SolventMD folder. Includes committed partial runs.").clicked(){
                    self.send(json!({"op":"export_periodic","key":self.result["key"],"viewRevision":self.result["viewRevision"]}));
                }
                if ui.button("Export report…").clicked() {
                    jobs.status = match sampling::export(&self.result, &self.selected, self.bit) {
                        Ok(bytes) => save("solvent-report.json", &bytes),
                        Err(message) => message,
                    };
                }
            }
        }

    }
    pub(super) fn phase(&self) -> usize {
        if self.session.is_some() || self.page == 1 {
            1
        } else if matches!(self.page, 0 | 6) {
            0
        } else {
            2
        }
    }
    pub(super) fn enter(&mut self, phase: usize) {
        let previous = self.page;
        match phase {
            0 => self.page = 0,
            1 => {
                self.page = 1;
                self.open_local();
            }
            _ => self.page = 2,
        }
        self.changed_page(previous);
    }
    pub(super) fn has_summary(&self) -> bool {
        self.result.is_object()
    }
    pub(crate) fn locked(&self) -> bool {
        self.session.is_some()
    }
    fn changed_page(&mut self, previous: usize) {
        if self.page != previous {
            if previous==8 && self.page==4 { self.probe_3d(); }
            if previous==8 && self.page==5 { self.explore.motion_sample=self.explore.tools.sample; }
            if self.page == 5 && previous == 4 {
                self.explore.motion_sample = self.playback.sample[self.playback.frame];
            }
            self.playback.play = false;
            self.approved = false;
            self.resume_ok = false;
            self.benchmark_ok = false;
        }
    }
    pub fn ui(
        &mut self,
        ui: &mut Ui,
        renderer: &Arc<render::Renderer>,
        jobs: &mut Jobs,
        layout: &mut crate::analysis_panel::Layout,
    ) {
        if self.session.is_none() {
            ui.horizontal_wrapped(|ui| self.navigation(ui, jobs));
        }
        ui.separator();
        if !self.probed && self.page == 0 && self.session.is_none() && !self.result.is_object()
            && !std::env::args_os().any(|s| s == "--check-solvent" || s == "--check-design") {
            self.probed = true;
            self.send(json!({"op":"devices"}));
        }
        if self.session.is_some() {
            if !self.note.is_empty() {
                ui.label(&self.note);
            }
            self.running(ui);
            return;
        }
        if !self.export_notice.is_empty() {
            ui.horizontal_wrapped(|ui|{
                ui.label(&self.export_notice);
                if ui.small_button("Dismiss").clicked() {self.export_notice.clear();}
            });
        }
        if !self.note.is_empty() {
            ui.colored_label(ui.visuals().error_fg_color, &self.note);
        }
        if self.page == 4 {
            self.explore.sync(&self.result, &self.selected);
        }
        if self.page == 4 {
            if self.explore.cursor.is_some()
                && matches!(self.explore.graph, Graph::Fragments | Graph::Geometry | Graph::Breakdown | Graph::Atoms)
            {
                layout.expanded = true;
            }
            self.compare_ui(ui, renderer, layout);
            return;
        }
        egui::ScrollArea::vertical()
            .id_salt(("solvent", self.page))
            .show(ui, |ui| match self.page {
                0 => self.setup(ui, jobs, renderer),
                1 => self.history(ui),
                2 => self.summary_ui(ui, jobs),
                10 => sampling::show(ui,&self.result,&self.selected,self.bit,&mut self.sampling_field),
                5 => self.motion_ui(ui),
                6 => self.compute_ui(ui, jobs),
                7 => self.inspector_ui(ui),
                8 => self.probe_ui(ui),
                9 => {
                    if self.result["startingPose"]["archive"].is_string() && ui.button("Find starting pose in My Projects…").clicked() {
                        self.resolve_project = true;
                    }
                    evidence::show(ui, jobs, &self.result)
                },
                _ => self.contacts_ui(ui),
            });
    }
}

// Opt-in GUI verification. The worker uses an isolated directory for this flag.
impl Study {
    pub(crate) fn check(&mut self, step: usize, first: bool) -> bool {
        if std::env::args_os().any(|s|s=="--synthetic-dock-md") {
            return self.custom_check(step,first);
        }
        let gpu = std::env::args_os().any(|s|s=="--check-apple-gpu");
        if first {
            match step {
                0 if gpu => {
                    self.page=6;
                    self.send(json!({"op":"devices"}));
                }
                1 if gpu => {
                    assert!(resources::available("OpenCL", &self.hardware));
                    self.form=Plan{compute:"OpenCL",helix:true,equil:25,steps:50,intervals:5,repeats:1,..Default::default()};
                    self.approved=true;
                    self.start_batch();
                }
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
                    self.swapping = true;
                    self.page = 4;
                    self.explore.cursor = Some(4);
                    self.send(json!({"op":"views","key":self.result["key"],"viewRevision":self.result["viewRevision"],"left":1,"right":0,"focus":4}));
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
            if gpu {
                assert_eq!(self.result["info"]["platform"], "OpenCL");
                assert_eq!(self.result["plan"]["model"], "helix");
            } else {
                assert_eq!(self.result["names"]["A:318"], "MET");
            }
        }
        if step == 6 {
            assert_eq!(self.playback.ids, [1, 0]);
            if !gpu {
                assert!(self.result["runs"][0]["fragmentRmsd"]["Pyridine"].is_array());
            }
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
        self.page = (page + 2).min(5);
        if page == 10 {
            let anchor = 40.min(count(&self.result["plan"]["intervals"])-1);
            if first {
                self.explore.motion_sample = anchor+1;
                self.reference(Some(anchor));
                return false;
            }
            assert_eq!(self.result["motion"]["sample"], anchor);
            let last = list(&self.result["runs"]).len()-1;
            if self.playback.ids != [last,last.saturating_sub(1)] {
                self.playback.choice = [last,last.saturating_sub(1)];
                return false;
            }
        }
        if (11..=13).contains(&page) {
            if first && page==11 {
                self.view_motion();
            }
            self.page = 4;
            self.explore.fit = [Fit::Original,Fit::Centered,Fit::Fitted][page-11];
            if first || self.explore.cursor.is_some() {
                return false;
            }
            assert_eq!(self.playback.sample[self.playback.frame], self.explore.motion_sample);
            self.playback.check_overlay(&self.result,self.explore.fit);
        }
        if (15..=17).contains(&page) {
            if first && page==15 {
                self.explore.tools.sample=self.explore.motion_sample;
                self.open_probe();
                return false;
            }
            self.page=8;
            self.explore.tools.tab=page-15;
            assert!(probe::same(&self.result,&self.selected,&self.explore.triple));
        }
        if (18..=20).contains(&page) {
            if first && page==18 {
                self.explore.tools.tab=0;
                self.probe_3d();
            }
            self.page=4;
            if page==19 {
                self.explore.tools.show_h=false;
            }
            if page==20 {
                self.explore.tools.show_h=true;
                self.explore.tools.vectors=2;
            }
            if first || self.explore.cursor.is_some(){return false;}
            self.playback.check_probe(&self.result,&self.explore);
        }
        if page == 21 {
            self.page=8;
            self.explore.tools.tab=3;
            self.explore.tools.sample=self.explore.motion_sample;
            if self.result["names"]["A:12"].is_string(){
                assert_eq!(self.result["probe"]["residue"],"A:12");
                assert_eq!(list(&self.result["probe"]["rows"][self.playback.ids[0]]["frozen"][self.explore.tools.sample]).len(),4);
            }
        }
        if page == 14 {
            self.explore.show_fragments = true;
        }
        if page == 8 {
            if first && !self.selected.is_empty() {
                if self.result["names"]["A:12"].is_string() {self.selected = "A:12".into();}
                self.diagnostic = 3.min(list(&self.result["runs"]).len()-1);
                self.open_inspector();
                return false;
            }
            if !self.selected.is_empty() {
                assert_eq!(self.result["inspector"]["key"],self.selected);
                self.page=7;
            }
        }
        if page == 9 {
            self.playback.focus=None;
            self.playback.full=true;
            self.playback.reference=true;
            self.playback.overlay=true;
            self.playback.trail=true;
            self.playback.separate=true;
            self.playback.other_cam.zoom=1.3;
            self.playback.frame=self.playback.len()/2;
            self.page=4;
            self.explore.graph=Graph::Migration;
        }
        if page == 7 {
            self.page = 4;
            self.explore.graph = Graph::Geometry;
            self.explore.show_near = true;
            if let Some([i, _, j]) = track_ids(&self.result, &self.explore) {
                self.playback.focus_on(i, j);
            }
        }
        if page == 6 {
            self.page = 4;
            self.explore.graph = Graph::Environment;
        }
        if page == 4 {
            self.page = 4;
            self.explore.graph = Graph::Geometry;
        }
        if page == 5 {
            self.page = 4;
            self.explore.graph = Graph::Fragments;
        }
        if page == 1 {
            self.bit = 8;
        }
        true
    }
}

#[cfg(test)]
mod timestep_tests {
    use super::*;
    #[test]
    fn duration_conserved_and_hmr_explicit() {
        let mut p = Plan {steps:100000,equil:50000,intervals:200,..Default::default()};
        for dt in [2,4,1] {
            assert!(p.change_step(dt));
            assert_eq!((p.steps*dt,p.equil*dt,p.intervals),(100000,50000,200));
            assert_eq!(p.valid(),dt!=4);
            assert_eq!(p.as_json()["timestepFs"],dt);
            if dt==4 {p.hmr=true;assert!(p.valid());assert_eq!(p.as_json()["hmr"],true);}
            else {assert!(p.as_json()["hmr"].is_null());}
        }
        p.equil=27;
        assert!(!p.change_step(2));
        assert_eq!(p.equil,27);
    }
}

impl Study {
    pub(crate) fn project_evidence(&self, archive: &J, pose: usize) -> Result<J, &'static str> {
        if self.worker_active() {return Err("Wait for the batch to finish loading.");}
        if self.project_pose(archive)? != pose {return Err("Select the exact starting pose of the open batch.");}
        Ok(evidence::index(&self.result, archive))
    }

    pub(crate) fn project_archive(&self) -> J {
        self.result["startingPose"]["archive"].clone()
    }

    pub(crate) fn project_pose(&self, archive: &J) -> Result<usize, &'static str> {
        report::checked_pose(&self.result, archive).map(|(i, _)| i)
    }

    pub(crate) fn worker_active(&self) -> bool {
        self.session.is_some()
    }
}
