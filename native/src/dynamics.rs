//! Docking samples, elastic modes and physical time use separate sources.
use crate::{
    appearance, egui,
    jobs::{pick, save, Jobs},
    list, mesh, num, render, small, vec3, Arc, Ui, J,
};
use glam::Vec3;
use serde_json::json;
mod hydrogen;
mod movie;
mod refine;
mod session;
pub(crate) mod solvent;
const SAVED_WATER: &str = include_str!("../../examples/tutorial/Water-350K.json");
use movie::Movie;

pub struct Motion {
    pub(crate) solvent: solvent::Study,
    pub(crate) refine: refine::Workspace,
    pub page: usize,
    pub movie: Option<Movie>,
    movie_page: usize,
    error: String,
    cutoff: f32,
    amplitude: f32,
    mode: usize,
    model: Option<String>,
    pub(crate) amber: bool,
    topology: Option<String>,
    positions: Option<String>,
    confirmed: bool,
    align: bool,
    ligand: String,
    seed: i32,
    temp: i32,
    intervals: i32,
    stride: i32,
}

impl Default for Motion {
    fn default() -> Self {
        Self {
            page: if crate::jobs::extended_reader() { 5 } else { 0 },
            refine: Default::default(),
            solvent: Default::default(),
            movie: None,
            movie_page: 2,
            error: String::new(),
            cutoff: 15.,
            amplitude: 2.,
            mode: 1,
            model: None,
            amber: true,
            topology: None,
            positions: None,
            confirmed: false,
            align: false,
            ligand: String::new(),
            seed: 17001,
            temp: 298,
            intervals: 100,
            stride: 5,
        }
    }
}

fn start(jobs: &mut Jobs, mut request: J) {
    request["action"] = json!("study_motion");
    jobs.submit(request);
}

impl Motion {
    pub(crate) fn example(&mut self, choice: crate::guide::Example, jobs: &mut Jobs) {
        self.confirmed=false;
        match choice {
            crate::guide::Example::Water => self.replay_water(jobs),
            crate::guide::Example::Helix => {
                self.page = 4;
                self.refine.begin("helix", None);
            }
            _ => {
                self.page = 3;
                self.amber = false;
            }
        }
    }
    pub fn replay_water(&mut self, jobs: &mut Jobs) {
        if jobs.busy() {
            return;
        }
        self.page = 2;
        self.confirmed = false;
        self.error.clear();
        start(jobs, json!({"mode":"reopen","text":SAVED_WATER}));
    }
    pub fn ready(&mut self, result: J, status: &str) {
        if result.is_null() {
            self.error = status.to_owned();
            return;
        }
        let Some(page)=result_page(&result["record"]) else {
            self.error="Unknown result type. Check the original motion record.".into();
            return;
        };
        self.error.clear();
        self.confirmed=false;
        self.movie_page=page;
        self.page=page;
        self.movie = Some(Movie::new(result));
    }
    fn open(&mut self, slot: usize) {
        let ext: &'static [&'static str] = match slot {
            0 | 1 => &["pdb"],
            2 => &["prmtop", "parm7"],
            3 => &["inpcrd", "rst7"],
            _ => &["json"],
        };
        pick(
            ext,
            [24, 24, 8, 1, 48][slot] * 1_000_000,
            move |app, response| {
                let m = &mut app.motion;
                m.confirmed = false;
                match response {
                    Err(e) => m.error = e,
                    Ok((_, s)) => {
                        m.error.clear();
                        match slot {
                            0 => m.model = Some(s),
                            2 => m.topology = Some(s),
                            3 => m.positions = Some(s),
                            _ => start(
                                &mut app.jobs,
                                json!({"mode":if slot==1{"import"}else{"reopen"},
                            "text":s,"align":m.align,"ligand":m.ligand}),
                            ),
                        }
                    }
                }
            },
        );
    }
    fn choices(&mut self, ui: &mut Ui) {
        if ui
            .checkbox(&mut self.align, "Align protein Cα to frame 1")
            .changed()
        {
            self.confirmed = false;
        }
        if appearance::entry(
            ui,
            ui.available_width(),
            egui::TextEdit::singleline(&mut self.ligand).char_limit(8),
            "Optional unique ligand code",
            false,
        )
        .changed()
        {
            self.confirmed = false;
        }
    }
    fn source(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        match self.page {
            0 => {
                ui.strong("Compare saved searches");
                ui.horizontal_wrapped(|ui|{
                    for (label,mode) in [("CP-17 · 8P0T","cp"),("Imatinib · 1IEP","abl")] {
                        if ui.button(label).clicked(){start(jobs,json!({"mode":mode}));}
                    }
                    let s=&jobs.custom;
                    let poses=list(&s["poses"]);
                    let leaders=poses.iter().filter(|p|p["rank"]==1).count();
                    if poses.len()>1 {
                        let key=s["archiveSHA256"].as_str().and_then(|s|s.get(..10)).unwrap_or("legacy");
                        ui.label(format!("{} · {} poses · {key}",s["review"]["formula"].as_str().unwrap_or("Open study"),poses.len()));
                    }
                    let all=ui.add_enabled(poses.len()>1,egui::Button::new("Current study · all"))
                        .on_disabled_hover_text("Open a docking result with at least two poses first.").clicked();
                    let top=leaders>1 && ui.button(format!("Current study · {leaders} leaders")).clicked();
                    if all || top {
                        let payload=json!({"model":s["model"],"poses":s["poses"],"bonds":s["bonds"],"outputSHA256":s["outputSHA256"]});
                        start(jobs,json!({"mode":"custom","study":payload,"leaders":top}));
                    }
                });
                small(ui,"Compare positions in the receptor frame. A consistent pose can still miss the reference.");
            }
            1 => {
                ui.strong("Elastic network");
                ui.horizontal_wrapped(|ui| {
                    if ui.selectable_label(self.model.is_none(), "1IEP").clicked() {
                        self.model = None;
                    }
                    if ui
                        .button(if self.model.is_some() {
                            "Replace PDB…"
                        } else {
                            "Single PDB…"
                        })
                        .clicked()
                    {
                        self.open(0);
                    }
                });
                ui.add(egui::Slider::new(&mut self.mode, 1..=6).text("Mode"));
                ui.add(egui::Slider::new(&mut self.cutoff, 8.0..=20.).text("Cutoff Å"));
                ui.add(egui::Slider::new(&mut self.amplitude, 0.1..=5.).text("Peak Å"));
                if ui
                    .button(if self.model.is_some() {
                        "Build PDB mode"
                    } else {
                        "Build 1IEP mode"
                    })
                    .clicked()
                {
                    let mut job = json!({"mode":"anm","cutoff":self.cutoff,"amplitude":self.amplitude,"index":self.mode});
                    if let Some(s) = &self.model {
                        job["text"] = json!(s);
                    }
                    start(jobs, job);
                }
                small(ui,"6–600 Cα nodes. Motion shows a spring eigenvector with an exaggerated amplitude.");
            }
            2 => {
                ui.strong("Multi-model PDB");
                small(ui,"Use whole, unwrapped coordinates in Å with fixed atom order and explicit elements. CONECT supplies bonds.");
                self.choices(ui);
                if ui.button("Open trajectory…").clicked() {
                    self.open(1);
                }
            }
            _ => self.simulate(ui, jobs),
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Reopen JSON…").clicked() {
                self.open(4);
            }
            if let Some(m) = self.movie.as_ref().filter(|_|self.page==self.movie_page) {
                ui.label(m.doc["record"]["title"].as_str().unwrap_or("Current result"));
                if ui.button("Save JSON").clicked() {
                    jobs.status = save("motion.json", &serde_json::to_vec(&m.doc).unwrap());
                }
                if ui.button("Trace CSV").clicked() {
                    jobs.status = save("trace.csv", m.csv().as_bytes());
                }
            }
        });
    }
    fn simulate(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        ui.strong(if self.amber{"AMBER files · OpenMM 8.6.1 · CPU"}else{"Synthetic water · OpenMM 8.6.1 · CPU"});
        if self.amber {
            small(ui,"Public or synthetic systems only. Verify matching atom order, parameters and explicit H. No periodic cells, velocities or covalent ligands.");
            ui.horizontal_wrapped(|ui| {
                if ui
                    .button(if self.topology.is_some() {
                        "Replace prmtop…"
                    } else {
                        "prmtop…"
                    })
                    .clicked()
                {
                    self.open(2);
                }
                if ui
                    .button(if self.positions.is_some() {
                        "Replace inpcrd…"
                    } else {
                        "inpcrd…"
                    })
                    .clicked()
                {
                    self.open(3);
                }
            });
            self.choices(ui);
        } else {
            small(ui, "Three synthetic TIP3P water molecules in vacuum.");
        }
        egui::Grid::new("md_settings")
            .num_columns(2)
            .show(ui, |ui| {
                for (label, value, range) in [
                    ("Temperature · K", &mut self.temp, 50..=400),
                    ("Intervals", &mut self.intervals, 1..=1200),
                    ("Steps per interval", &mut self.stride, 1..=1000),
                    ("Seed", &mut self.seed, 1..=2147483646),
                ] {
                    ui.label(label);
                    if ui.add(egui::DragValue::new(value).range(range)).changed() {
                        self.confirmed = false;
                    }
                    ui.end_row();
                }
            });
        let steps = self.intervals * self.stride;
        small(ui,&format!("Langevin · 1 fs · {:.3} ps total · vacuum. A short check cannot establish stability or affinity.",steps as f64/1000.));
        if !(10..=10000).contains(&steps) {
            ui.label("Choose 10–10,000 steps.");
        }
        ui.checkbox(&mut self.confirmed, "I reviewed this system and settings");
        let can = self.confirmed
            && (10..=10000).contains(&steps)
            && (!self.amber || (self.topology.is_some() && self.positions.is_some()));
        if ui
            .add_enabled(can, egui::Button::new("Run short simulation"))
            .clicked()
        {
            let mut j = json!({"mode":"md","confirmed":true,"source":"demo","steps":steps,"stride":self.stride,
                "seed":self.seed,"temperature":self.temp});
            if self.amber {
                j["source"] = json!("amber");
                j["topology"] = json!(self.topology);
                j["coordinates"] = json!(self.positions);
                j["align"] = json!(self.align);
                j["ligand"] = json!(self.ligand);
            }
            self.confirmed = false;
            start(jobs, j);
        }
    }
    fn inspector(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        egui::ScrollArea::vertical()
            .id_salt((
                "motion_options",
                self.movie.as_ref().is_some_and(|m| m.guided()),
            ))
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.set_max_width(ui.available_width());
                ui.spacing_mut().item_spacing.y = 7.;
                if !jobs.busy() && self.error.is_empty() {
                    if let Some(m) = self.movie.as_mut().filter(|m| m.guided()) {
                        m.hydrogen_panel(ui, &mut jobs.status);
                        return;
                    }
                }
                ui.add_enabled_ui(!jobs.busy(), |ui| self.source(ui, jobs));
                if jobs.busy() && jobs.action == "study_motion" {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label("Working locally…");
                        if ui.button("Cancel").clicked() {
                            jobs.cancel
                                .store(true, std::sync::atomic::Ordering::Relaxed);
                        }
                    });
                } else if !self.error.is_empty() {
                    ui.colored_label(ui.visuals().error_fg_color, &self.error);
                    if self.movie.is_some() {
                        small(ui, "Still showing the previous result.");
                    }
                }
                if let Some(m) = &mut self.movie {
                    ui.separator();
                    m.inspector(ui);
                }
            });
    }
    pub fn ui(
        &mut self,
        ui: &mut Ui,
        jobs: &mut Jobs,
        renderer: &Arc<render::Renderer>,
        layout: &mut crate::analysis_panel::Layout,
    ) {
        self.page = running_page(self.page, self.solvent.locked());
        let mut phase = match self.page {
            0..=2 => 2,
            3 | 4 => 0,
            _ => self.solvent.phase(),
        };
        let previous = self.page;
        if !self.solvent.locked() {
            ui.add_enabled_ui(!jobs.busy(), |ui| {
                use appearance::Pane;
                if let Some(next) = appearance::views(ui, "dynamics_phase","Dynamics",phase,&[
                    Pane::new(0,"Prepare","Review the system and protocol"),
                    Pane::new(1,"Runs","Browse saved batches and checkpoints"),
                    Pane::new(2,"Analyze","Inspect trajectories, contacts and diagnostics"),
                ]) {
                    phase = next;
                    if phase == 2 && !self.solvent.has_summary() {
                        self.page = 2;
                    } else {
                        self.page = 5;
                        self.solvent.enter(phase);
                    }
                }
                // Secondary tools share one picker, independent of the phase control.
                let options: &[(usize,&str)] = match phase {
                    0 => &[(5,"Solvent MD"),(4,"Refine complex"),(3,"Advanced AMBER")],
                    2 if self.solvent.has_summary() => &[(5,"Batch results"),(2,"Trajectories"),(0,"Fragments"),(1,"Elastic modes")],
                    2 => &[(2,"Trajectories"),(0,"Fragments"),(1,"Elastic modes")],
                    _ => &[],
                };
                if let Some(&(_,label)) = options.iter().find(|v| v.0==self.page) {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(if phase == 0 {"Setup"} else {"Analysis"});
                        let water=self.page==3 && !self.amber;
                        let title=if water {"Synthetic water"}else{label};
                        appearance::dropdown(ui, "dynamics_tool", 184., title, |ui| {
                            for &(page, title) in options {
                                if ui.selectable_label(self.page==page && !water,title).clicked() {
                                    if page != self.page || water {
                                        self.page=page;
                                        if page==3 { self.amber=true; self.confirmed=false; }
                                        if page==5 { self.solvent.enter(phase); }
                                    }
                                    ui.memory_mut(|m|m.close_popup());
                                }
                            }
                        });
                    });
                }
            });
        }
        if previous != self.page {
            if let Some(m) = &mut self.movie {
                m.close_guide();
            }
            self.confirmed = false;
        }
        if self.page == 5 && crate::jobs::extended_reader() {
            self.solvent.ui(ui, renderer, jobs, layout);
            return;
        }
        ui.horizontal_wrapped(|ui| {
            if self.page < 5 && (self.page == 4 || self.movie.is_some()) {
                if ui
                    .selectable_label(!layout.dynamics_hidden, "Inspector")
                    .on_hover_text("Show or hide dynamics controls")
                    .clicked()
                {
                    layout.dynamics_hidden = !layout.dynamics_hidden;
                }
            }
        });
        ui.add_space(8.);
        if !crate::jobs::extended_reader() {
            ui.label("Dynamics requires the packaged Apple Silicon app.");
            return;
        }
        if self.page == 5 {
            return;
        }
        if self.page == 4 {
            self.refine.ui(ui, renderer, jobs, layout);
            return;
        }
        if self.movie.is_some() && self.movie_page != self.page {
            let label=self.movie.as_ref().and_then(|m|m.doc["record"]["title"].as_str()).unwrap_or("Previous result");
            ui.horizontal_wrapped(|ui| {
                ui.label(format!("Previous result · {label}"));
                if ui
                    .add_enabled(!jobs.busy(), egui::Button::new("Return to result"))
                    .clicked()
                {
                    self.page = self.movie_page;
                    self.confirmed = false;
                }
            });
            // Only display the source picker in another method. In particular, discrete
            // pose ordinals and mode amplitudes must not acquire a simulation time axis.
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.add_enabled_ui(!jobs.busy(), |ui| self.source(ui, jobs));
                if !self.error.is_empty() {
                    ui.colored_label(ui.visuals().error_fg_color, &self.error);
                }
                if jobs.busy() && jobs.action == "study_motion" && ui.button("Cancel").clicked() {
                    jobs.cancel
                        .store(true, std::sync::atomic::Ordering::Relaxed);
                }
            });
            return;
        }
        if let Some(movie) = self.movie.as_mut() {
            movie.analysis(ui, layout);
        }
        layout.inspector(ui, self.movie.is_none(), |ui| self.inspector(ui, jobs));
        if let Some(m) = &mut self.movie {
            m.stage(ui, renderer);
        } else {
            let (symbol, headline, detail) = [
                (
                    "point.3.connected.trianglepath.dotted",
                    "Compare ligand fragments",
                    "Choose a saved ligand and a baseline pose in the inspector.",
                ),
                (
                    "waveform.path.ecg",
                    "Explore protein flexibility",
                    "Choose a structure and build a mode in the inspector.",
                ),
                (
                    "folder",
                    "Inspect a trajectory",
                    "Open an ordered set of models in the inspector.",
                ),
                (
                    "cube",
                    "Set up a simulation",
                    "Review the system and settings before starting a run.",
                ),
            ][self.page];
            ui.vertical_centered(|ui| {
                ui.add_space((ui.available_height() / 2. - 56.).max(4.));
                let (r, _) = ui.allocate_exact_size(egui::vec2(30., 30.), egui::Sense::hover());
                crate::shell::symbol(ui, symbol, r, appearance::colors(ui).secondary);
                ui.heading(headline);
                small(ui, detail);
            });
        }
    }
}

// A result's scientific meaning is independent of the open picker. Both
// recorded MD and imported coordinate series belong to trajectory analysis.
fn result_page(record:&J)->Option<usize>{
    match record["kind"].as_str()?{
        "poses"=>Some(0),
        "mode"=>Some(1),
        "md"|"trajectory"=>Some(2),
        _=>None
    }
}

fn running_page(page: usize, locked: bool) -> usize {
    if locked {
        5
    } else {
        page
    }
}

#[test]
fn active_run_controls_take_priority_over_fragments() {
    for requested in 0..=5 {
        assert_eq!(running_page(requested, true), 5);
        assert_eq!(running_page(requested, false), requested);
    }
}

#[test]
fn reopen_routes_by_kind_and_preserves_the_previous_movie_on_error() {
    let mut m=Motion::default();
    for (kind,page) in [("poses",0),("mode",1),("trajectory",2),("md",2)]{
        m.page=3;
        m.confirmed=true;
        let doc=json!({"record":{"kind":kind,"frames":[[[0,0,0]],[[1,0,0]]],"groups":{"All atoms":[0]},"atoms":[["C","C","A"]]}});
        m.ready(doc.clone(),"");
        assert_eq!((m.page,m.movie_page,m.confirmed),(page,page,false));
        m.movie.as_mut().unwrap().frame=1;
        m.ready(J::Null,"Failed");
        assert_eq!(m.movie.as_ref().unwrap().frame,1);
        m.ready(json!({"record":{"kind":"other"}}),"");
        assert_eq!(m.movie.as_ref().unwrap().doc,doc);
        assert!(!m.error.is_empty());
    }
}
#[test]
fn synthetic_setup_never_runs_or_reuses_consent(){
    let mut m=Motion::default();
    let mut jobs=Jobs::default();
    assert!(m.amber);
    m.confirmed=true;
    m.example(crate::guide::Example::WaterSetup,&mut jobs);
    assert!(!m.confirmed && !m.amber && !jobs.busy());
    assert_eq!(m.page,3);
}
