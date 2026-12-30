// Explicit app-only render regression. No system screenshot or docking job.
use super::{egui, navigation, orientations::Scope, App};
mod design;
#[derive(Default)]
pub struct Capture {
    pose_edit: bool,
    projects: bool,
    capture_request: Option<std::time::Instant>,
    capture_started: Option<std::time::Instant>,
    design: bool,
    appearance_snapshot:Option<Vec<u8>>,
    #[cfg(target_os = "macos")]
    pub(super) files: bool,
    worksheet: bool,
    typing: bool,
    pub(super) contacts: bool,
    motion: bool,
    grab: Option<(egui::Pos2,f32)>,
    interface:bool,
    phase_start:Option<f64>,
    repeatability: bool,
    layers: bool,
    dashboard: bool,
    cp17: bool,
    header: bool,
    layout: bool,
    update: bool,
    workspace: bool,
    study: bool,
    release: bool,
    properties: bool,
    step: usize,
    frames: usize,
    pending: bool,
}
impl Capture {
    pub fn pointer_input(&self,ctx:&egui::Context,input:&mut egui::RawInput){
        if self.step==1 && self.motion {
            if let Some((start,scale))=self.grab{
                input.focused=true;
                let pos=if self.frames==0{start}else{start+egui::vec2(0.7,0.3)*scale};
                input.events.push(egui::Event::PointerMoved(pos));
                if self.frames==0 || self.frames==2 {
                    input.events.push(egui::Event::PointerButton{pos,button:egui::PointerButton::Primary,
                    pressed:self.frames==0,modifiers:egui::Modifiers::NONE});
                }
            }
        }
        if self.typing {
            // One text event per two frames, without using the system keyboard.
            input.focused = true;
            input.events.retain(|e| matches!(e, egui::Event::Screenshot { .. }));
            if self.step > 0 && self.frames >= 2 && self.frames % 2 == 0 {
                if let Some(c) = TYPING[self.step - 1].2.chars().nth(self.frames / 2 - 1) {
                    input.events.push(egui::Event::Text(c.to_string()));
                }
            }
            return;
        }
        if self.motion && self.step==1 && self.frames==1 && !self.pending &&
            std::env::args_os().any(|s|s=="--check-water") {
            input.focused=true;
            input.events.push(egui::Event::Key{key:egui::Key::ArrowRight, physical_key:None,
                pressed:true,repeat:false,modifiers:egui::Modifiers::NONE});
            input.events.push(egui::Event::Key{key:egui::Key::ArrowRight, physical_key:None,
                pressed:false,repeat:false,modifiers:egui::Modifiers::NONE});
        }
        if !self.interface{return;}
        // Feed egui raw pointer moves. Do not move the physical cursor or
        // force the visibility flags that the regression needs to verify.
        let screen = ctx.screen_rect();
        let elapsed = self.phase_start.map_or(0., |start| ctx.input(|i| i.time) - start);
        let x = match self.step {
            6 | 10 => screen.right() - super::shell::RIGHT,
            12 => 4.,
            13 if elapsed > 0.36 => screen.right() - 90.,
            13 => screen.right() - 4.,
            _ => screen.center().x,
        };
        input.focused = true;
        // Keep the pointer off atom markers for the camera comparisons.
        let y = if matches!(self.step, 6 | 10 | 13) { 320. } else { 130. };
        input.events.push(egui::Event::PointerMoved(egui::pos2(x, y)));
        if self.step == 13 && self.frames == 2 {
            input.events.push(egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(0., -118.),
                modifiers: Default::default(),
            });
        }
    }
    pub fn from_args() -> Option<Self> {
        let files = cfg!(target_os = "macos") && std::env::args_os().any(|s| s == "--check-085");
        let contacts=std::env::args_os().any(|s|s=="--check-090"||s=="--check-091"||s=="--check-092"||s=="--check-093"||s=="--check-viewer");
        let motion = std::env::args_os().any(|s|s=="--check-solvent"||s=="--check-refinement"||s=="--check-complex"||s=="--check-abl" || s=="--check-motion" || s=="--check-water");
        let typing = std::env::args_os().any(|s| s == "--check-086");
        let worksheet=std::env::args_os().any(|s|s=="--check-084"||s=="--check-bbb"||s=="--check-026"||s=="--check-workspace-101");
        let interface=std::env::args_os().any(|s|s=="--check-083");
        let properties = std::env::args_os().any(|s| s == "--check-properties");
        let workspace = properties || std::env::args_os().any(|s| s == "--check-workspace");
        let release = std::env::args_os().any(|s| s == "--check-041");
        let study = std::env::args_os().any(|s| s == "--check-050");
        let header = std::env::args_os().any(|s| s == "--check-061");
        let cp17 = std::env::args_os().any(|s| s == "--check-062");
        let dashboard = std::env::args_os().any(|s|s=="--check-070");
        let layers = std::env::args_os().any(|s| s == "--check-071");
        let repeatability=std::env::args_os().any(|s|s=="--check-080");
        let layout = layers || dashboard || cp17 || header || std::env::args_os().any(|s| s == "--check-052");
        let update = std::env::args_os().any(|s| s == "--check-060");
        let design = std::env::args_os().any(|s| s == "--check-design");
        let projects=std::env::args_os().any(|s|s=="--check-projects" || s=="--check-091-data" || s=="--check-bbb-lab");
        let pose_edit = std::env::args_os().any(|s|s=="--check-pose-edit-102"
            || (cfg!(target_os="macos") && s=="--check-rigid-111"));
        (pose_edit || projects || design || motion || contacts || typing || files || worksheet || update || interface
            || repeatability
            || layout
            || study
            || release
            || workspace
            || std::env::args_os().any(|s| s == "--check-thermal"))
        .then_some(Self {
            #[cfg(target_os = "macos")]
            files,
            pose_edit,projects,design,motion,contacts,typing, worksheet,interface,repeatability,
            layers,
            dashboard,
            cp17,
            header,
            update,
            layout,
            release,
            study,
            workspace,
            properties,
            ..Self::default()
        })
    }
}
impl App {
    // This opt-in check reads only the built-in synthetic archive and its
    // matching ligand. Exercise the ordinary worker, frame zero and return.
    fn check_edit_cycle(&mut self,ctx:&egui::Context) {
        ctx.request_repaint();
        let c=self.capture.as_mut().unwrap();
        let elapsed=c.capture_started.get_or_insert_with(std::time::Instant::now).elapsed();
        assert!(elapsed.as_secs()<45,"Timed out at edit check {}",c.step);
        if self.jobs.busy() {return;}
        let step=c.step;
        c.step+=1;
        #[cfg(target_os="macos")]
        if std::env::args_os().any(|s|s=="--check-rigid-111") {
            if self.synthetic_preparation_check(step) {
                println!("synthetic peptide prepared and accepted without docking");
                self.capture=None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            return;
        }
        match step {
            0=>{
                self.tab=0;
                self.system=4;
                self.load("03-ligand.mol".into(),include_str!("../../examples/tutorial/03-ligand.mol").into());
                self.jobs.submit(serde_json::json!({"action":"study_restore",
                    "saved":include_str!("../../examples/tutorial/04-saved-study.json")}));
            }
            1=>{
                assert_eq!(self.study.page,4,"{}",self.jobs.status);
                self.check_tutorial_edit();
                assert!(self.jobs.busy());
            }
            2=>{
                assert!(self.study.preview.active(),"{}",self.jobs.status);
                let p=&self.study.preview.preview;
                assert_eq!(p["formula"],"CH5N");
                assert_eq!(p["binding"]["atom"],1);
                assert_eq!(p["binding"]["record"],0);
                assert_eq!(p["blockSHA256"].as_str().unwrap().len(),64);
                self.study.preview.play_from_pose();
            }
            3=>{
                assert!(self.pocket.key.ends_with("/variant/1/N/0"),"{}",self.pocket.key);
                self.study.preview.clear();
                self.v.revision+=1;
            }
            _=>{
                assert!(!self.pocket.key.contains("/variant/"));
                assert!(self.pocket.key.starts_with("custom/"));
                assert_eq!(self.jobs.custom["poses"][0]["atoms"][1][0],"OA");
                println!("{} · synthetic edit, contact identity and parent restored",self.adapter);
                self.capture=None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }

    pub fn render_check(&mut self, ctx: &egui::Context) {
        if self.capture.as_ref().is_some_and(|c|c.pose_edit) {return self.check_edit_cycle(ctx);}
        if self.capture.as_ref().is_some_and(|s| s.projects) {
            use std::io::Write;
            let lab=std::env::args_os().any(|s|s=="--check-bbb-lab");
            let research=std::env::args_os().any(|s|s=="--check-091-data");
            let t=self.capture.as_mut().unwrap();
            let elapsed=t.capture_started.get_or_insert_with(std::time::Instant::now).elapsed();
            assert!(elapsed.as_secs()<45,"Timed out checking app screen {}",t.step);
            ctx.request_repaint();
            if lab {
                if t.frames==0 {
                    ctx.set_theme(if t.step%2==1 {egui::Theme::Light} else {egui::Theme::Dark});
                    if t.step>=8 {self.dashboard.evidence.page=8+(t.step-8)/2;}
                    else if t.step<4 {self.dashboard.evidence.capture_lab(t.step);}
                    else if t.step<6 {self.dashboard.evidence.page=7;}
                    else {self.projects.sample_page(0);self.projects.sample_page(8);}
                    self.tab=if t.step<6 || t.step>=8 {6} else {9};
                    self.dashboard.inventory=true;
                    self.dashboard.panel=true;
                }
            } else if research {
                let (step,frame)=(t.step,t.frames);
                if frame==0 {
                    ctx.set_theme(if step==1 || step==4 {egui::Theme::Light} else {egui::Theme::Dark});
                    match step {
                        14|15=>self.capture_chain_selection(step==15),
                        13=>{
                            self.tab=6;
                            self.dashboard.check_trio(&mut self.jobs,true);
                        }
                        0|1|8|9|10|11|12=>{
                            self.dashboard.evidence.page = step.saturating_sub(7);
                            self.tab=6;
                            self.dashboard.inventory=true;
                            self.dashboard.panel=true;
                        }
                        2|3|6|7=>{
                            self.tab=0; self.system=2; self.pose=0; self.trial=0;
                            self.pocket.active=false;
                            self.v.style=if step==2 || step==6 {4} else {0};
                            if step>=6 { self.pocket.recenter(); self.v.reset(); }
                            self.v.overlay=false;
                            self.v.wire_overlay=step==3 || step==7;
                            self.v.camera.surface=0.3;
                        }
                        4 => {
                            self.tab = 5;
                            self.load(
                                "Benzoic-acid.mol".into(),
                                include_str!("../../chemflow/web/Benzoic-acid.mol").into(),
                            );
                            self.bbb_parts[3] = true;
                            self.predict_bbb();
                            self.bbb_section=3;
                        }
                        _=>{}
                    }
                }
                if (step==2 || step==3) && frame>=3 {
                    let m=&self.d.abl["results"];
                    let mol=super::Molecule::from(m, &m["runs"][0]["poses"][0]["xyz"]);
                    let p=&mol.xyz;
                    let normal=(p[2]-p[1]).cross(p[3]-p[2]).normalize();
                    self.v.camera.rot=glam::Quat::from_rotation_arc(normal,glam::Vec3::Z);
                    self.v.camera.zoom=2.3;
                    self.pocket.center=Some((p[1]+p[4])*0.5);
                }
                if matches!(step,14|15) && frame>=1 {
                    if self.jobs.busy() {return}
                    assert_eq!(self.jobs.custom["chains"],if step==14 {2} else {1});
                    if step==15 {
                        assert_eq!(self.jobs.custom["receptorScope"]["selection"]["roles"]["P"],"exclude");
                    }
                }
                if step==13 && frame>=1 && !self.dashboard.check_trio(&mut self.jobs,false) {return}
                if (step==4 || step==5) && frame>=1 {
                    if self.jobs.busy() {return}
                    assert_eq!(self.bbb["research091"]["status"],"Exploratory","{:?}",self.bbb_error);
                    assert_eq!(self.bbb["logD74"]["status"],"Exploratory");
                    self.bbb_section=3;
                }
            } else if t.frames==0 {
                self.projects.sample_page(t.step);
                self.tab=9;
            }
            let t=self.capture.as_mut().unwrap();
            t.frames+=1;
            if t.frames < 14 {return;}
            // A GPU callback can arrive after the frame that requested it.
            // Retry dropped captures by elapsed time and discard stale replies.
            let Some(image)=ctx.input(|i|i.events.iter().find_map(|e|match e {
                egui::Event::Screenshot{image,user_data,..}
                    if user_data.data.as_ref()?.downcast_ref::<usize>()==Some(&t.step)=>Some(image.clone()),
                _=>None
            })) else {
                if t.capture_request.is_none_or(|at|at.elapsed().as_millis()>=500) {
                    t.capture_request=Some(std::time::Instant::now());
                    ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::new(t.step)));
                }
                return;
            };
            let bytes=super::picture::encode(&image,ctx.screen_rect(),ctx.pixels_per_point()).unwrap();
            let name=format!("project-{}.png",t.step);
            std::fs::File::create_new(&name).unwrap().write_all(&bytes).unwrap();
            println!("{} · {name}",self.adapter);
            t.capture_started=None;t.capture_request=None;t.frames=0;t.step+=1;
            if t.step==if lab {12} else if research {16} else {8} {
                #[cfg(target_os="macos")]
                if !lab && !research { self.verify_workspace_transitions(); }
                self.capture=None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            return;
        }
        if self.capture.as_ref().is_some_and(|s| s.design) {return self.design_check(ctx);}
        #[cfg(target_os = "macos")]
        if self.capture.as_ref().is_some_and(|s| s.files) {
            self.file_panel_check(ctx);
            return;
        }
        if self.capture.as_ref().is_some_and(|s| s.motion) {
            if std::env::args_os().any(|s|s=="--check-solvent"||s=="--check-refinement"||s=="--check-complex"||s=="--check-abl"){
                self.refinement_check(ctx);
                return;
            }
            self.motion_check(ctx);
            return;
        }
        if self.capture.as_ref().is_some_and(|s| s.contacts) {
            self.contacts_check(ctx);
            return;
        }
        if self.capture.as_ref().is_some_and(|s| s.typing) {
            self.typing_check(ctx);
            return;
        }
        if self.capture.as_ref().is_some_and(|s|s.worksheet){
            if std::env::args_os().any(|s|s=="--check-026"||s=="--check-workspace-101"){return self.integrity_check(ctx);}
            self.worksheet_check(ctx);
            return;
        }
        if self.capture.as_ref().is_some_and(|s|s.interface){
            self.interface_check(ctx);
            return;
        }
        if self
            .capture
            .as_ref()
            .is_some_and(|c| c.workspace && c.frames == 0)
        {
            let properties = self.capture.as_ref().unwrap().properties;
            self.tab = if properties { 2 } else { 1 };
            ctx.set_theme(egui::Theme::Light);
            let sample = include_str!("../../examples/synthetic.mol").replacen("Synthetic", "", 1);
            self.load("Untitled.mol".into(), sample);
            assert!(self.file_error.is_none() && self.records[0].xyz.len() == 2);
            if properties {
                self.jobs.file("properties", &self.file, &self.source);
            }
        }
        if self
            .capture
            .as_ref()
            .is_some_and(|c| c.release && c.frames == 0 && c.step == 0)
        {
            self.tab = 1;
            ctx.set_theme(egui::Theme::Dark);
            self.request_file(
                "Blank.mol".into(),
                include_str!("../../examples/synthetic-v3000.mol").into(),
                0,
            );
            self.capture.as_mut().unwrap().frames = 1;
        }
        if self
            .capture
            .as_ref()
            .is_some_and(|s| s.study && s.step == 0 && s.frames == 0)
        {
            self.tab = 0;
            self.system = 4;
            ctx.set_theme(egui::Theme::Dark);
        }
        let Some(state) = &mut self.capture else {
            return;
        };
        if state.repeatability && state.frames==0 && state.step==0 {
            // Explicit render harness. Reopen a synthetic archive through the standard reader.
            let saved=include_str!("../../examples/tutorial/07-repeated-study.json");
            self.system=4;
            self.tab=0;
            self.inspector=true;
            ctx.set_theme(egui::Theme::Dark);
            self.jobs.submit(serde_json::json!({"action":"study_restore","saved":saved}));
            state.frames=1;
        }
        if state.update && state.frames == 0 && state.step == 0 {
            self.tab = 0;
            self.system = 0;
            ctx.set_theme(egui::Theme::Dark);
        }
        if state.layout && state.step == 0 && state.frames == 0 {
            self.tab = if state.dashboard {6} else {0};
            self.system = if state.dashboard || state.layers {2} else if state.header || state.cp17 { 0 } else { 3 };
            self.pocket.active = !state.layers && !state.dashboard && !state.header && !state.cp17;
            if state.layers {
                self.v.layers_open = true;
                self.v.style = 3;
                self.v.camera.surface = 0.37;
                self.v.camera.ribbons = 0.72;
            }
            self.cp_check = state.cp17;
            self.v.overlay = state.cp17;
            ctx.set_theme(egui::Theme::Dark);
        }
        if state.pending {
            let frame = ctx.input(|i| {
                i.events.iter().find_map(|e| match e {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            });
            if let Some(frame) = frame {
                use std::io::Write;
                let name = if state.repeatability {
                    ["search-results","search-dashboard","search-box"][state.step]
                } else if state.layers {
                    ["combined", "surface", "returned", "cut", "cut-open", "slab", "slab-open",
                     "transparent", "transparent-open", "compact"][state.step]
                } else if state.dashboard {
                    ["dashboard","opaque","clear","both","slice","contacts","light","thermal","external"][state.step]
                } else if state.cp17 {
                    ["cp17-match", "cp17-second", "cp17-third"][state.step]
                } else if state.header {
                    ["title", "empty-dark", "empty-light", "compact-title", "tutorial-result"][state.step]
                } else if state.update {
                    [
                        "picker",
                        "editing",
                        "minimized",
                        "variant",
                        "prediction",
                        "reference",
                    ][state.step]
                } else if state.layout {
                    [
                        "visible",
                        "hidden",
                        "ligand",
                        "restored",
                        "sheet",
                        "compact-sheet",
                        "compact-pocket",
                        "compact-assays",
                    ][state.step]
                } else if state.study {
                    ["start", "stereo", "results", "cloud", "assays"][state.step]
                } else if state.release {
                    ["v3000", "pocket", "sar", "bbb", "8p0t"][state.step]
                } else if state.properties {
                    ["properties-light", "properties-dark"][state.step]
                } else if state.workspace {
                    ["workspace-light", "workspace-dark"][state.step]
                } else {
                    ["thermal-all", "thermal-leaders", "thermal-sticks"][state.step]
                };
                let path = format!("{name}.ppm");
                let mut out = std::fs::File::create_new(path).expect("Use a fresh output folder");
                writeln!(out, "P6\n{} {}\n255", frame.width(), frame.height()).unwrap();
                let pixels: Vec<u8> = frame
                    .pixels
                    .iter()
                    .flat_map(|c| [c.r(), c.g(), c.b()])
                    .collect();
                out.write_all(&pixels).unwrap();
                println!("{} · {} · {}", self.adapter, name, self.v.status);
                state.step += 1;
                state.pending = false;
                state.frames = 0;
                if state.repeatability {
                    match state.step{
                        1=>{
                            use std::io::Write;
                            let mut out=std::fs::File::create_new("roundtrip.json").expect("Use a fresh output folder");
                            out.write_all(&serde_json::to_vec(&self.jobs.custom).unwrap()).unwrap();
                            self.tab=6;self.dashboard.open_current();ctx.set_theme(egui::Theme::Light);
                        }
                        2=>{
                            self.tab=0;
                            self.study.page=2;
                            self.study.box_visible=true;
                            self.jobs.custom=self.jobs.custom["model"].clone();
                            self.jobs.custom["action"]=serde_json::json!("structure");
                            self.v.full=true;
                            ctx.set_theme(egui::Theme::Dark);
                        }
                        _=>{self.capture=None;ctx.send_viewport_cmd(egui::ViewportCommand::Close);return;}
                    }
                }else if state.layers {
                    let camera = &mut self.v.camera;
                    if state.step <= 3 {
                        assert_eq!((camera.surface, camera.ribbons), (0.37, 0.72));
                    }
                    match state.step {
                        1 => self.v.style = 0,
                        2 => self.v.style = 3,
                        3 => { camera.section = 1; camera.surface = 1.; self.v.style = 0; }
                        4 => camera.fill_cut = false,
                        5 => { camera.section = 2; camera.fill_cut = true; }
                        6 => camera.fill_cut = false,
                        7 => { camera.surface = 0.; camera.fill_cut = true; }
                        8 => camera.fill_cut = false,
                        9 => {
                            self.v.style = 3;
                            camera.surface = 0.65;
                            camera.fill_cut = true;
                            camera.clip = -1.5;
                            ctx.set_theme(egui::Theme::Light);
                            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(980., 660.)));
                        }
                        _ => { self.capture = None; ctx.send_viewport_cmd(egui::ViewportCommand::Close); return; }
                    }
                } else if state.dashboard {
                    match state.step {
                        1 => { self.tab=0; self.v.style=0; }
                        2 => self.v.camera.surface=0.,
                        3 => {self.v.style=3; self.v.camera.surface=0.25; self.v.overlay=true;}
                        4 => {self.v.camera.section=2; self.v.camera.surface=0.84;}
                        5 => {
                            self.v.camera.section=1; self.v.camera.surface=0.35;
                            self.pocket.active=true;self.pocket.details=true;
                        }
                        6 => {
                            ctx.set_theme(egui::Theme::Light);self.tab=6;
                            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(980.,660.)));
                        }
                        7 => {
                            self.tab=0;self.heatmap=true;self.pocket.active=false;
                            self.v.camera.surface=0.25;self.v.camera.section=0;
                        }
                        8 => {
                            self.tab=6;
                            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(1370.,900.)));
                            self.dashboard.try_example(&mut self.jobs);
                        }
                        _ => { self.capture=None;ctx.send_viewport_cmd(egui::ViewportCommand::Close);return; }
                    }
                } else if state.cp17 {
                    if state.step == 3 {
                        self.capture = None;
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                        return;
                    }
                    self.pose = state.step;
                    if state.step == 2 { ctx.set_theme(egui::Theme::Light); }
                } else if state.header {
                    match state.step {
                        1 => self.tab = 3,
                        2 => ctx.set_theme(egui::Theme::Light),
                        3 => {
                            self.tab = 0;
                            ctx.set_zoom_factor(1.2);
                            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(815., 550.)));
                        }
                        4 => {
                            ctx.set_zoom_factor(1.);
                            self.system = 4;
                            self.jobs.submit(serde_json::json!({"action":"study_restore","saved":include_str!("../../examples/tutorial/04-saved-study.json")}));
                        }
                        _ => {
                            self.capture = None;
                            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                            return;
                        }
                    }
                } else if state.update {
                    match state.step {
                        1 => {
                            self.tab=1;
                            self.request_file("Synthetic.mol".into(),include_str!("../../examples/synthetic.mol").into(),0);
                            ctx.request_repaint();return;
                        }
                        2 => self.jobs.submit(serde_json::json!({"action":"study_edit","ligand":self.source,"suffix":".mol","atom":1,"element":"N"})),
                        3 => {
                            assert!(self.editor.active());
                            let block=self.editor.preview["block"].as_str().unwrap().to_owned();
                            self.request_file("Variant.mol".into(),block,0);
                            ctx.request_repaint();return;
                        }
                        4 => {
                            self.tab=5;
                            ctx.set_theme(egui::Theme::Light);
                            assert!(!self.editor.active() && self.bbb.is_null());
                            self.predict_bbb();
                            ctx.request_repaint();return;
                        }
                        5 => {
                            self.tab=0;self.system=4;
                            self.jobs.submit(serde_json::json!({"action":"study_restore","saved":include_str!("../../examples/tutorial/04-saved-study.json")}));
                        }
                        _=>{self.capture=None;ctx.send_viewport_cmd(egui::ViewportCommand::Close);return}
                    }
                } else if state.layout {
                    match state.step {
                        1 => {
                            self.pocket.toggle_residues(&mut self.v.style);
                        }
                        2 => {
                            self.pocket.toggle_residues(&mut self.v.style);
                            self.v.style = 2;
                            self.v.reset();
                        }
                        3 => {
                            assert!(self.pocket.toggle_residues(&mut self.v.style));
                            self.v.reset();
                        }
                        4 => self.tab = 3,
                        5 => {
                            ctx.set_theme(egui::Theme::Light);
                            ctx.set_zoom_factor(1.2);
                            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(
                                815., 550.,
                            )));
                        }
                        6 => {
                            ctx.set_zoom_factor(1.0);
                            self.tab = 0;
                            self.system = 2;
                            self.v.reset();
                        }
                        7 => self.tab = 4,
                        _ => {
                            self.capture = None;
                            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                            return;
                        }
                    }
                } else if state.study && state.step < 5 {
                    match state.step {
                        1 => {
                            self.tab = 1;
                            let sample=include_str!("../../examples/synthetic-v3000.mol")
                                .replace("COUNTS 2 1","COUNTS 5 4")
                                .replace("2 O 1.4 0 0 0","2 F 1 0 0 0\nM  V30 3 Cl 0 1 0 0\nM  V30 4 Br -1 0 0 0\nM  V30 5 I 0 -1 0 0")
                                .replace("1 1 1 2","1 1 1 2 CFG=1\nM  V30 2 1 1 3\nM  V30 3 1 1 4\nM  V30 4 1 1 5");
                            self.capture.as_mut().unwrap().frames = 1;
                            self.request_file("Synthetic.mol".into(), sample, 0);
                            ctx.request_repaint();
                            return;
                        }
                        2 => {
                            self.tab = 0;
                            // This flag only replays an explicitly supplied test result.
                            let text = std::fs::read_to_string("synthetic-study.json")
                                .expect("Supply synthetic study JSON in the test directory");
                            // Match the in-app Save JSON path, including numeric round-tripping.
                            let parsed: serde_json::Value = serde_json::from_str(&text).unwrap();
                            let saved = serde_json::to_string_pretty(&parsed).unwrap();
                            self.jobs.submit(
                                serde_json::json!({"action":"study_restore","saved":saved}),
                            );
                        }
                        3 => self.study.cloud = true,
                        _ => self.tab = 4,
                    }
                } else if state.release && state.step < 5 {
                    self.tab = [1, 0, 4, 5, 0][state.step];
                    self.system = if state.step == 4 { 3 } else { 2 };
                    self.pocket.active = self.tab == 0;
                    self.v.reset();
                    ctx.set_theme(if state.step == 3 {
                        egui::Theme::Light
                    } else {
                        egui::Theme::Dark
                    });
                    if state.step == 2 {
                        ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(
                            980., 660.,
                        )));
                    }
                } else if state.workspace && state.step == 1 {
                    ctx.set_theme(egui::Theme::Dark);
                } else if state.study || state.release || state.workspace || state.step == 3 {
                    self.capture = None;
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    return;
                }
            }
        }
        if state.repeatability{
            if self.jobs.busy() || self.v.loading{ctx.request_repaint();return;}
            if state.step<2{
                assert!(self.jobs.custom["analysis"].is_object(),"{}",self.jobs.status);
            }
        }else if state.update {
            if self.jobs.busy() || (self.tab == 0 && self.v.loading) {
                ctx.request_repaint();
                return;
            }
            match state.step {
                1 => {
                    assert_eq!(self.records[0].symbols, ["C", "O"]);
                    self.selected = Some(1);
                    self.editor.select("O");
                }
                2 => assert!(self.editor.active(), "{}", self.jobs.status),
                3 => assert_eq!(self.records[0].symbols, ["C", "N"]),
                4 => assert_eq!(
                    self.bbb["values"]["formula"], "CH5N",
                    "{}",
                    self.jobs.status
                ),
                5 if self.reference.is_none() => {
                    self.reference = super::study::Reference::capture(&self.jobs.custom, 0);
                    assert!(self.reference.is_some());
                    self.v.overlay = true;
                    self.pose = 1;
                }
                _ => (),
            }
        } else if state.layout {
            if state.dashboard && state.step==8 {
                if self.jobs.busy() {ctx.request_repaint();return;}
                assert!(self.dashboard.checked_synthetic_panel(),"{}",self.jobs.status);
            }
            if state.header && state.step == 4 {
                if self.jobs.busy() { ctx.request_repaint(); return; }
                assert_eq!(self.jobs.custom["action"], "dock", "{}", self.jobs.status);
            }
            if self.tab == 0 && self.v.style != 2 && (self.v.loading || self.v.status.is_empty()) {
                ctx.request_repaint();
                return;
            }
        } else if state.study {
            if self.jobs.busy() {
                ctx.request_repaint();
                return;
            }
            if state.step == 1 {
                assert_eq!(self.records[0].xyz.len(), 5);
                if state.frames == 1 {
                    self.jobs.submit(serde_json::json!({"action":"study_conformer","ligand":self.source,"record":0,"suffix":".mol"}));
                    state.frames = 2;
                    ctx.request_repaint();
                    return;
                }
                assert!(self.document.has_3d(), "{}", self.jobs.status);
            }
            if matches!(state.step, 2 | 3) {
                assert_eq!(self.jobs.custom["action"], "dock", "{}", self.jobs.status);
                if self.v.loading || self.v.status.is_empty() {
                    ctx.request_repaint();
                    return;
                }
            }
        } else if state.release {
            if self.jobs.busy() {
                ctx.request_repaint();
                return;
            }
            assert_eq!(self.file, "Blank.mol", "{:?}", self.file_error);
            assert_eq!(self.records[0].xyz.len(), 2);
            if self.tab == 0 && (self.v.loading || self.v.status.is_empty()) {
                ctx.request_repaint();
                return;
            }
        } else if !state.workspace {
            self.system = 2;
            self.heatmap = true;
            self.density = state.step != 2;
            self.scope = if state.step == 1 {
                Scope::Leaders
            } else {
                Scope::All
            };
            self.pose = usize::from(state.step == 1);
        }
        if state.properties && self.jobs.busy() {
            state.frames = 1;
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
            return;
        }
        if state.properties {
            assert_eq!(self.jobs.props["records"][0]["values"]["formula"], "CH4O");
        }
        if !state.pending
            && (state.update
                || state.repeatability
                || state.layout
                || state.study
                || state.release
                || state.workspace
                || (!self.v.loading && !self.v.status.is_empty()))
        {
            state.frames += 1;
            if state.frames >= 8 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                state.pending = true;
            }
        }
        ctx.request_repaint();
    }
}

impl App {
    fn interface_check(&mut self,ctx:&egui::Context){
        use std::io::Write;
        let names=["tutorial","recovered","rotated","hidden","shown","labels-off","labels-on",
                   "cloud-off","cloud-max","cloud-focus","light","compact","peek","inspect","retracted","commands","present"];
        let state=self.capture.as_mut().unwrap();
        let step=state.step;
        ctx.request_repaint();
        if step==0 && state.frames==0 {
            ctx.set_theme(egui::Theme::Dark);
            self.system=4;
            let saved=include_str!("../../examples/tutorial/07-repeated-study.json");
            self.jobs.submit(serde_json::json!({"action":"study_restore","saved":saved}));
            state.frames=1;
            return;
        }
        if self.jobs.busy() || self.v.loading {return;}
        let moved=super::render::Camera{zoom:1.21,rot:glam::Quat::from_rotation_y(0.45),
            pan:egui::vec2(23.,-18.),section:1,clip:1.4,surface:0.32,ribbons:0.72,..Default::default()};
        if step==1 {
            assert_eq!(self.pose,3);
            assert!(!self.study.approved && !self.jobs.confirmed);
            assert_eq!(self.jobs.custom["action"],"dock");
        }
        if (1..=6).contains(&step){assert_eq!(self.v.camera,moved);}
        if (12..=14).contains(&step){
            let now=ctx.input(|i|i.time);
            let elapsed=now-*state.phase_start.get_or_insert(now);
            if elapsed<0.72 {return;}
            assert_eq!((self.shell.left_open(),self.shell.right_open()),(step==12,step==13));
        }
        if !state.pending{
            state.frames+=1;
            if state.frames>=12 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                state.pending=true;
            }
            return;
        }
        let Some(image)=ctx.input(|i|i.events.iter().find_map(|e|match e{
            egui::Event::Screenshot{image,..}=>Some(image.clone()),_=>None
        }))else{return};
        let name=names[step];
        if step == 2 {
            // Sample both fixed panel backgrounds away from content.
            let px = |points: f32| (points * ctx.pixels_per_point()).round() as usize;
            let p=super::appearance::palette(true);
            for (x, expected) in [(px(5.),p.sidebar),(image.width() - px(5.),p.inspector)] {
                for y in [px(200.), image.height()/2, image.height()-px(66.)] {
                    assert_eq!(image[(x, y)].r(), expected.r());
                }
            }
        }
        if step == 6 || step == 10 {
            let x = ((ctx.screen_rect().right() - self.shell.width) * ctx.pixels_per_point()).round() as usize;
            let y = image.height() / 2;
            let base = image[(x - 3, y)].r();
            let delta = image[(x, y)].r().abs_diff(base);
            println!("Inspector hover · {name} · contrast {delta} / 255");
            assert!((8..=32).contains(&delta), "missing or overly bright resize cue");
            assert_eq!(image[(x + 1, y)].r(), image[(x+4,y)].r(), "resize cue is too wide");
        }
        if step == 13 {
            // Measure the thumb inside the 16-point inset of the temporary inspector.
            let px = |points: f32| (points * ctx.pixels_per_point()).round() as usize;
            let w = image.width();
            let grip = (w-px(28.)..w-px(14.)).filter(|&x| image[(x, px(250.))].r() < 220).count();
            println!("Scrollbar · {grip} pixels at {} pixels per point", ctx.pixels_per_point());
            assert!((px(7.)..=px(9.)).contains(&grip), "missing or thin scrollbar");
        }
        for (suffix,rect) in [("",ctx.screen_rect()),("-model",self.v.rect.unwrap())]{
            let bytes=super::picture::encode(&image,rect,ctx.pixels_per_point()).unwrap();
            std::fs::File::create_new(format!("{name}{suffix}.png")).unwrap().write_all(&bytes).unwrap();
        }
        println!("{} · {name} · {:?}",self.adapter,self.v.rect);
        state.phase_start=None;state.frames=0;state.pending=false;state.step+=1;
        match step {
            0=>{
                assert!(super::list(&self.jobs.custom["poses"]).len()>3);
                self.v.camera=moved;self.pose=3;
                self.check_recovery();
            }
            1=>{
                self.system=2;self.pose=0;self.trial=0;self.v.style=3;
                self.pocket.active=true;self.jobs.status.clear();
            }
            2|3=>{self.pocket.toggle_residues(&mut self.v.style);}
            4=>self.destination(navigation::DOCKING.id),
            5=>self.destination(navigation::BINDING.id),
            6=>{self.heatmap=true;self.pocket.active=false;self.v.camera.section=0;self.cloud_opacity=0.;}
            7=>self.cloud_opacity=1.,
            8=>{self.v.camera.surface=1.;self.v.camera.cloud_focus=true;}
            9=>ctx.set_theme(egui::Theme::Light),
            10=>{
                self.inspector=false;
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(980.,660.)));
            }
            11..=13=>{},
            14=>self.command(ctx,7),
            15=>{self.shell.palette=false;self.shell.presenting=true;}
            _=>{self.capture=None;ctx.send_viewport_cmd(egui::ViewportCommand::Close);}
        }
    }
}

impl App {
    fn worksheet_check(&mut self, ctx: &egui::Context) {
        use std::io::Write;
        let names = ["import", "worksheet", "measured", "bbb", "withheld","candidate","neighbors","comparison"];
        let state = self.capture.as_mut().unwrap();
        let step = state.step;
        ctx.request_repaint();
        if step == 0 && state.frames == 0 {
            self.tab = 3;
            self.inspector = false;
            ctx.set_theme(egui::Theme::Dark);
            self.jobs.file(
                "scheme",
                "complete.cdxml",
                include_str!("../../examples/worksheet/complete.cdxml"),
            );
            state.frames = 1;
            return;
        }
        if self.jobs.busy() {
            return;
        }
        if step == 0 {
            assert_eq!(
                self.jobs.scheme["steps"][0]["sourceId"], "61",
                "{}",
                self.jobs.status
            );
        }
        if step == 3 {
            assert_eq!(self.bbb["schema"], "oxiranyl-bbb/5", "{}", self.jobs.status);
            assert!(self.bbb["score"].is_number());
        }
        if step >= 5 {
            assert_eq!(self.bbb["neighbors"]["status"], "Exploratory");
            assert_eq!(self.bbb_images.iter().flatten().count(), 3);
        }
        if step == 4 {
            assert_eq!(self.bbb["status"], "Withheld");
            assert!(self.bbb["score"].is_null());
        }
        if !state.pending {
            state.frames += 1;
            if state.frames >= 12 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                state.pending = true;
            }
            return;
        }
        let Some(image) = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        }) else {
            return;
        };
        let bytes =
            super::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
        let name = names[step];
        std::fs::File::create_new(format!("{name}.png"))
            .unwrap()
            .write_all(&bytes)
            .unwrap();
        println!(
            "{} · {name} · {} × {}",
            self.adapter,
            image.width(),
            image.height()
        );
        state.frames = 0;
        state.pending = false;
        state.step += 1;
        match step {
            0 => self.sheet.exercise_import(&self.jobs.scheme.take()),
            1 => {
                ctx.set_theme(egui::Theme::Light);
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(920., 720.)));
                self.sheet.exercise_measured();
            }
            2 => {
                self.tab = 5;
                self.load(
                    "Synthetic.mol".into(),
                    include_str!("../../examples/synthetic.mol").into(),
                );
                self.predict_bbb();
            }
            3 => {
                ctx.set_theme(egui::Theme::Dark);
                self.withheld_fixture();
            }
            4 if std::env::args_os().any(|s| s == "--check-bbb") => {
                self.load(
                    "Benzoic-acid.mol".into(),
                    include_str!("../../chemflow/web/Benzoic-acid.mol").into(),
                );
                self.bbb_parts = [true, true, true, false];
                self.predict_bbb();
            }
            5 => self.bbb_section=1,
            6 => self.bbb_section=2,
            _ => {
                self.capture = None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }
}

#[cfg(target_os = "macos")]
impl App {
    fn file_panel_check(&mut self, ctx: &egui::Context) {
        use super::{dialogs, worksheet::Sheet};
        use std::io::Write;
        extern "C" {
            fn ox_check_cancel_panel(expect_open: u8) -> u8;
        }
        let test = self.capture.as_mut().unwrap();
        let now = ctx.input(|i| i.time);
        let elapsed = now - *test.phase_start.get_or_insert(now);
        ctx.request_repaint_after(std::time::Duration::from_millis(40));
        if elapsed > 12. {
            eprintln!(
                "Panel test timed out at stage {}, frame {}, pending {}",
                test.step, test.frames, test.pending
            );
            std::process::exit(1);
        }
        let expected = || {
            serde_json::from_str::<serde_json::Value>(include_str!(
                "../../examples/worksheet/practice.json"
            ))
            .unwrap()
        };
        if test.step == 0 {
            self.tab = 3;
            self.sheet.practice(&mut self.jobs);
            assert_eq!(serde_json::to_value(&self.sheet).unwrap(), expected());
            println!("Bundled practice worksheet loaded");
        } else if test.step <= 4 {
            if test.frames == 0 {
                match test.step {
                    1 | 2 => Sheet::choose_file(),
                    3 => {
                        dialogs::save("practice-test.json", b"{}");
                    }
                    _ => dialogs::folder(|_, _| panic!("Folder check should cancel")),
                }
                test.frames = 1;
                return;
            }
            if dialogs::pending() {
                test.frames += 1;
                if elapsed > 0.8 && !test.pending {
                    test.pending = unsafe { ox_check_cancel_panel(u8::from(test.step != 3)) } == 1;
                }
                return;
            }
            assert!(test.pending && test.frames > 2);
            assert_eq!(serde_json::to_value(&self.sheet).unwrap(), expected());
            println!(
                "Panel {} cancelled after {} frames. Worksheet unchanged.",
                test.step, test.frames
            );
        } else if test.step == 5 {
            let path = std::path::PathBuf::from("practice.json");
            std::fs::File::create_new(&path)
                .unwrap()
                .write_all(include_bytes!("../../examples/worksheet/practice.json"))
                .unwrap();
            self.sheet = Sheet::default();
            Sheet::choose_file();
            dialogs::simulate_practice_selection();
        } else if test.step == 6 {
            assert!(!dialogs::pending());
            assert_eq!(serde_json::to_value(&self.sheet).unwrap(), expected());
            println!("Simulated file choice loaded practice.json through the worksheet callback");
            let path = std::path::PathBuf::from("practice.json");
            self.sheet = Sheet::default();
            self.sheet.drop_files(
                &[egui::DroppedFile {
                    path: Some(path),
                    ..Default::default()
                }],
                &mut self.jobs,
            );
            assert_eq!(serde_json::to_value(&self.sheet).unwrap(), expected());
            println!("Practice JSON loaded by worksheet drop handler");
        } else {
            if !test.pending {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                test.pending = true;
                return;
            }
            let Some(image) = ctx.input(|i| {
                i.events.iter().find_map(|e| match e {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            }) else {
                return;
            };
            let bytes =
                super::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
            std::fs::File::create_new("practice.png")
                .unwrap()
                .write_all(&bytes)
                .unwrap();
            println!("{} · worksheet rendered", self.adapter);
            self.capture = None;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            return;
        }
        test.frames = 0;
        test.phase_start = None;
        test.pending = false;
        test.step += 1;
    }
}

const TYPING: [(u32, &str, &str); 4] = [
    (1, "Measured", "1.5"),
    (2, "Measured", "1200"),
    (3, "Isolated mg", "85"),
    (3, "Assay %", "100"),
];

impl App {
    fn contacts_check(&mut self, ctx: &egui::Context) {
        use std::io::Write;
        ctx.request_repaint();
        let viewer=std::env::args_os().any(|s|s=="--check-viewer");
        let pocket_tools = viewer || std::env::args_os().any(|s|s=="--check-093");
        let extended = pocket_tools || std::env::args_os().any(|s|s=="--check-092");
        if pocket_tools && self.capture.as_ref().is_some_and(|t|t.step==8 && t.frames==1) {
            self.anchor_site("residue",0);
            assert!(self.jobs.size>12. && self.jobs.size<=32.);
        }
        let t = self.capture.as_mut().unwrap();
        if t.frames == 0 {
            if t.step == 0 {
                self.system = 2;
                self.tab = 0;
                self.trial = 0;
                self.pose = 1;
                self.inspector = true;
                self.pocket.active = false;
                self.v.style = 3;
                self.v.camera.surface = 0.32;
                self.v.camera.ribbons = 0.7;
                let m = &self.d.abl["results"];
                let ligand = super::Molecule::from(m, &m["runs"][0]["poses"][0]["xyz"]);
                self.v.stack.activate(Some(super::overlays::Frame::Abl));
                let e = super::pocket::compare::Evidence::builtin(
                    "Imatinib · run 1 · pose 1".into(),
                    2,
                    0,
                );
                assert!(self.v.stack.capture(e, &ligand));
                self.v.stack.comparison.open = true;
                self.v.style = 4;
                self.v.overlay = false;
                ctx.set_theme(egui::Theme::Dark);
            } else if t.step <= 2 {
                if !viewer || t.step==1 {self.v.stack.comparison.check_selection();}
                if t.step == 2 {
                    if viewer{
                        self.v.style=0;
                        self.v.wire_overlay=true;
                        self.v.camera.surface=0.30;
                    }
                    ctx.set_theme(egui::Theme::Light);
                }
            } else if viewer && t.step==9 {
                t.frames=1;
                self.tab=1;
                self.inspector=true;
                self.v.layers_open=false;
                self.request_file("Bond-orders.mol".into(),include_str!("../../examples/tutorial/Bond-orders.mol").into(),0);
                ctx.set_zoom_factor(1.25);
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(1020.,690.)));
                ctx.set_theme(egui::Theme::Light);
                return;
            } else {
                self.v.stack.close_comparison();
                self.v.stack = Default::default();
                self.v.layers_open = (4..=7).contains(&t.step);
                self.v.style = if t.step >= 5 {0} else {4};
                self.v.wire_overlay = (5..=7).contains(&t.step);
                self.v.camera.surface = 0.3;
                self.v.camera.wires = match t.step {6 => 0.4, 7 => 0., _ => 1.};
                if pocket_tools && t.step == 5 {
                    self.v.camera.tones = if viewer { [7, 5, 1] } else { [2, 3, 1] };
                    self.v.camera.tubes = viewer;
                    self.v.wire.width = 0.092;
                    self.v.style = 3;
                }
                if t.step == 8 {
                    self.system = 4;
                    self.study.page = 2;
                    self.study.box_visible = true;
                    let saved: super::J = serde_json::from_str(include_str!("../../examples/tutorial/04-saved-study.json")).unwrap();
                    self.jobs.custom = saved["model"].clone();
                    self.jobs.custom["action"] = serde_json::json!("structure");
                    self.custom = Some(std::sync::Arc::new(super::Protein::read(&self.jobs.custom["rows"], &self.jobs.custom["ranges"])));
                    self.jobs.center = self.custom.as_ref().unwrap().center.to_array();
                    self.jobs.size = 12.;
                    self.v.camera.surface = 1.;
                    self.v.reset();
                    self.v.revision += 1;
                }
                ctx.set_theme(egui::Theme::Dark);
            }
        }
        if viewer && t.step==9 {
            if self.jobs.busy(){return;}
            assert_eq!(self.file,"Bond-orders.mol");
            self.selected=Some(6);
            if super::jobs::extended_reader(){assert_eq!(self.records[0].topology.atom(6),"sp²");}
        }
        t.frames += 1;
        if self.v.loading || t.frames < 14 {
            return;
        }
        if !t.pending {
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
            t.pending = true;
            return;
        }
        let Some(image) = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        }) else {
            assert!(t.frames < 250);
            return;
        };
        if viewer && matches!(t.step,1|2) {
            assert_eq!(self.v.stack.comparison.selected_residue(),Some("A ASP 381"));
            assert!(self.v.contact_labels>=2);
        }
        if t.step < 8 {
            assert!(self.v.wire.count > 2);
        } else if t.step==8{
            assert!(self.v.search_box.is_some());
        } else {
            assert_eq!(self.records[0].topology.orders.len(),10);
        }
        let name = [
            "overview.png",
            "contacts-dark.png",
            "contacts-light.png",
            "wireframe.png",
            "wire-layers.png",
            "surface-wire.png",
            "wire-faded.png",
            "wire-zero.png",
            "box-picker.png",
            "orders.png",
        ][t.step];
        let bytes =
            super::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
        std::fs::File::create_new(name)
            .unwrap()
            .write_all(&bytes)
            .unwrap();
        println!("{} · {name}", self.adapter);
        t.pending = false;
        t.frames = 0;
        t.step += 1;
        if t.step == (if viewer {10} else if extended {9} else {5}) {
            self.capture = None;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }
    fn typing_check(&mut self, ctx: &egui::Context) {
        use std::io::Write;
        ctx.request_repaint();
        let t = self.capture.as_mut().unwrap();
        if t.step == 0 {
            self.tab = 3;
            self.sheet.practice(&mut self.jobs);
            self.sheet.start_typing_check();
            ctx.set_theme(egui::Theme::Dark);
            t.step = 1;
            return;
        }
        let (row, label, text) = TYPING[t.step - 1];
        let id = super::worksheet::Sheet::row_id(0, row).with(label);
        if t.frames == 0 {
            // Focus just once. The input must survive each subsequent redraw.
            ctx.memory_mut(|m| m.request_focus(id));
            if let Some(response) = ctx.read_response(id) {
                response.scroll_to_me(Some(egui::Align::Center));
            }
        } else {
            assert!(
                ctx.memory(|m| m.has_focus(id)),
                "Focus lost on #{row} {label}"
            );
        }
        t.frames += 1;
        if t.frames < 2 * text.len() + 6 {
            return;
        }
        if t.step >= 3 {
            let done = t.step == TYPING.len();
            self.sheet.check_practice_yield(done);
            if !t.pending {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                t.pending = true;
                return;
            }
            let Some(image) = ctx.input(|i| {
                i.events.iter().find_map(|e| match e {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            }) else {
                assert!(t.frames < 180, "Missing app screenshot");
                return;
            };
            let bytes =
                super::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
            let name = if done {
                "yield.png"
            } else {
                "missing-assay.png"
            };
            std::fs::File::create_new(name)
                .unwrap()
                .write_all(&bytes)
                .unwrap();
            println!("{} · {name} verified", self.adapter);
            if done {
                self.capture = None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                return;
            }
        }
        t.step += 1;
        t.frames = 0;
        t.pending = false;
    }
}

impl App {
    // Explicit local regression only. No user files, system screen capture or docking.
    fn motion_check(&mut self, ctx: &egui::Context) {
        use serde_json::json;
        use std::io::Write;
        ctx.request_repaint();
        let c = self.capture.as_mut().unwrap();
        let water=std::env::args_os().any(|s|s=="--check-water");
        if water {
            if c.frames==0 && c.step==0 {
                self.tab=8;
                self.motion.replay_water(&mut self.jobs);
            }
        } else if c.frames == 0 {
            self.tab = 8;
            self.motion.page = [0, 1, 3, 2][c.step];
            let mut request = match c.step {
                0 => json!({"mode":"cp"}),
                1 => json!({"mode":"anm"}),
                2 => json!({"mode":"md","confirmed":true,"source":"demo","steps":500,
                    "stride":5,"temperature":298,"seed":17001}),
                _ => json!({"mode":"reopen","text":self.motion.movie.as_ref().unwrap().doc.to_string()}),
            };
            request["action"] = json!("study_motion");
            self.jobs.submit(request);
        }
        c.frames += 1;
        if self.jobs.busy() { return; }
        assert_eq!(self.jobs.status,"Complete");
        let movie = self.motion.movie.as_mut().unwrap();
        let expected = if water {101} else {[3,48,101,101][c.step]};
        assert_eq!(movie.doc["analysis"]["frames"],expected);
        assert_eq!(movie.csv().lines().count(),expected+1);
        if water {
            assert!(movie.guided());
            if c.step==0 { assert_eq!(movie.frame,31); }
            else if c.step==1 { if c.frames>3 {assert_eq!(movie.frame,32);} }
            else {movie.frame=[31,32,39,46,47][c.step];}
        } else {
            movie.frame = [0,12,50,100][c.step];
        }
        if !c.pending {
            if c.frames < 14 {return;}
            // One complete render pass after the worker returns.
            c.pending=true;
            c.frames=1;
            return;
        }
        if c.frames==5 {
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
        }
        let Some(image)=ctx.input(|i|i.events.iter().find_map(|e| match e {
            egui::Event::Screenshot{image,..} => Some(image.clone()),_=>None
        })) else {assert!(c.frames<250);return;};
        let bytes=super::picture::encode(&image,ctx.screen_rect(),ctx.pixels_per_point()).unwrap();
        let name=if water {format!("water-{}.png",movie.frame+1)}else{format!("motion-{}.png",c.step)};
        std::fs::File::create_new(&name).unwrap().write_all(&bytes).unwrap();
        println!("{} · {name} · {expected} frames",self.adapter);
        c.step+=1;
        c.frames=0;
        c.pending=false;
        if c.step==if water {5}else{4}{
            self.capture=None;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }
}

impl App {
    // Explicit, opt-in synthetic or public controls. Opens no user studies.
    fn refinement_check(&mut self,ctx:&egui::Context){
        use std::io::Write;
        self.tab=8;
        let solvent=std::env::args_os().any(|s|s=="--check-solvent");
        self.motion.page=if solvent{5}else{4};
        ctx.request_repaint();
        let c=self.capture.as_mut().unwrap();
        let combined=std::env::args_os().any(|s|s=="--check-complex");
        let abl=std::env::args_os().any(|s|s=="--check-abl");
        if c.step==0 {c.grab=self.motion.refine.handle;}
        let custom=solvent && std::env::args_os().any(|s|s=="--synthetic-dock-md");
        let ready=match c.step {
            0 if custom=>{
                self.tab=0;
                self.system=4;
                if c.frames==0 {
                    let day=std::env::args_os().any(|s|s=="--day");
                    ctx.set_theme(if day {egui::Theme::Light} else {egui::Theme::Dark});
                    if std::env::args_os().any(|s|s=="--small-window") {
                        ctx.set_zoom_factor(1.15);
                        ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(980.,660.)));
                    }
                    let saved=std::fs::read_to_string("fixture.json").expect("Provide the synthetic test fixture");
                    self.jobs.submit(serde_json::json!({"action":"study_restore","saved":saved}));
                }
                if !self.jobs.busy() {
                    assert_eq!(self.jobs.custom["formula"],"C4H9NO2");
                    assert_eq!(self.jobs.custom["model"]["residues"],24);
                    self.pose=1;
                    assert_eq!(self.jobs.custom["poses"][self.pose]["id"],"1.2");
                }
                !self.jobs.busy()
            }
            1 if custom=>{
                if c.frames==0 {
                    self.jobs.status.clear();
                    self.motion.solvent.from_docking(Some(&self.jobs.custom),0,self.pose);
                }
                true
            }
            _ if custom=>self.motion.solvent.check(c.step-1,c.frames==0),
            _ if solvent=>self.motion.solvent.check(c.step,c.frames==0),
            0 if abl=>{
                if c.frames==0 {
                    let v=&self.d.abl["results"];
                    let m=super::data::Molecule::from(v,&v["runs"][0]["poses"][0]["xyz"]);
                    let mut doc=self.d.catalogs[1].pose_snapshot(&m,"Imatinib · run 1 · pose 1").unwrap();
                    doc["topology"]["poseEvidence"]=serde_json::json!({"abl":[1,1],"score":v["runs"][0]["poses"][0]["score"],"reference":v["reference"],"maps":[]});
                    self.motion.refine.dock(doc,&self.v.camera);
                    self.motion.refine.display_protein(self.d.structures[1].clone());
                }
                true
            },
            _ if abl=>self.motion.refine.check_abl(c.step,c.frames==0),
            8 if combined=>{
                if c.frames==0 {
                    let v=&self.d.abl["results"];
                    let m=super::data::Molecule::from(v,&v["runs"][0]["poses"][0]["xyz"]);
                    let doc=self.d.catalogs[1].pose_snapshot(&m,"Imatinib · run 1 · pose 1").unwrap();
                    self.motion.refine.dock(doc,&self.v.camera);
                    self.motion.refine.display_protein(self.d.structures[1].clone());
                }
                true
            },
            8=>{self.tab=6; self.dashboard.open_cp();true},
            10..=15=>self.motion.refine.check_complex(c.step,c.frames==0),
            9=>{self.tab=6; self.dashboard.check_rerank(&mut self.jobs,c.frames==0)},
            _=>self.motion.refine.capture_step(c.step,c.frames==0)
        };
        c.frames+=1;
        if !ready{return}
        if !c.pending{c.frames=1; c.pending=true;return}
        if c.frames==6{ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));}
        if let Some(img)=ctx.input(|i|i.events.iter().find_map(|e| match e {
            egui::Event::Screenshot{image,..}=>Some(image.clone()),_=>None
        })){
            let bytes=super::picture::encode(&img,ctx.screen_rect(),ctx.pixels_per_point()).unwrap();
            let name=format!("refinement-{}.png",c.step);
            std::fs::File::create_new(&name).unwrap().write_all(&bytes).unwrap();
            println!("{} · {name}",self.adapter);
            c.step+=1;
            c.pending=false;
            c.frames=0;
            if c.step==if custom{8}else if solvent{7}else if abl{9}else if combined{16}else{10}{self.capture=None;ctx.send_viewport_cmd(egui::ViewportCommand::Close);}
        }else{assert!(c.frames<250);}
    }
}

impl App {
    // Keep the source, displayed record count and atom table in sync between
    // the two-record SDF and this single synthetic peptide proxy.
    fn withheld_fixture(&mut self){
        let fixture = "Synthetic
  Oxiranyl

  9  8  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    1.2000    0.7000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.4000   -1.2000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.6000    0.7000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    4.8000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0000    0.7000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0000    1.9000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.2000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  2  0  0  0  0
  3  5  1  0  0  0  0
  5  6  1  0  0  0  0
  6  7  1  0  0  0  0
  7  8  2  0  0  0  0
  7  9  1  0  0  0  0
M  END
";
        self.load("Synthetic.mol".into(), fixture.into());
        assert_eq!(self.source,fixture);
        assert_eq!((self.record,self.records.len(),self.records[0].xyz.len()),(0,1,9));
        self.predict_bbb();
    }

    fn integrity_check(&mut self, ctx: &egui::Context) {
        use std::io::Write;
        ctx.request_repaint();
        if self.jobs.busy() {
            return;
        }
        let state = self.capture.as_mut().unwrap();
        let step = state.step;
        let workspace = std::env::args_os().any(|s| s == "--check-workspace-101");
        if (2..=7).contains(&step) && !(workspace && step == 4) {
            state.frames += 1;
            if state.frames < 12 {
                return;
            }
            if !state.pending {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                state.pending = true;
                return;
            }
            let Some(image) = ctx.input(|i| {
                i.events.iter().find_map(|e| {
                    if let egui::Event::Screenshot { image, .. } = e {
                        Some(image.clone())
                    } else {
                        None
                    }
                })
            }) else {
                return;
            };
            let name = if workspace {
                ["generated", "descriptors", "unused", "stereo-review"][step - 2]
            } else { [
                "structure",
                "prediction",
                "performance",
                "export",
                "light",
                "withheld",
            ][step - 2] };
            let bytes =
                super::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
            std::fs::File::create_new(format!("{name}.png"))
                .unwrap()
                .write_all(&bytes)
                .unwrap();
            println!(
                "{} · {name} · {} × {}",
                self.adapter,
                image.width(),
                image.height()
            );
        }
        state.frames = 0;
        state.pending = false;
        state.step += 1;
        if workspace {
            const MOL: &str = include_str!("../../examples/tutorial/06-stereo-demo.mol");
            match step {
                0 => {
                    ctx.set_theme(egui::Theme::Dark);
                    self.tab = 1;
                    self.inspector = true;
                    self.request_file("Synthetic.mol".into(), MOL.into(), 0);
                }
                1 | 4 => {
                    assert!(self.file_error.is_none() && self.source.contains("V3000"));
                    self.generate_conformer();
                }
                2 => {
                    assert_eq!(self.document.generated_points().unwrap().len(), 5);
                    assert_eq!(self.source, MOL);
                    self.destination(2);
                    self.jobs.file("properties", &self.file, &self.source);
                    ctx.set_theme(egui::Theme::Light);
                }
                3 => {
                    assert!(self.jobs.props["records"][0]["values"].is_object());
                    self.destination(1);
                    assert!(self.document.has_3d());
                    ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(920., 720.)));
                    self.request_file("Unassigned.mol".into(), MOL.replace(" CFG=1", ""), 0);
                }
                5 => {
                    self.document.check_stereo_refusal();
                    assert_eq!(self.source, MOL.replace(" CFG=1", ""));
                    println!("Synthetic Workspace checks complete");
                    self.capture = None;
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                }
                _ => unreachable!(),
            }
            return;
        }
        match step {
            0 => {
                ctx.set_theme(egui::Theme::Dark);
                self.system = 4;
                self.destination(9);
                assert_eq!(self.system, 4);
                self.destination(11);
                assert!(self.export_preview.is_none());
                self.system = 0;
                self.tab = 8;
                self.destination(11);
                assert!(self.export_preview.is_none());
                self.exercise_snapshot();
            }
            1 => {
                self.check_snapshot();
                self.generate_conformer();
            }
            2 => {
                assert!(self.document.has_3d(), "{}", self.jobs.status);
                self.tab = 3;
                self.destination(11);
                assert!(self.export_preview.take().is_some());
                self.tab = 5;
                self.inspector = false;
                self.predict_bbb();
            }
            3 => {
                assert_eq!(self.bbb["record"], 2, "{:?}", self.bbb_error);
                assert_eq!(self.bbb["reporting"]["eligible"], 867);
                assert!(self.bbb["reporting"]["candidateRange"].is_object());
                assert!(self.bbb["reporting"]["transitions"].is_null());
                self.bbb_section = 2;
            }
            4 => {
                self.destination(11);
                assert!(self.export_preview.is_some());
            }
            5 => {
                self.export_preview = None;
                assert_eq!(self.selected, Some(1));
                assert_eq!(self.record, 1);
                ctx.set_theme(egui::Theme::Light);
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(920., 720.)));
            }
            6 => {
                self.withheld_fixture();
            }
            7 => {
                assert_eq!(self.bbb["status"], "Withheld");
                assert!(self.bbb["reporting"]["candidateRange"].is_null());
                let source: super::J = serde_json::from_str(include_str!(
                    "../../examples/tutorial/07-repeated-study.json"
                ))
                .unwrap();
                self.system = 4;
                self.tab = 0;
                self.jobs.submit(serde_json::json!({"action":"study_restore","saved":String::from_utf8(super::study::encode_archive(&source).unwrap()).unwrap()}));
            }
            _ => {
                let source: super::J = serde_json::from_str(include_str!(
                    "../../examples/tutorial/07-repeated-study.json"
                ))
                .unwrap();
                for k in ["archiveSHA256", "viewSHA256", "outputSHA256", "poses"] {
                    assert_eq!(self.jobs.custom[k], source[k], "{}", self.jobs.status);
                }
                self.destination(11);
                assert!(self.export_preview.take().is_some());
                println!("Saved synthetic study round-trip preserved digests and original ranks");
                println!("Synthetic 0.26 checks complete");
                self.capture = None;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }
}
