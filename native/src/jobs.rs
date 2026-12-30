use crate::mesh::list;
use base64::{engine::general_purpose::STANDARD, Engine};
use eframe::egui::{self, Ui};
use serde_json::{json, Value as J};
use std::{
    io::Write,
    path::PathBuf,
    process::{Command, Stdio},
    sync::mpsc,
};
pub use crate::dialogs::{pick, save};
pub fn read_text_file(p: &std::path::Path, limit: u64) -> Result<(String, String), String> {
    use std::io::Read;
    let f=std::fs::File::open(p).map_err(|_|"Cannot open file.")?;
    let meta = f.metadata().map_err(|_| "Cannot access file. Check its location and permissions.")?;
    if !meta.is_file() {
        return Err("Choose a regular file.".into());
    }
    if meta.len() > limit {
        return Err("Input exceeds the size limit".into());
    }
    let mut s=String::new();
    f.take(limit.saturating_add(1)).read_to_string(&mut s).map_err(|e| match e.kind() {
        std::io::ErrorKind::InvalidData => "Select a UTF-8 text file.",
        _ => "Cannot read file. Check access or download a local copy first.",
    })?;
    if s.len() as u64>limit { return Err("Input exceeds the size limit".into()); }
    Ok((
        p.file_name().ok_or("Missing filename")?.to_string_lossy().into_owned(),
        s,
    ))
}
pub(crate) fn worker(project: Option<PathBuf>) -> Result<(PathBuf, PathBuf), String> {
    #[cfg(not(target_os = "macos"))]
    let _ = project;
    // A downloaded app must never discover executable Python code by walking
    // upwards through Downloads or a mounted disk image.
    #[cfg(target_os="macos")]
    let root = project.or_else(|| std::env::var_os("OXIRANYL_PROJECT").map(PathBuf::from))
        .filter(|p|p.is_absolute() && p.join("chemflow/custom.py").is_file() && p.join("native/Cargo.toml").is_file())
        .ok_or("Choose a trusted Oxiranyl checkout in Settings → Local tools to use optional tools.")?;
    #[cfg(not(target_os = "macos"))]
    let root = std::env::current_exe()
        .ok()
        .and_then(|p| {
            p.ancestors()
                .skip(1)
                .take(if cfg!(test) { 10 } else { 5 })
                .find(|d| {
                    d.join("chemflow/custom.py").is_file() && d.join("native/Cargo.toml").is_file()
                })
                .map(PathBuf::from)
        })
        .ok_or("This operation needs the Oxiranyl project and its isolated chemistry tools.")?;
    #[cfg(target_os = "macos")]
    let python = root.join(".venv/bin/python");
    #[cfg(not(target_os = "macos"))]
    let python = {
        let home = std::env::var_os("LOCALAPPDATA")
            .map(PathBuf::from)
            .unwrap_or_default();
        let rd = home.join("Oxiranyl/rdkit-313/Scripts/python.exe");
        if rd.is_file() {
            rd
        } else {
            root.join(if cfg!(windows) {
                ".venv/Scripts/python.exe"
            } else {
                ".venv/bin/python"
            })
        }
    };
    if !python.is_file() {
        return Err("Missing project Python interpreter. See Settings → Local tools for worker requirements.".into());
    }
    Ok((root, python))
}

#[cfg(target_os = "macos")]
fn bundled_files() -> Option<(PathBuf, PathBuf)> {
    let exe = std::env::current_exe().ok()?;
    let bin = exe.parent()?;
    if !bin.ends_with("Contents/MacOS") {
        return None;
    }
    let resources = bin.parent()?.join("Resources");
    let python = resources.join("library/python/bin/python3.12");
    let script = resources.join("properties/worker.py");
    (python.is_file() && script.is_file()).then_some((python, script))
}

pub fn extended_reader() -> bool {
    #[cfg(target_os = "macos")]
    { bundled_files().is_some() }
    #[cfg(not(target_os = "macos"))]
    { false }
}

pub(crate) fn worker_command(action: &str, project: Option<PathBuf>) -> Result<Command, String> {
    #[cfg(target_os = "macos")]
    if action == "project" || action.starts_with("study_") || matches!(action, "properties" | "report" | "bundle" | "preview" | "scheme") {
        if let Some((python, script)) = bundled_files() {
            let mut cmd = Command::new(python);
            cmd.current_dir(script.parent().unwrap())
                .args(["-I", "-B", "-X", "utf8"]).arg(script);
            return Ok(cmd);
        }
    }
    if action == "project" || action.starts_with("study_") {
        return Err("Use the packaged Apple Silicon app for local studies.".into());
    }
    let (root, python) = worker(project)?;
    let mut cmd = Command::new(python);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(0x08000000);
    }
    cmd.current_dir(root).args(["-X", "utf8", "-c", include_str!("../worker.py")]);
    Ok(cmd)
}

#[cfg(test)]
fn invoke(job: J, project: Option<PathBuf>) -> Result<J, String> {
    invoke_task(job, project, Default::default())
}

pub(crate) type Cancel = std::sync::Arc<std::sync::atomic::AtomicBool>;
pub(crate) fn invoke_task(job: J, project: Option<PathBuf>, cancel: Cancel) -> Result<J, String> {
    let mut cmd = worker_command(job["action"].as_str().unwrap_or_default(), project)?;
    let docking = job["action"] == "study_dock" || (job["action"]=="project" && job["op"]=="campaign_run");
    #[cfg(target_os="macos")]
    if docking {
        use std::os::unix::process::CommandExt;
        cmd.process_group(0);
    }
    let packet = serde_json::to_vec(&job).map_err(|_|"Cannot encode worker request")?;
    let registry = job["action"]=="project";
    if registry && packet.len()>96_000_000 {return Err("Project request exceeds 96 MB. Split the input.".into());}
    let started = std::time::Instant::now();
    let mut child = cmd
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .map_err(|_| "Isolated Python worker unavailable")?;
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&packet));
    // Drain large result frames concurrently. Only the owning thread reaps
    // this process, so a cancellation cannot target a recycled process ID.
    let mut stdout = child.stdout.take().unwrap();
    let read = std::thread::spawn(move || {
        let mut bytes = Vec::new();
        use std::io::Read;
        // Bound a malformed response and close its pipe before waiting for the child.
        let limit=96_000_000;
        (&mut stdout).take(limit+1).read_to_end(&mut bytes)?;
        if bytes.len() as u64>limit { return Err(std::io::Error::other("Worker response too large")); }
        Ok(bytes)
    });
    let status = loop {
        if let Some(status) = child.try_wait().map_err(|_|"Worker interrupted")? {break status}
        if matches!(job["action"].as_str(),Some("study_cavities"|"study_starts"|"study_prepare_receptor"|"study_inspect"|"study_resolve")) &&
            (cancel.load(std::sync::atomic::Ordering::Relaxed) || started.elapsed().as_secs() >= 120) {
            let _=child.kill();
            let _=child.wait();
            let _=writer.join();
            let _=read.join();
            return Err("Preparation cancelled or exceeded two minutes. Current receptor unchanged.".into());
        }
        if registry && !docking && (cancel.load(std::sync::atomic::Ordering::Relaxed) || started.elapsed().as_secs() >= 90) {
            let _ = child.kill();
            let _ = child.wait();
            let _ = writer.join();
            let _ = read.join();
            if matches!(job["op"].as_str(), Some("backup_registry" | "list_backups" | "check_backup")) {
                return Err("Registry task interrupted. Use Find copies and check the saved copy before retrying.".into());
            }
            return Err("Project task cancelled or timed out. Refresh before retrying.".into());
        }
        if (job["action"] == "study_motion" || job["action"] == "study_strain") &&
            (cancel.load(std::sync::atomic::Ordering::Relaxed) || started.elapsed().as_secs() >= 180) {
            let _ = child.kill();
            let _ = child.wait();
            let _ = read.join();
            return Err("Motion job cancelled or exceeded three minutes.".into());
        }
        if docking && cancel.load(std::sync::atomic::Ordering::Relaxed) {
            #[cfg(target_os="macos")]
            unsafe {
                extern "C" {fn killpg(group:i32,signal:i32)->i32;}
                killpg(child.id() as i32,15);
            }
            // A running batch returns its completed ranks and cancellation ledger.
            // A cancellation during input verification may have no result yet.
            let status=child.wait().map_err(|_| "Cancelled during review")?;
            if !status.success() {
                let _=read.join();
                return Err("Cancelled before the first search.".into());
            }
            break status;
        }
        std::thread::sleep(std::time::Duration::from_millis(70));
    };
    let sent = writer.join().map_err(|_|"Cannot send local request")?;
    let bytes = read.join().map_err(|_|"Cannot read local result")?
        .map_err(|e|if e.kind()==std::io::ErrorKind::Other {"Worker response too large"} else {"Cannot read local result"})?;
    if sent.is_err() || !status.success() {
        return Err("Worker failed. Check the installed environment.".into());
    }
    let result: J = serde_json::from_slice(&bytes).map_err(|_| "Invalid worker response")?;
    if let Some(e) = result["error"].as_str() {
        return Err(e.to_owned());
    }
    Ok(result)
}
#[derive(Default)]
pub struct Jobs {
    // Each task has a private, single-use reply channel. Reject replies if
    // the molecule or record changed during the lifetime of that channel.
    pub(crate) input_generation: u64,
    pub(crate) submitted_generation: u64,
    pub(crate) project: Option<PathBuf>,
    pub(crate) started: Option<std::time::Instant>,
    pub(crate) history: std::collections::VecDeque<String>,
    pub(crate) rx: Option<mpsc::Receiver<Result<J, String>>>,
    pub status: String,
    pub property_error: Option<String>,
    pub action: String,
    pub ligand: String,
    pub panel: String,
    pub protein: usize,
    pub coordinates: String,
    pub filename: String,
    pub rigid: String,
    pub center: [f32; 3],
    pub size: f32,
    pub confirmed: bool,
    pub custom: J,
    pub predictions: J,
    pub props: J,
    pub report: J,
    pub preview: J,
    pub study: J,
    pub(crate) cancel: Cancel,
    pub scheme: J,
    pub step: usize,
    pub reaction: String,
    pub grid: Vec<f32>,
    pub grid_revision: u64,
    pub probe: usize,
    pub slice: usize,
    pub benchmark: J,
}
pub const PROBES: [&str; 5] = ["C_H", "C_P", "N_A", "N_D", "O_A"];
const VINA_NOTICE: &str = "New docking runs require the pinned Windows Vina executable. Saved 1IEP overlaps work locally without it.";

impl Jobs {
    fn file_edited(&mut self) {
        self.confirmed = false;
        self.predictions = J::Null;
        self.status.clear();
    }
    pub fn runtime_panel(&mut self, ui: &mut Ui) {
        ui.heading("Local tools");
        ui.label("Built in   ·   Saved poses, 1IEP overlaps, coordinate preview and worksheet");
        #[cfg(target_os = "macos")]
        if bundled_files().is_some() {
            ui.label("Bundled   ·   File inspection, 3D, RDKit properties and Apple Silicon Vina 1.2.7");
        }
        #[cfg(target_os = "macos")]
        ui.add_enabled_ui(!self.busy(), |ui| {
            crate::small(ui, "Worker jobs run code from the selected folder and its .venv/bin/python. Only choose a checkout you trust. This choice lasts until quit.");
            ui.horizontal_wrapped(|ui| {
                if ui.button("Choose trusted project…").clicked() {
                    crate::dialogs::folder(|app, folder| {
                        app.jobs.project = Some(folder);
                        app.jobs.confirmed = false;
                        app.jobs.status.clear();
                    });
                }
                if self.project.is_some() && ui.button("Use launch settings").clicked() {
                    self.project = None;
                    self.confirmed = false;
                    self.status.clear();
                }
            });
        });
        if extended_reader(){ui.label("Project tools below are optional for local Mac docking.");}
        match worker(self.project.clone()) {
            Ok(_) => { ui.label("Project interpreter found"); }
            Err(message) => { ui.label(message); }
        }
        let root = std::env::var_os("LOCALAPPDATA").map(PathBuf::from)
            .or_else(|| std::env::var_os("HOME").map(|p| PathBuf::from(p).join(".local/share")));
        if let Some(base) = root {
            let path = if cfg!(windows) { "Scripts/python.exe" } else { "bin/python" };
            for (name, folder) in [("Legacy project studies", "tv-prep-313"),
                ("Docking benchmark", "dock-313"), ("BBB and SAR", "bbb-313")] {
                let found = base.join("Oxiranyl").join(folder).join(path).is_file();
                ui.label(format!("{name}   ·   {folder}   ·   {}",
                    if found { "interpreter found" } else { "missing interpreter" }));
            }
        }
        crate::small(ui, "File checks only. Packages, external programs and study inputs remain unverified.");
        if !cfg!(windows) && !extended_reader() {
            ui.label(VINA_NOTICE);
        }
        ui.separator();
        ui.heading("Worker activity");
        if let Some(start) = self.started {
            ui.label(format!("Running   ·   {}   ·   {} s", self.action, start.elapsed().as_secs()));
        } else {
            ui.label("Idle");
        }
        if !self.history.is_empty() {
            ui.collapsing("Recent jobs", |ui| {
                for line in &self.history {
                    ui.label(line);
                }
            });
        }
    }
    pub fn cancel_dock(&self) {
        if self.action=="study_dock" { self.cancel.store(true,std::sync::atomic::Ordering::Relaxed); }
    }
    pub fn busy(&self) -> bool {
        self.rx.is_some()
    }
    pub fn submit(&mut self, job: J) {
        if self.busy() {
            return;
        }
        self.submitted_generation = self.input_generation;
        self.action = job["action"].as_str().unwrap().to_owned();
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.status = "Running…".to_string();
        self.confirmed = false;
        self.started = Some(std::time::Instant::now());
        self.cancel = Default::default();
        let cancel=self.cancel.clone();
        let project = self.project.clone();
        std::thread::spawn(move || {
            let _ = tx.send(invoke_task(job, project, cancel));
        });
    }
    pub fn preview_file(&mut self, name: &str, data: &str, index: usize) -> bool {
        #[cfg(target_os = "macos")]
        if !self.busy() && bundled_files().is_some() {
            self.preview=J::Null;
            self.submit(json!({"action":"preview","name":name,"bytes":STANDARD.encode(data),"index":index}));
            return true;
        }
        let _ = (name, data, index);
        false
    }
    pub fn file(&mut self, action: &str, name: &str, data: &str) {
        if action == "properties" {
            self.props = J::Null;
            self.property_error = None;
        }
        self.submit(json!({"action":action,"name":name,"bytes":STANDARD.encode(data)}))
    }
    pub fn poll(&mut self, ctx: &egui::Context) -> Option<String> {
        let rx = self.rx.as_ref()?;
        ctx.request_repaint_after(std::time::Duration::from_millis(90));
        let msg = match rx.try_recv() {
            Ok(r) => r,
            Err(mpsc::TryRecvError::Empty) => return None,
            _ => Err("Worker stopped".into()),
        };
        self.rx = None;
        let seconds = self
            .started
            .take()
            .map(|t| t.elapsed().as_secs_f32())
            .unwrap_or_default();
        if self.input_generation != self.submitted_generation
            && matches!(
                self.action.as_str(),
                "properties"
                    | "report"
                    | "preview"
                    | "study_bbb"
                    | "study_conformer"
                    | "study_edit"
            )
        {
            self.status = "Discarded a reply for a previous molecular state.".into();
            return None;
        }
        let outcome = if msg.is_ok() { "Completed" } else { "Failed" };
        self.history.push_front(format!("{}   ·   {outcome}   ·   {seconds:.1} s", self.action));
        self.history.truncate(10);
        let v = match msg {
            Err(e) => {
                if self.action == "properties" {
                    self.property_error = Some(e.clone());
                }
                self.status = e;
                if self.action.starts_with("study_") {
                    self.study=J::Null;
                    return Some(self.action.clone());
                }
                return None;
            }
            Ok(v) => v,
        };
        self.status = "Complete".into();
        match self.action.as_str() {
            "bundle" => {
                if let Ok(x) = STANDARD.decode(v["zip"].as_str().unwrap_or_default()) {
                    self.status = save("inspection.zip", &x)
                }
            }
            "properties" => self.props = v,
            "report" => self.report = v,
            "preview" => self.preview = v,
            action if action.starts_with("study_") => self.study = v,
            "scheme" => {
                self.scheme = v;
                self.step = 0;
            }
            "grid" => {
                self.grid_revision = self.grid_revision.wrapping_add(1);
                self.grid = list(&v)
                    .iter()
                    .map(|x| x.as_f64().unwrap() as f32)
                    .collect()
            }
            "benchmark" => self.benchmark = v,
            "bbb" | "sar" => self.predictions[&self.action] = v,
            _ => self.custom = v,
        }
        Some(self.action.clone())
    }
    pub fn form(&mut self, ui: &mut Ui, action: &str) {
        ui.heading(match action {
            "dock" => "Docking study",
            "bbb" => "BBB classification",
            _ => "Separate SAR model",
        });
        ui.label("Public or synthetic inputs only. Requires the isolated study tools.");
        if action == "dock" && !cfg!(windows) {
            ui.label(VINA_NOTICE);
        }
        if let Err(message) = worker(self.project.clone()) {
            ui.label(message);
            return;
        }
        ui.add_enabled_ui(!self.busy(), |ui| {
            let mut edited = false;
            if action == "dock" {
                ui.horizontal_wrapped(|ui| {
                    for (k, s) in ["Tv20S · 8P0T", "Human · 9RKZ", "ABL · 1IEP", "Import"]
                        .iter()
                        .enumerate()
                    {
                        edited |= ui.selectable_value(&mut self.protein, k, *s).changed()
                    }
                });
                if self.protein == 3 {
                    if ui.button("Choose PDB or mmCIF").clicked() {
                        pick(&["pdb", "cif", "mmcif"], 24000000, |app, choice| match choice {
                            Ok((name, s)) => {
                                app.jobs.coordinates = s;
                                app.jobs.filename = name;
                                app.jobs.file_edited();
                            }
                            Err(e) => app.jobs.status = e,
                        });
                    }
                    ui.label(&self.filename);
                }
                if ui
                    .button(if self.rigid.is_empty() {
                        "Open reviewed PDBQT"
                    } else {
                        "Replace PDBQT"
                    })
                    .clicked()
                {
                    pick(&["pdbqt"], 12000000, |app, choice| match choice {
                        Ok((_, s)) => {
                            app.jobs.rigid = s;
                            app.jobs.file_edited();
                        }
                        Err(e) => app.jobs.status = e,
                    });
                }
                ui.label("Box center X, Y, Z and side length (Å)");
                ui.horizontal_wrapped(|ui| {
                    for x in &mut self.center {
                        edited |= ui.add(egui::DragValue::new(x).speed(0.1)).changed()
                    }
                    edited |= ui
                        .add(egui::DragValue::new(&mut self.size).range(8.0..=32.))
                        .changed()
                });
            }
            ui.label("Ligand · isomeric SMILES or one molecule");
            edited |= crate::appearance::entry(ui, ui.available_width(),
                egui::TextEdit::multiline(&mut self.ligand), "Paste a ligand or import a file",true).changed();
            if ui.button("Import MOL / SDF / SMI").clicked() {
                pick(&["mol", "sdf", "smi"], 300000, |app, choice| match choice {
                    Ok((_, s)) => {
                        app.jobs.ligand = s;
                        app.jobs.file_edited();
                    }
                    Err(e) => app.jobs.status = e,
                });
            }
            if action == "sar" {
                if ui
                    .button(if self.panel.is_empty() {
                        "Choose reviewed assay CSV"
                    } else {
                        "Replace assay CSV"
                    })
                    .clicked()
                {
                    pick(&["csv"], 3000000, |app, choice| match choice {
                        Ok((_, s)) => {
                            app.jobs.panel = s;
                            app.jobs.file_edited();
                        }
                        Err(e) => app.jobs.status = e,
                    });
                }
                ui.label("One matched endpoint. Keep independent test series separate.");
            }
            if edited {
                self.file_edited();
            }
            ui.checkbox(
                &mut self.confirmed,
                if action == "dock" { "I verified the binding site, coordinate frame and inputs and authorize this run" } else { "I reviewed the inputs and authorize this run" },
            );
            let key = match self.protein {
                0 => "8p0t",
                1 => "9rkz",
                2 => "1iep",
                _ if self.filename.to_lowercase().ends_with(".pdb") => "pdb",
                _ => "cif",
            };
            let mut mode = None;
            if action == "dock"
                && ui
                    .add_enabled(self.confirmed, egui::Button::new("Preview protein"))
                    .clicked()
            {
                mode = Some("structure")
            }
            if ui
                .add_enabled(
                    self.confirmed
                        && !self.ligand.trim().is_empty()
                        && (action != "dock" || (cfg!(windows) && !self.rigid.is_empty())),
                    egui::Button::new("Run study"),
                )
                .clicked()
            {
                mode = Some(action)
            }
            if let Some(mode) = mode {
                let mut payload = json!({"action":mode,"confirmed":true});
                if action == "dock" {
                    payload["protein"] = json!(key);
                    if self.protein == 3 {
                        payload["coordinates"] = json!(self.coordinates)
                    }
                }
                if mode != "structure" {
                    payload["ligand"] = json!(self.ligand)
                }
                if mode == "dock" {
                    payload["center"] = json!(self.center);
                    payload["size"] = json!(self.size);
                    payload["receptor"] = json!(self.rigid)
                }
                if mode == "sar" {
                    payload["panel"] = json!(self.panel)
                }
                self.submit(payload);
            }
        });
    }
    pub fn pilot(&mut self, ui: &mut Ui, kind: &str) {
        ui.collapsing("Run public benchmark", |ui| {
            if kind == "docking" && !cfg!(windows) {
                ui.label(if extended_reader() {"This fixed benchmark requires the Windows environment. Local custom studies use the bundled Mac engine."} else {VINA_NOTICE});
                return;
            }
            ui.label("The new run is separate from the bundled snapshot.");
            if ui
                .add_enabled(
                    !self.busy(),
                    egui::Button::new(if kind == "bbb" {
                        "Confirm and evaluate B3DB"
                    } else {
                        "Confirm and run six 1IEP searches"
                    }),
                )
                .clicked()
            {
                self.submit(json!({"action":"benchmark","type":kind,"confirmed":true}))
            }
            if self.benchmark["study"] == kind {
                export(ui, &self.benchmark, "benchmark.json", &mut self.status);
            }
        });
    }
}
pub fn export(ui: &mut Ui, obj: &J, name: &str, status: &mut String) {
    if ui.button("Export JSON").clicked() {
        *status = save(name, &serde_json::to_vec_pretty(obj).unwrap())
    }
}
pub fn report(ui: &mut Ui, obj: &J) {
    if obj.is_null() {
        return;
    }
    egui::ScrollArea::both()
        .id_salt("result")
        .max_height(320.)
        .show(ui, |ui| {
            ui.monospace(serde_json::to_string_pretty(obj).unwrap());
        });
}

#[test]
#[ignore = "requires the project inspector environment"]
fn synthetic_pipe() {
    let source = include_bytes!("../../examples/pair.sdf");
    let result =
        invoke(json!({"action":"report","name":"pair.sdf","bytes":STANDARD.encode(source)}), None)
            .unwrap();
    assert_eq!(list(&result["records"]).len(), 2);
    assert!(invoke(json!({"action":"bbb","confirmed":false}), None).is_err());
}

#[test]
fn session_history_is_bounded_and_does_not_record_payloads() {
    let mut jobs = Jobs::default();
    let ctx = egui::Context::default();
    jobs.action = "report".into();
    for i in 0..12 {
        let (tx, rx) = mpsc::channel();
        jobs.rx = Some(rx);
        jobs.started = Some(std::time::Instant::now());
        tx.send(if i == 11 { Err("example failure".into()) }
            else { Ok(json!({"name":"example data"})) }).unwrap();
        jobs.poll(&ctx);
        assert!(!jobs.busy());
        assert!(jobs.started.is_none());
    }
    assert_eq!(jobs.history.len(), 10);
    assert!(jobs.history[0].contains("Failed"));
    assert!(jobs.history[1].contains("Completed"));
    assert!(jobs.history.iter().all(|line| !line.contains("example")));
    assert_eq!(jobs.report["name"], "example data");
}

#[test]
fn late_reply_even_after_round_trip_cannot_replace_current_properties() {
    let mut jobs = Jobs::default();
    let (send, reply) = std::sync::mpsc::channel();
    jobs.rx = Some(reply);
    jobs.action = "properties".into();
    jobs.props = json!({"records":[{"test":"new"}]});
    jobs.input_generation = 2;
    send.send(Ok(json!({"records":[{"test":"old"}]}))).unwrap();
    assert!(jobs.poll(&egui::Context::default()).is_none());
    assert_eq!(jobs.props["records"][0]["test"], "new");
}
