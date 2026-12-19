//! Local recovery copies, separate from research archives. Opening a copy
//! is explicit. A snapshot never stores an executable, command or approval.
use super::*;
use serde::{Deserialize, Serialize};
use std::{
    fs,
    hash::{Hash, Hasher},
    io::{self, Read, Write},
    path::{Path, PathBuf},
    time::{SystemTime, UNIX_EPOCH},
};

const MAX_BYTES: u64 = 112_000_000;
const KEEP: usize = 6;
const SCHEMA: &str = "oxiranyl-recovery/1";

#[derive(Serialize, Deserialize, Debug, PartialEq, Clone, Copy)]
struct Preferences {
    #[serde(default)]
    layout:crate::analysis_panel::Layout,
    sidebar: bool,
    inspector: bool,
    width: f32,
    enabled: bool,
    #[serde(default)]
    display: view::Display,
}
#[derive(Serialize, Deserialize)]
struct State {
    schema: String,
    system: usize,
    pose: usize,
    trial: usize,
    site: usize,
    edit: usize,
    tab: usize,
    camera: render::Camera,
    workspace: render::Camera,
    style: usize,
    #[serde(default)]
    wire_overlay: bool,
    full: bool,
    focus: bool,
    fit: bool,
    guides: bool,
    overlay: bool,
    layers: bool,
    labels: bool,
    heatmap: bool,
    scope: orientations::Scope,
    density: bool,
    selected: bool,
    cloud: bool,
    opacity: f32,
    center: [f32; 3],
    size: f32,
    file: String,
    record: usize,
    atom: Option<usize>,
}
#[derive(Serialize, Deserialize)]
struct Snapshot {
    state: State,
    pocket: pocket::Pocket,
    sheet: worksheet::Sheet,
    reaction: String,
    source: String,
    draft: Option<study::Wizard>,
    saved: Option<String>,
}

impl State {
    fn valid(&self, d: &Data) -> bool {
        if self.schema != SCHEMA
            || self.system > 4
            || self.style > 4
            || self.tab >= TABS.len()
            || self.site >= 4
            || self.edit >= EDITS.len()
            || self.record > 1_000_000
            || !self.camera.valid()
            || !self.workspace.valid()
            || !(0.0..=1.).contains(&self.opacity)
            || self.file.len() > 1024
            || self.file.contains(['/', '\\', '\0'])
            || !self.center.iter().all(|v| v.abs() <= 100000.)
            || !self.size.is_finite()
        {
            return false;
        }
        match self.system {
            0..=2 => orientations::rows(d, self.system, EDITS[self.edit])
                .get(self.trial)
                .is_some_and(|r| self.pose < r.len()),
            3 => self.pose == 0 && self.trial == 0,
            _ => self.trial == 0,
        }
    }
}

fn read<T: serde::de::DeserializeOwned>(path: &Path, limit: u64) -> Option<T> {
    let m = fs::symlink_metadata(path).ok()?;
    if !m.is_file() || m.len() > limit {
        return None;
    }
    let mut bytes = Vec::new();
    fs::File::open(path)
        .ok()?
        .take(limit + 1)
        .read_to_end(&mut bytes)
        .ok()?;
    if bytes.len() as u64 > limit {
        return None;
    }
    serde_json::from_slice(&bytes).ok()
}

fn now() -> u128 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos()
}

fn atomic(path: &Path, bytes: &[u8]) -> io::Result<()> {
    if bytes.len() as u64 > MAX_BYTES {
        return Err(io::Error::other("Recovery size limit"));
    }
    let dir = path
        .parent()
        .ok_or_else(|| io::Error::other("Missing directory"))?;
    let mut builder = fs::DirBuilder::new();
    let mut options = fs::OpenOptions::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::{DirBuilderExt, OpenOptionsExt};
        builder.mode(0o700);
        options.mode(0o600);
    }
    builder.recursive(true).create(dir)?;
    if !fs::symlink_metadata(dir)?.is_dir() {
        return Err(io::Error::other("Expected recovery folder"));
    }
    let tmp = dir.join(format!(".{}-{}.tmp", std::process::id(), now()));
    let mut f = options.write(true).create_new(true).open(&tmp)?;
    let result = (|| {
        f.write_all(bytes)?;
        f.sync_all()?;
        drop(f);
        fs::rename(&tmp, path)
    })();
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}
struct Recent {
    path: PathBuf,
    kind: usize,
    time: SystemTime,
}
fn recent(dir: &Path) -> Vec<Recent> {
    let mut files: Vec<_> = fs::read_dir(dir)
        .into_iter()
        .flatten()
        .filter_map(|entry| {
            let entry = entry.ok()?;
            if !entry.file_type().ok()?.is_file() {
                return None;
            }
            let name = entry.file_name().into_string().ok()?;
            let (stamp, k) = name
                .strip_prefix("session-")?
                .strip_suffix(".json")?
                .split_once('-')?;
            if stamp.len() < 16 || !stamp.bytes().all(|v| v.is_ascii_digit()) {
                return None;
            }
            let kind = k.parse::<usize>().ok()?;
            if kind > 5 {
                return None;
            }
            Some(Recent {
                path: entry.path(),
                kind,
                time: entry.metadata().ok()?.modified().ok()?,
            })
        })
        .collect();
    files.sort_by_key(|f| std::cmp::Reverse(f.time));
    files
}

#[derive(Default)]
pub struct Recovery {
    dir: Option<PathBuf>,
    prefs: Option<Preferences>,
    pub enabled: bool,
    files: Vec<Recent>,
    current: Option<(usize, PathBuf)>,
    last: Option<u64>,
    next: f64,
    pending: Option<Snapshot>,
    document: Option<(render::Camera, Option<usize>)>,
    pub annotations: Option<pocket::Pocket>,
    confirm: Option<usize>,
    pub resume: bool,
    clear: bool,
}
impl Recovery {
    pub fn new(test: bool) -> Self {
        if test {
            return Self::default();
        }
        let dir = appearance::setting().and_then(|p| Some(p.parent()?.parent()?.join("Recovery")));
        let prefs: Option<Preferences> = dir
            .as_ref()
            .and_then(|p| read(&p.join("layout.json"), 2048));
        let files = dir.as_ref().map_or_else(Vec::new, |p| recent(p));
        Self {
            enabled: prefs.is_none_or(|p| p.enabled),
            resume: !files.is_empty(),
            dir,
            files,
            prefs,
            ..Self::default()
        }
    }
    pub fn restore_display(&self, v:&mut View) {
        self.prefs.map(|p|p.display).unwrap_or_default().apply(v);
    }
    pub fn layout(&self, shell: &mut shell::Shell) -> (bool, bool) {
        if let Some(p) = self.prefs {
            shell.layout=p.layout.bounded();
            shell.width = p.width.clamp(270., 540.);
            return (p.sidebar, p.inspector);
        }
        (true, true)
    }
    pub fn rotate(&mut self) {
        self.current = None;
        self.last = None;
    }
    fn write(&mut self, kind: usize, bytes: &[u8]) -> io::Result<()> {
        let Some(dir) = &self.dir else { return Ok(()) };
        let target = match &self.current {
            Some((k, p)) if *k == kind => p.clone(),
            _ => dir.join(format!("session-{}-{kind}.json", now())),
        };
        atomic(&target, bytes)?;
        self.current = Some((kind, target));
        self.confirm = None;
        self.files = recent(dir);
        for file in self.files.iter().skip(KEEP) {
            fs::remove_file(&file.path)?;
        }
        self.files.truncate(KEEP);
        Ok(())
    }
}

impl App {
    fn view_state(&self) -> State {
        State {
            schema: SCHEMA.into(),
            system: self.system,
            pose: self.pose,
            trial: self.trial,
            site: self.site,
            edit: self.edit,
            tab: self.tab,
            camera: self.v.camera.clone(),
            workspace: self.shell.workspace.clone(),
            style: self.v.style,
            wire_overlay:self.v.wire_overlay,
            full: self.v.full,
            focus: self.v.focus,
            fit: self.v.fit_ligand,
            guides: self.v.guides,
            overlay: self.v.overlay,
            layers: self.v.layers_open,
            labels: if self.system == 4 {
                self.study.labels
            } else {
                self.pocket.active
            },
            heatmap: self.heatmap,
            scope: self.scope,
            density: self.density,
            selected: self.show_selected,
            cloud: self.study.cloud,
            opacity: self.cloud_opacity,
            center: self.jobs.center,
            size: self.jobs.size,
            file: self.file.clone(),
            record: self.record,
            atom: self.selected,
        }
    }
    fn checkpoint(&mut self, force: bool) -> io::Result<()> {
        let Some(dir) = &self.recovery.dir else {
            return Ok(());
        };
        let prefs = Preferences {
            layout:self.shell.layout,
            sidebar: self.sidebar,
            inspector: self.inspector,
            width: self.shell.width,
            enabled: self.recovery.enabled,
            display:self.v.preferred,
        };
        if self.recovery.prefs != Some(prefs) {
            atomic(&dir.join("layout.json"), &serde_json::to_vec(&prefs)?)?;
            self.recovery.prefs = Some(prefs);
        }
        if !prefs.enabled
            || (self.system == 4 && self.study.page == 4 && self.jobs.custom["action"] != "dock")
            || self.recovery.pending.is_some()
            || self.recovery.document.is_some()
            || self.study.preview.active()
            || (self.system == 4 && self.custom.is_none())
        {
            return Ok(());
        }
        let s = self.view_state();
        if !s.valid(&self.d) || !self.sheet.valid() {
            return Err(io::Error::other("Invalid session"));
        }
        let kind = if self.system == 4 && self.study.page == 4 {
            5
        } else {
            self.system
        };
        let annotations = self.recovery.annotations.as_ref().unwrap_or(&self.pocket);
        let mut h = std::collections::hash_map::DefaultHasher::new();
        serde_json::to_writer(HasherWriter(&mut h), &(&s, annotations, &self.sheet))?;
        self.jobs.reaction.hash(&mut h);
        self.source.hash(&mut h);
        if kind == 4 {
            self.study.fingerprint(&mut h);
        }
        if kind == 5 {
            self.v.revision.hash(&mut h);
        }
        let fingerprint = h.finish();
        if !force && self.recovery.last == Some(fingerprint) {
            return Ok(());
        }
        // Do not evict a real recovery copy just because the app was launched.
        if self.recovery.last.is_none()
            && !force
            && self.recovery.next == 0.
            && self.system == 0
            && self.tab == 0
            && self.source == SAMPLE
        {
            self.recovery.last = Some(fingerprint);
            return Ok(());
        }
        let saved = if kind == 5 {
            Some(serde_json::to_string(&self.jobs.custom)?)
        } else {
            None
        };
        let body = serde_json::json!({"state":s,"pocket":annotations,"sheet":self.sheet,"source":self.source,
            "reaction":self.jobs.reaction,"draft":(kind==4).then_some(&self.study),"saved":saved});
        self.recovery.write(kind, &serde_json::to_vec(&body)?)?;
        if force {
            self.recovery.current = None;
        }
        self.recovery.last = Some(fingerprint);
        Ok(())
    }
    pub fn autosave(&mut self, ctx: &egui::Context) {
        if self.recovery.dir.is_none() {
            return;
        }
        let now = ctx.input(|i| i.time);
        if self.recovery.next <= now
            && (!self.jobs.busy() || self.jobs.action == "study_dock")
            && !self.studies_open
            && !ctx.input(|i| i.pointer.any_down())
        {
            if self.checkpoint(false).is_err() {
                self.jobs.status =
                    "Could not save recovery copy. Export your work before closing.".into();
            }
            self.recovery.next = now + 3.;
        }
        ctx.request_repaint_after(std::time::Duration::from_secs(3));
    }
    pub fn finish_recovery(&mut self) {
        if !self.jobs.busy() || self.jobs.action == "study_dock" {
            let _ = self.checkpoint(false);
        }
    }
    fn load_snapshot(&mut self, index: usize) -> Option<()> {
        let file = self.recovery.files.get(index)?;
        let snap: Snapshot = read(&file.path, MAX_BYTES)?;
        let s = &snap.state;
        if !s.valid(&self.d)
            || !snap.sheet.valid()
            || snap.source.len() > 8 * 1024 * 1024
            || snap.reaction.len() > 8 * 1024 * 1024
            || file.kind.min(4) != s.system
        {
            return None;
        }
        let request = match (&snap.saved, &snap.draft, file.kind) {
            (Some(saved), None, 5) if saved.len() <= 64_000_000 => {
                Some(serde_json::json!({"action":"study_restore","saved":saved}))
            }
            (None, Some(w), 4) if (8.0..=32.).contains(&s.size) => Some(w.restore_request()?),
            (None, None, 0..=3) => None,
            _ => return None,
        };
        if request.is_some() && !jobs::extended_reader() {
            return None;
        }
        self.checkpoint(false).ok()?;
        self.recovery.rotate();
        self.studies_open = false;
        self.recovery.resume = false;
        if let Some(job) = request {
            self.recovery.pending = Some(snap);
            self.jobs.submit(job);
        } else {
            self.apply_snapshot(snap);
        }
        Some(())
    }
    pub fn recovery_reply(&mut self, success: bool) {
        let Some(mut snap) = self.recovery.pending.take() else {
            return;
        };
        if !success {
            return;
        }
        if let Some(mut w) = snap.draft.take() {
            w.resume_draft(&self.jobs.custom);
            w.catalog = self.study.catalog.take();
            self.study = w;
            self.jobs.center = snap.state.center;
            self.jobs.size = snap.state.size;
        }
        self.apply_snapshot(snap);
    }
    fn apply_snapshot(&mut self, snap: Snapshot) {
        let s = snap.state;
        self.tab = s.tab;
        self.system = s.system;
        self.edit = s.edit;
        self.draft = s.edit;
        self.site = s.site;
        self.trial = s.trial;
        self.pose = s.pose;
        self.jobs.confirmed = false;
        self.study.approved = false;
        self.study.site_confirmed = false;
        self.cp_check = false;
        self.sterics.clear_selection();
        self.show_field = false;
        self.reference = None;
        self.v.reset();
        self.v.style = s.style;
        self.v.wire_overlay=s.wire_overlay;
        self.v.full = s.full;
        self.v.focus = s.focus;
        self.v.fit_ligand = s.fit;
        self.v.camera = s.camera;
        self.v.layers_open = s.layers;
        self.v.guides = s.guides;
        self.v.overlay = s.overlay && self.system != 4;
        self.show_selected = s.selected;
        self.density = s.density;
        self.scope = s.scope;
        self.cloud_opacity = s.opacity;
        self.heatmap = s.heatmap && self.system < 3;
        self.pocket = Default::default();
        self.pocket.active = s.labels;
        if self.system == 4 {
            let count = list(&self.jobs.custom["poses"]).len();
            self.pose = self.pose.min(count.saturating_sub(1));
            self.study.cloud = s.cloud && count > 0;
            self.study.labels = s.labels && count > 0;
            self.pocket.active = self.study.labels;
        }
        // A stale overlay or transient preview must never carry into another study.
        self.v.stack = Default::default();
        self.v.revision += 1;
        self.recovery.annotations = Some(snap.pocket);
        self.sheet = snap.sheet;
        self.jobs.reaction = snap.reaction;
        self.jobs.scheme = J::Null;
        self.jobs.status =
            "Recovered local copy. Review inputs again before running a study.".into();
        self.file_error = None;
        if self.file != s.file || self.source != snap.source || self.record != s.record {
            self.request_file(s.file, snap.source, s.record);
        }
        self.recovery.document = Some((s.workspace, s.atom));
        self.restore_document_view();
    }
    pub fn restore_document_view(&mut self) {
        if !self.jobs.busy() {
            if let Some((camera, atom)) = self.recovery.document.take() {
                if self.file_error.is_none() {
                    self.shell.workspace = camera;
                    self.selected = atom.filter(|&i| i < self.records[self.record].xyz.len());
                }
            }
        }
    }
    pub fn recovery_panel(&mut self, ui: &mut Ui) {
        ui.heading("Local recovery");
        small(ui,"Up to six local copies include input text and worksheet rows. Only public or synthetic data belongs here. Export results separately.");
        ui.horizontal_wrapped(|ui| {
            if ui
                .checkbox(&mut self.recovery.enabled, "Autosave")
                .changed()
            {
                self.recovery.next = 0.;
                if self.checkpoint(false).is_err() {
                    self.jobs.status = "Could not save preference.".into();
                }
            }
            if ui
                .add_enabled(
                    self.recovery.enabled && !self.jobs.busy(),
                    egui::Button::new("Save copy"),
                )
                .clicked()
            {
                self.recovery.confirm = None;
                self.recovery.rotate();
                self.jobs.status =
                    if self.checkpoint(true).is_ok() && self.recovery.current.is_some() {
                        "Saved local recovery copy."
                    } else {
                        "Could not save this view. Finish loading or close any active preview."
                    }
                    .into();
            }
            if !self.recovery.files.is_empty() && ui.button("Clear copies…").clicked() {
                self.recovery.clear = true;
            }
        });
        if self.recovery.clear {
            ui.horizontal(|ui| {
                if ui.button("Delete recovery copies").clicked() {
                    let failed = self
                        .recovery
                        .files
                        .iter()
                        .any(|f| fs::remove_file(&f.path).is_err());
                    if let Some(dir) = &self.recovery.dir {
                        self.recovery.files = recent(dir);
                    }
                    self.recovery.current = None;
                    self.recovery.confirm = None;
                    self.recovery.clear = false;
                    self.recovery.resume = !self.recovery.files.is_empty();
                    if failed {
                        self.jobs.status = "Could not delete all recovery copies.".into();
                    }
                }
                if ui.button("Cancel").clicked() {
                    self.recovery.clear = false;
                }
            });
        }
        let mut open = None;
        for (i, f) in self.recovery.files.iter().enumerate() {
            let age = f.time.elapsed().unwrap_or_default().as_secs() / 60;
            let name = match f.kind {
                4 => "Study draft",
                5 => "Local results",
                k => SYSTEMS[k],
            };
            let label = format!(
                "{name}   ·   {}",
                if age == 0 {
                    "Just now".to_string()
                } else {
                    format!("{age} min ago")
                }
            );
            if ui
                .add_enabled(!self.jobs.busy(), egui::Button::new(label))
                .clicked()
            {
                self.recovery.confirm = Some(i);
            }
            if self.recovery.confirm == Some(i) {
                small(
                    ui,
                    "Replace the current view, molecule and worksheet with this copy?",
                );
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(!self.jobs.busy(), egui::Button::new("Resume"))
                        .clicked()
                    {
                        open = Some(i);
                    }
                    if ui.button("Cancel").clicked() {
                        self.recovery.confirm = None;
                    }
                });
            }
        }
        if let Some(i) = open {
            self.recovery.confirm = None;
            if self.load_snapshot(i).is_none() {
                self.jobs.status =
                    "Recovery copy unavailable or incompatible. The current view is unchanged."
                        .into();
            }
        }
        ui.separator();
        ui.heading("Saved studies");
    }
}

// Hash small display settings without allocating a second JSON document.
struct HasherWriter<'a>(&'a mut std::collections::hash_map::DefaultHasher);
impl Write for HasherWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.write(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl App {
    // Used only by the explicit --check-083 application regression. Refuse
    // to write anywhere except a brand-new folder in the test directory.
    pub fn check_recovery(&mut self) {
        assert!(self.capture.is_some() && self.recovery.dir.is_none());
        let dir = PathBuf::from("synthetic-recovery");
        fs::create_dir(&dir).unwrap();
        self.recovery = Recovery {
            enabled: true,
            dir: Some(dir.clone()),
            ..Default::default()
        };
        self.checkpoint(true).unwrap();
        let files = recent(&dir);
        assert_eq!(files.len(), 1);
        self.recovery = Recovery {
            files,
            ..Default::default()
        };
        self.v.reset();
        self.pose = 0;
        self.load_snapshot(0).expect("recover the synthetic result");
        assert_eq!(self.jobs.action, "study_restore");
    }
}

#[test]
fn rotation_scale_and_clipping_survive_serialization() {
    let mut c = render::Camera {
        rot: glam::Quat::from_rotation_z(1.25),
        pan: egui::vec2(-33., 47.),
        zoom: 3.4,
        clip: -1.55,
        section: 1,
        surface: 0.31,
        shadow: 0.88,
        ..Default::default()
    };
    assert!(c.valid());
    let other: render::Camera = serde_json::from_slice(&serde_json::to_vec(&c).unwrap()).unwrap();
    assert_eq!(c, other);
    c.rot = glam::Quat::from_xyzw(1., 1., 1., 1.);
    assert!(!c.valid());
    c.rot = glam::Quat::IDENTITY;
    c.section = 99;
    assert!(!c.valid());
}
#[test]
fn local_copies_are_private_bounded_and_read_with_limits() {
    let dir = std::env::temp_dir().join(format!("oxiranyl-{}-{}", std::process::id(), now()));
    fs::create_dir(&dir).unwrap();
    let mut r = Recovery {
        dir: Some(dir.clone()),
        ..Default::default()
    };
    for i in 0..KEEP + 2 {
        r.rotate();
        r.write(i % 4, b"123").unwrap();
    }
    assert_eq!(recent(&dir).len(), KEEP);
    let path = &r.files[0].path;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(fs::metadata(path).unwrap().permissions().mode() & 0o077, 0);
    }
    assert_eq!(read::<usize>(path, 2), None);
    assert_eq!(read::<usize>(path, 3), Some(123));
    atomic(path, b"17").unwrap();
    assert_eq!(read::<usize>(path, 3), Some(17));
    for file in recent(&dir) {
        fs::remove_file(file.path).unwrap();
    }
    fs::remove_dir(dir).unwrap();
}

#[test]
fn layout_preserves_only_explicit_layer_choices_and_accepts_older_files() {
    let legacy = serde_json::json!({"width":315.,"sidebar":true,"inspector":false,"enabled":false});
    let mut p: Preferences = serde_json::from_value(legacy).unwrap();
    assert_eq!(p.display, view::Display::default());
    assert_eq!(serde_json::to_value(p.display).unwrap()["style"], 1);
    for style in [0, 1, 2, 3, 4] {
        p.display=serde_json::from_value(serde_json::json!({"style":style,"overlay":true,
            "opacity":[0.31,0.5,0.87],"tones":[1,2,0],"wire_width":0.11,"wire_radius":5.5,"wire_extras":true})).unwrap();
        assert!(p.display.valid());
        let copy: Preferences = serde_json::from_slice(&serde_json::to_vec(&p).unwrap()).unwrap();
        assert_eq!(copy, p);
    }
    for bad in [
        serde_json::json!({"style":8,"overlay":false,"opacity":[0,1,1],"tones":[0,0,0]}),
        serde_json::json!({"style":1,"overlay":true,"opacity":[0,-1,1],"tones":[0,1,0]}),
    ] {
        assert!(!serde_json::from_value::<view::Display>(bad)
            .unwrap()
            .valid());
    }
}
