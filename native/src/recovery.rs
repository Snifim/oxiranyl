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
    layout: crate::analysis_panel::Layout,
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
#[derive(Serialize)]
struct CheckpointData<'a> {
    state: &'a State,
    pocket: &'a pocket::Pocket,
    sheet: &'a worksheet::Sheet,
    source: &'a str,
    reaction: &'a str,
    draft: Option<&'a study::Wizard>,
    saved: Option<&'a str>,
}

struct Bounded(Vec<u8>);
impl Write for Bounded {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if data.len() > MAX_BYTES as usize - self.0.len() {
            return Err(io::Error::other("Recovery size limit"));
        }
        self.0.extend_from_slice(data);
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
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

pub(crate) fn atomic(path: &Path, bytes: &[u8]) -> io::Result<()> {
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
        fs::rename(&tmp, path)?;
        #[cfg(unix)]
        fs::File::open(dir)?.sync_all()?;
        Ok(())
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

enum Pending {
    Preview(Box<Snapshot>, Option<J>, bool),
    Study(Box<Snapshot>, Option<document::Prepared>, bool),
}

#[derive(Debug, PartialEq)]
enum Checkpoint {
    Saved,
    SavedCleanupPending,
    Skipped,
}

fn message(outcome: io::Result<Checkpoint>) -> &'static str {
    match outcome {
        Ok(Checkpoint::Saved) => "Saved local recovery copy.",
        Ok(Checkpoint::SavedCleanupPending) => {
            "Saved recovery copy. Some older copies could not be removed."
        }
        Ok(Checkpoint::Skipped) => {
            "Copy skipped. Enable autosave and finish loading or close any preview."
        }
        Err(_) => "Could not write recovery copy. Check available storage and permissions.",
    }
}

type SavedCopy = (Checkpoint, Vec<Recent>, Option<(usize, PathBuf)>, u64);

#[derive(Default)]
pub struct Recovery {
    writer: Option<std::thread::JoinHandle<io::Result<SavedCopy>>>,
    dir: Option<PathBuf>,
    prefs: Option<Preferences>,
    pub enabled: bool,
    files: Vec<Recent>,
    current: Option<(usize, PathBuf)>,
    last: Option<u64>,
    next: f64,
    pending: Option<Pending>,
    cancel_requested: bool,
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
    pub fn restore_display(&self, v: &mut View) {
        self.prefs.map(|p| p.display).unwrap_or_default().apply(v);
    }
    pub fn layout(&self, shell: &mut shell::Shell) -> (bool, bool) {
        if let Some(p) = self.prefs {
            shell.layout = p.layout.bounded();
            shell.width = p.width.clamp(270., 540.);
            return (p.sidebar, p.inspector);
        }
        (true, true)
    }
    fn drain(&mut self) -> io::Result<()> {
        if let Some(handle) = self.writer.take() {
            let (_, files, current, fingerprint) = handle
                .join()
                .map_err(|_| io::Error::other("Recovery writer interrupted"))??;
            self.files = files;
            self.current = current;
            self.last = Some(fingerprint);
            self.confirm = None;
        }
        Ok(())
    }

    // One in-flight write. Later automatic saves sample the newest revision
    // instead of retaining a backlog of complete studies.
    fn schedule(&mut self, kind: usize, data: Vec<u8>, fingerprint: u64) -> io::Result<()> {
        if self.writer.is_some() {
            return Err(io::Error::other("Recovery write pending"));
        }
        let dir = self.dir.clone();
        let current = self.current.clone();
        self.writer = Some(std::thread::Builder::new().name("Recovery".into()).spawn(
            move || {
                let mut target = Recovery {
                    dir,
                    current,
                    ..Default::default()
                };
                let saved = target.write(kind, &data, false)?;
                Ok((saved, target.files, target.current, fingerprint))
            },
        )?);
        Ok(())
    }
    pub fn rotate(&mut self) -> io::Result<()> {
        let outcome = self.drain();
        self.current = None;
        self.last = None;
        outcome
    }
    fn write(&mut self, kind: usize, bytes: &[u8], manual: bool) -> io::Result<Checkpoint> {
        let Some(dir) = &self.dir else {
            return Ok(Checkpoint::Skipped);
        };
        if bytes.len() as u64 > MAX_BYTES {
            return Err(io::Error::other("Recovery size limit"));
        }
        let target = match &self.current {
            Some((k, p)) if !manual && *k == kind => p.clone(),
            _ => dir.join(format!("session-{}-{kind}.json", now())),
        };
        atomic(&target, bytes)?;
        self.current = (!manual).then(|| (kind, target.clone()));
        self.confirm = None;
        self.files = recent(dir);
        // Preserve the new copy even on coarse timestamps or after a clock change.
        self.files.sort_by_key(|f| f.path != target);
        let mut cleanup = false;
        for file in self.files.iter().skip(KEEP) {
            cleanup |= fs::remove_file(&file.path).is_err();
        }
        if cleanup {
            self.files = recent(dir);
            return Ok(Checkpoint::SavedCleanupPending);
        }
        self.files.truncate(KEEP);
        Ok(Checkpoint::Saved)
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
            wire_overlay: self.v.wire_overlay,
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
    fn checkpoint(&mut self, force: bool) -> io::Result<Checkpoint> {
        self.recovery.drain()?;
        self.save_checkpoint(force, false)
    }
    fn save_checkpoint(&mut self, force: bool, background: bool) -> io::Result<Checkpoint> {
        let Some(dir) = &self.recovery.dir else {
            return Ok(Checkpoint::Skipped);
        };
        let prefs = Preferences {
            layout: self.shell.layout,
            sidebar: self.sidebar,
            inspector: self.inspector,
            width: self.shell.width,
            enabled: self.recovery.enabled,
            display: self.v.preferred,
        };
        if self.recovery.prefs != Some(prefs) {
            atomic(&dir.join("layout.json"), &serde_json::to_vec(&prefs)?)?;
            self.recovery.prefs = Some(prefs);
        }
        if !prefs.enabled
            || (self.system == 4 && self.study.page == 4 && self.jobs.custom["action"] != "dock")
            || self.recovery.pending.is_some()
            || self.study.preview.active()
            || self.editor.active()
            || (self.system == 4 && self.custom.is_none())
        {
            return Ok(Checkpoint::Skipped);
        }
        let s = self.view_state();
        if !s.valid(&self.d)
            || !self.sheet.valid()
            || self
                .records
                .get(s.record)
                .is_none_or(|m| m.xyz.is_empty() || s.atom.is_some_and(|i| i >= m.xyz.len()))
            || self.source.len() > 8 * 1024 * 1024
            || self.jobs.reaction.len() > 8 * 1024 * 1024
        {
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
            return Ok(Checkpoint::Skipped);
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
            return Ok(Checkpoint::Skipped);
        }
        let saved = if kind == 5 {
            Some(
                String::from_utf8(study::encode_archive(&self.jobs.custom)?)
                    .map_err(io::Error::other)?,
            )
        } else {
            None
        };
        let body = CheckpointData {
            state: &s,
            pocket: annotations,
            sheet: &self.sheet,
            source: &self.source,
            reaction: &self.jobs.reaction,
            draft: (kind == 4).then_some(&self.study),
            saved: saved.as_deref(),
        };
        let mut buf = Bounded(Vec::new());
        serde_json::to_writer(&mut buf, &body)?;
        if background {
            self.recovery.schedule(kind, buf.0, fingerprint)?;
            return Ok(Checkpoint::Skipped);
        }
        let outcome = self.recovery.write(kind, &buf.0, force)?;
        self.recovery.last = Some(fingerprint);
        Ok(outcome)
    }
    pub fn autosave(&mut self, ctx: &egui::Context) {
        if self.recovery.dir.is_none() {
            return;
        }
        if let Some(handle) = &self.recovery.writer {
            if !handle.is_finished() {
                ctx.request_repaint_after(std::time::Duration::from_millis(100));
                return;
            }
            if self.recovery.drain().is_err() {
                self.jobs.status = "Recovery write failed. Export your work before closing.".into();
            }
        }
        let now = ctx.input(|i| i.time);
        if self.recovery.next <= now
            && (!self.jobs.busy() || self.jobs.action == "study_dock")
            && !self.studies_open
            && !ctx.input(|i| i.pointer.any_down())
        {
            if self.save_checkpoint(false, true).is_err() {
                self.jobs.status =
                    "Could not save recovery copy. Export your work before closing.".into();
            }
            self.recovery.next = now + 3.;
        }
        ctx.request_repaint_after(std::time::Duration::from_secs(3));
    }
    pub fn finish_recovery(&mut self) {
        let _ = self.recovery.drain();
        if !self.jobs.busy() || self.jobs.action == "study_dock" {
            let _ = self.checkpoint(false);
        }
    }
    fn load_snapshot(&mut self, index: usize) -> Option<()> {
        if self.jobs.busy() || self.recovery.pending.is_some() || self.recovery.writer.is_some() {
            return None;
        }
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
            (Some(saved), None, 5) if saved.len() <= study::ARCHIVE_BYTES => {
                Some(serde_json::json!({"action":"study_restore","saved":saved}))
            }
            (None, Some(w), 4) if (8.0..=32.).contains(&s.size) => Some(w.restore_request()?),
            (None, None, 0..=3) => None,
            _ => return None,
        };
        if request.is_some() && !jobs::extended_reader() {
            return None;
        }
        let approved = self.jobs.confirmed;
        if self.file == s.file && self.source == snap.source && self.record == s.record {
            let m = self.records.get(s.record)?;
            if m.xyz.is_empty() || s.atom.is_some_and(|i| i >= m.xyz.len()) {
                return None;
            }
            self.stage_recovery(snap, None, request, approved)
        } else if self.jobs.preview_file(&s.file, &snap.source, s.record) {
            self.recovery.pending = Some(Pending::Preview(Box::new(snap), request, approved));
            self.jobs.status = "Checking recovery document…".into();
            Some(())
        } else {
            let doc =
                document::Prepared::parse(&s.file, &snap.source, s.record, s.atom, None).ok()?;
            self.stage_recovery(snap, Some(doc), request, approved)
        }
    }
    pub fn recovery_progress(&mut self, ctx: &egui::Context) {
        if self.recovery.pending.is_none() {
            return;
        }
        let mut cancel = false;
        let dialog = egui::Modal::new(egui::Id::new("recovery-progress")).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(if self.recovery.cancel_requested {
                    "Discarding recovery…"
                } else {
                    "Checking recovery copy…"
                });
            });
            if !self.recovery.cancel_requested {
                cancel = ui.button("Cancel").clicked();
            }
        });
        self.recovery.cancel_requested |= cancel || dialog.should_close();
    }
    fn discard_recovery(&mut self, approved: bool) -> bool {
        if !std::mem::take(&mut self.recovery.cancel_requested) {
            return false;
        }
        self.jobs.confirmed = approved;
        self.jobs.status = "Recovery canceled. Your session is unchanged.".into();
        true
    }
    fn recovery_error(&mut self, approved: bool) {
        self.jobs.confirmed = approved;
        self.jobs.status =
            "Recovery failed. The current view, molecule and worksheet are unchanged.".into();
    }
    pub fn finish_recovery_preview(&mut self, ctx: &egui::Context) -> bool {
        if !matches!(self.recovery.pending, Some(Pending::Preview(..))) {
            return false;
        }
        let Some(Pending::Preview(snap, request, approved)) = self.recovery.pending.take() else {
            return false;
        };
        let s = &snap.state;
        let info = self.jobs.preview.take();
        if self.discard_recovery(approved) {
            return true;
        }
        let doc =
            document::Prepared::parse(&s.file, &snap.source, s.record, s.atom, Some((ctx, info)));
        if doc
            .ok()
            .and_then(|d| self.stage_recovery(*snap, Some(d), request, approved))
            .is_none()
        {
            self.recovery_error(approved);
        }
        true
    }
    fn stage_recovery(
        &mut self,
        snap: Snapshot,
        doc: Option<document::Prepared>,
        request: Option<J>,
        approved: bool,
    ) -> Option<()> {
        if let Some(job) = request {
            self.recovery.pending = Some(Pending::Study(Box::new(snap), doc, approved));
            self.jobs.submit(job);
        } else {
            self.checkpoint(false).ok()?;
            self.commit_snapshot(snap, doc);
        }
        Some(())
    }
    pub fn recovery_waits_for_study(&self) -> bool {
        matches!(self.recovery.pending, Some(Pending::Study(..)))
    }
    pub fn recovery_reply(&mut self, action: &str, data: J) {
        let Some(Pending::Study(snap, doc, approved)) = self.recovery.pending.take() else {
            return;
        };
        if self.discard_recovery(approved) {
            return;
        }
        let valid = if snap.saved.is_some() {
            action == "study_restore"
                && data["action"] == "dock"
                && data["poses"].is_array()
                && snap.state.pose < list(&data["poses"]).len().max(1)
                && !list(&data["model"]["rows"]).is_empty()
                && snap
                    .saved
                    .as_deref()
                    .and_then(|s| serde_json::from_str::<J>(s).ok())
                    .is_some_and(|saved| {
                        saved["outputSHA256"] == data["outputSHA256"]
                            && saved["archiveSHA256"] == data["archiveSHA256"]
                    })
        } else {
            action == "study_structure"
                && data["action"] == "structure"
                && !list(&data["rows"]).is_empty()
                && snap.state.pose == 0
        };
        if !valid || self.checkpoint(false).is_err() {
            self.recovery_error(approved);
            return;
        }
        self.study_reply(action, data);
        self.commit_snapshot(*snap, doc);
    }
    pub(super) fn rotate_recovery(&mut self) {
        if self.recovery.rotate().is_err() {
            self.jobs.status =
                "The last recovery write failed. Check your previous saved copy.".into();
        }
    }
    fn commit_snapshot(&mut self, mut snap: Snapshot, doc: Option<document::Prepared>) {
        self.rotate_recovery();
        self.studies_open = false;
        self.recovery.resume = false;
        if let Some(doc) = doc {
            self.install_document(
                std::mem::take(&mut snap.state.file),
                std::mem::take(&mut snap.source),
                snap.state.record,
                doc,
            );
        } else {
            self.editor = Default::default();
            self.document.reveal_original();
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
        self.v.wire_overlay = s.wire_overlay;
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
        self.shell.workspace = s.workspace;
        self.selected = s.atom;
    }
    pub fn recovery_panel(&mut self, ui: &mut Ui) {
        if self.recovery.writer.is_some() {
            ui.spinner();
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
            return;
        }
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
                self.jobs.status = message(self.checkpoint(true)).into();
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
        assert_eq!(message(self.checkpoint(true)), "Saved local recovery copy.");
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
        r.rotate().unwrap();
        r.write(i % 4, b"123", true).unwrap();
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

#[test]
fn busy_writer_never_accepts_a_second_snapshot() {
    let (resume, pause) = std::sync::mpsc::channel();
    let mut r = Recovery {
        writer: Some(std::thread::spawn(move || {
            pause.recv().unwrap();
            Err(io::Error::other("simulated storage failure"))
        })),
        ..Default::default()
    };
    assert!(r.schedule(1, Vec::new(), 7).is_err());
    assert!(r.last.is_none());
    resume.send(()).unwrap();
    assert!(r.rotate().is_err());
    assert!(r.last.is_none() && r.writer.is_none());
}

#[test]
fn autosave_commits_only_completed_writes_and_preserves_prior_copy() {
    let dir = std::env::temp_dir().join(format!("writer-{}-{}", std::process::id(), now()));
    fs::create_dir(&dir).unwrap();
    let mut r = Recovery {
        dir: Some(dir.clone()),
        ..Default::default()
    };
    r.schedule(0, b"first".to_vec(), 1).unwrap();
    assert!(r.schedule(0, b"later".to_vec(), 2).is_err());
    assert!(r.last.is_none());
    r.drain().unwrap();
    let target = r.current.clone().unwrap();
    assert_eq!(r.last, Some(1));
    r.dir = Some(target.1.clone());
    r.schedule(1, b"unwritable".to_vec(), 3).unwrap();
    assert!(r.drain().is_err());
    assert_eq!(r.last, Some(1));
    assert_eq!(fs::read(&target.1).unwrap(), b"first");
    r.dir = Some(target.1.clone());
    r.schedule(1, b"unwritable".to_vec(), 3).unwrap();
    assert!(r.rotate().is_err());
    assert_eq!(fs::read(&target.1).unwrap(), b"first");
    r.dir = Some(dir.clone());
    r.current = Some(target.clone());
    r.schedule(0, b"second".to_vec(), 4).unwrap();
    r.rotate().unwrap();
    assert_eq!(fs::read(&target.1).unwrap(), b"second");
    assert!(r.writer.is_none() && r.current.is_none() && r.last.is_none());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn manual_copies_do_not_consume_autosave_or_rotate_on_failure() {
    let dir = std::env::temp_dir().join(format!("manual-{}-{}", std::process::id(), now()));
    fs::create_dir(&dir).unwrap();
    let mut r = Recovery {
        dir: Some(dir.clone()),
        ..Default::default()
    };
    for _ in 0..KEEP {
        assert_eq!(
            message(r.write(0, b"copy", true)),
            "Saved local recovery copy."
        );
    }
    assert!(r.current.is_none());
    r.write(0, b"active", false).unwrap();
    let target = r.current.clone().unwrap();
    assert_eq!(recent(&dir).len(), KEEP);
    let bad = dir.join("unwritable");
    fs::write(&bad, b"regular file").unwrap();
    r.dir = Some(bad.clone());
    assert!(message(r.write(0, b"fail", true)).starts_with("Could not write"));
    r.dir = None;
    assert!(message(r.write(0, b"skip", true)).starts_with("Copy skipped"));
    assert_eq!(r.current, Some(target.clone()));
    r.dir = Some(dir.clone());
    r.write(0, b"updated", false).unwrap();
    assert_eq!(fs::read(target.1).unwrap(), b"updated");
    assert_eq!(recent(&dir).len(), KEEP);
    for f in recent(&dir) {
        fs::remove_file(f.path).unwrap();
    }
    fs::remove_file(bad).unwrap();
    fs::remove_dir(dir).unwrap();
}

impl App {
    pub fn exercise_snapshot(&mut self) {
        assert!(self.capture.is_some() && self.recovery.dir.is_none());
        let dir = PathBuf::from("synthetic-recovery");
        fs::create_dir(&dir).unwrap();
        self.recovery = Recovery {
            dir: Some(dir.clone()),
            enabled: true,
            ..Default::default()
        };
        self.tab = 1;
        self.load_record(
            "pair.sdf".into(),
            include_str!("../../examples/pair.sdf").into(),
            1,
        );
        self.selected = Some(1);
        self.shell.workspace.zoom = 1.75;
        self.sheet.practice(&mut self.jobs);
        assert_eq!(self.checkpoint(true).unwrap(), Checkpoint::Saved);
        let path = self.recovery.files[0].path.clone();
        let snap: Snapshot = read(&path, MAX_BYTES).unwrap();
        self.load(
            "Synthetic.mol".into(),
            include_str!("../../examples/synthetic.mol").into(),
        );
        self.sheet = Default::default();
        self.shell.workspace.zoom = 2.5;
        self.selected = Some(0);
        self.tab = 3;
        let previous =
            serde_json::to_value((self.view_state(), &self.sheet, &self.source)).unwrap();
        self.recovery.pending = Some(Pending::Preview(Box::new(snap), None, false));
        self.jobs.preview = J::Null;
        assert!(self.finish_recovery_preview(&egui::Context::default()));
        assert_eq!(
            previous,
            serde_json::to_value((self.view_state(), &self.sheet, &self.source)).unwrap()
        );
        assert!(self.recovery.pending.is_none());
        let mut snap: Snapshot = read(&path, MAX_BYTES).unwrap();
        let doc =
            document::Prepared::parse(&snap.state.file, &snap.source, 1, Some(1), None).unwrap();
        snap.saved = Some("{}".into());
        self.recovery.pending = Some(Pending::Study(Box::new(snap), Some(doc), true));
        self.recovery_reply("study_restore", J::Null);
        assert_eq!(
            previous,
            serde_json::to_value((self.view_state(), &self.sheet, &self.source)).unwrap()
        );
        assert!(self.jobs.confirmed);
        let snap: Snapshot = read(&path, MAX_BYTES).unwrap();
        self.recovery.pending = Some(Pending::Preview(Box::new(snap), None, false));
        self.recovery.cancel_requested = true;
        assert!(self.finish_recovery_preview(&egui::Context::default()));
        assert!(self.jobs.status.contains("canceled"));
        assert_eq!(
            previous,
            serde_json::to_value((self.view_state(), &self.sheet, &self.source)).unwrap()
        );
        self.load_snapshot(0).unwrap();
    }
    pub fn check_snapshot(&mut self) {
        assert_eq!(self.record, 1, "{}", self.jobs.status);
        assert_eq!(self.selected, Some(1));
        assert_eq!(self.shell.workspace.zoom, 1.75);
        assert_eq!(self.file, "pair.sdf");
        assert_eq!(self.tab, 1);
        assert_eq!(
            serde_json::to_value(&self.sheet).unwrap(),
            serde_json::from_str::<J>(include_str!("../../examples/worksheet/practice.json"))
                .unwrap()
        );
        self.recovery = Recovery::default();
        println!("Recovery preserved the prior session on failure and restored record 2, atom 2, camera and worksheet on success");
    }
}
