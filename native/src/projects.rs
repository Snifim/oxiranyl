//! Registry requests never share the docking reply queue. The worker owns all disk paths.
use super::*;
use serde_json::json;
mod research;
mod creation;
type ProjectResult = (Result<J, String>, Option<creation::Receipt>);
mod backups;
mod catalog;
mod study_report;
mod campaign;
mod evidence;
mod overview;
use std::sync::mpsc;

fn same_destination(open:&str, now:&str, target:&J)->bool {
    open==now && (target.is_null() || target.as_str()==Some(now))
}
#[test]
fn delayed_attach_requires_the_original_destination(){
    let a=json!("state-a");
    assert!(same_destination("state-a","state-a",&a));
    assert!(!same_destination("state-a","state-b",&a));
    assert!(!same_destination("state-b","state-b",&a));
    assert!(!same_destination("state-a","state-b",&J::Null));
    assert!(same_destination("","",&J::Null));
}
fn can_keep(system:usize,page:usize,pose:usize,unready:bool,archive:&J)->bool {
    system==4 && page==4 && !unready && archive["schema"]=="oxiranyl-mac-study/3"
        && archive["inputs"].is_object() && pose<list(&archive["poses"]).len()
}
#[test]
fn cached_archive_cannot_be_mistaken_for_an_example_or_preview(){
    let a=json!({"schema":"oxiranyl-mac-study/3","inputs":{},"poses":[{}]});
    assert!(can_keep(4,4,0,false,&a));
    for (system,page,pose,unready) in [(2,4,0,false),(4,1,0,false),(4,4,1,false),(4,4,0,true)]{
        assert!(!can_keep(system,page,pose,unready,&a));
    }
}

#[derive(Default)]
pub(crate) struct Projects {
    data: J,
    pub(crate) origin: J,
    origin_label: String,
    research: research::Analysis,
    backups: backups::Registry,
    study_reply: J,
    campaign: campaign::Campaign,
    overview: overview::Desk,
    cancel: Option<jobs::Cancel>,
    confirm: J,
    manage: bool,
    rx: Option<mpsc::Receiver<ProjectResult>>,
    status: String,
    selected: String,
    compare: String,
    compare_search: String,
    search: String,
    project_search: String,
    new_name: String,
    smi: String,
    page: usize,
    draft: J,
    annotation: J,
    measurement: J,
    preview: J,
    pending: J,
    prepared: Option<document::Prepared>,
    recovery: J,
    archived: bool,
}

fn val(v: &J) -> &str {
    v.as_str().unwrap_or("")
}
fn number(v: &J) -> String {
    if let Some(n) = v.as_i64() {
        n.to_string()
    } else {
        v.as_f64().map_or("—".into(), |n| format!("{n:.3}"))
    }
}
fn pose_identity(r:&J) -> Option<String> {
    let origin=&r["poseSource"];
    if r["op"]!="pose" || !origin.is_object() {return None;}
    let state=list(&r["current"]["states"]).iter().find(|s|s["id"]==origin["state"])?;
    Some(format!("{}   ·   State {}\nStudy {}\nStart {}   ·   Run {}   ·   Pose {}",
        val(&state["name"]),val(&origin["state"]),val(&origin["study"]),origin["start"],origin["run"],origin["rank"]))
}
fn short(v: &J) -> String {
    val(v).chars().take(8).collect()
}
fn field(ui: &mut Ui, data: &mut J, key: &str, label: &str, wide: bool) {
    let width = if wide {
        ui.available_width()
    } else {
        ui.max_rect().width().clamp(100., 190.)
    };
    ui.allocate_ui_with_layout(
        egui::vec2(width, 58.),
        egui::Layout::top_down(egui::Align::Min),
        |ui| {
            let mut s = val(&data[key]).to_owned();
            let heading = ui.weak(label);
            let edit = if wide {
                egui::TextEdit::multiline(&mut s).desired_rows(2)
            } else {
                egui::TextEdit::singleline(&mut s)
            };
            let response = ui
                .add(
                    edit.hint_text(label)
                        .id_salt((ui.id(), key))
                        .desired_width(width),
                )
                .labelled_by(heading.id);
            if response.changed() {
                data[key] = s.into();
            }
        },
    );
}
fn matches_state(s: &J, q: &str) -> bool {
    q.is_empty()
        || [
            "id",
            "compound",
            "name",
            "series",
            "lab",
            "tags",
            "canonical",
            "notes",
            "filename",
        ]
        .iter()
        .any(|k| val(&s[*k]).to_lowercase().contains(q))
        || val(&s["properties"]["formula"]).to_lowercase().contains(q)
}

impl Projects {
    // App-only layout regression uses in-memory display fixtures and no project database.
    pub(crate) fn sample_page(&mut self, page: usize) {
        if page == 0 {
            self.accept(json!({"op":"catalog","catalog":[{"id":"demo","name":"Layout control","count":2,"rev":1}],
                "current":{"id":"demo","name":"Layout control","rev":1,
                    "states":[{"id":"alpha","name":"Ethanol","filename":"practice.sdf","canonical":"CCO",
                        "binding":{"record":0},"properties":{"formula":"C2H6O"}},
                        {"id":"bravo","name":"Methanol","filename":"practice.sdf","canonical":"CO",
                        "binding":{"record":1},"properties":{"formula":"CH4O"}}],
                    "results":[],"assays":[]}}));
            self.compare = "bravo".into();
        }
        self.page = page;
        if page == 2 {
            self.data["current"]["results"] = json!([{
                "id":"demo-index","state":"alpha","kind":"evidence","created":"Layout example",
                "summary":{"key":"Synthetic display fixture","run":1,"rank":2,"complete":3,"runs":[
                    {"temperature":298,"seed":42,"status":"Recorded","samples":51,"late":5},
                    {"temperature":298,"seed":43,"status":"Review flags","samples":51,"late":5,
                     "flags":["Mean temperature outside ±5 K"]},
                    {"temperature":350,"seed":42,"status":"Incomplete diagnostics","samples":51,"late":1,
                     "flags":["Late NPT unavailable · 1 of 5 required readings saved"]},
                    {"temperature":350,"seed":43,"status":"Pending"}]}}]);
            let mut saved = self.data["current"]["results"][0]["summary"].clone();
            saved["revision"] = "2ca841ba".into();
            saved["created"] = "Synthetic example".into();
            saved["historical"] = false.into();
            saved["imported"] = false.into();
            saved["usage"] =
                json!({"view":true,"resume":false,"compare":false,"reason":"Incomplete schedule"});
            self.data["current"]["states"][0]["binding"]["sourceSHA256"] = "a".repeat(64).into();
            self.data["current"]["states"][0]["original"] = "b".repeat(64).into();
            self.study_reply = json!({"document":"Layout only","studyReport":{
                "schema":"oxiranyl-study-report/1","project":"demo","state":"alpha","rev":1,
                "source":"a".repeat(64),"original":"b".repeat(64),"record":1,
                "counts":{"archives":1,"poses":2,"linkedPoses":1,"batches":1,"revisions":1},
                "archives":[{"id":"example","imported":false,"archive":"75da37e8","receptor":"5fa03992","attempts":[
                    {"run":1,"seed":17,"status":"complete","count":2}],
                    "poses":[{"id":"1.1","run":1,"rank":1,"score":-0.5,"batches":[]},
                        {"id":"1.2","run":1,"rank":2,"score":-0.4,"batches":[
                            {"key":"Example batch","field":"Display control","notes":[],"snapshots":[saved]}]}]}]}});

        }
        if page == 4 {
            self.backups.sample();
        }
        if page >= 5 {
            self.research.sample(&mut self.data["current"]);
        }
    }
    pub(crate) fn practice_copy(&mut self) {
        self.send(json!({"op":"practice","name":"SAR practice · fictional data"}));
    }
    pub(crate) fn series(&mut self) {
        self.page = 5;
    }
    pub(crate) fn supports_jump(&self)->bool {
        self.data["current"]["id"].is_string() && self.rx.is_none()
    }
    pub(crate) fn jump(&mut self,page:usize) {
        if self.supports_jump() {
            self.manage=false;
            self.page=page;
        }
    }
    pub(crate) fn current_page(&self) -> usize {self.page}
    pub(crate) fn compounds(&mut self) {
        self.page = 0;
    }
    fn state_label(s: &J) -> String {
        let q = s["properties"]["formal_charge"].as_i64()
            .map_or_else(|| "charge unknown".to_string(), |q| format!("charge {q:+}"));
        format!("{} · {} · {}", val(&s["name"]), q, short(&s["id"]))
    }

    fn active_project_state(&self) -> Option<&J> {
        let p = &self.data["current"];
        list(&p["states"]).iter().find(|s| s["id"] == self.selected && !self.selected.is_empty())
    }

    fn is_loaded(&self, state: &J) -> bool {
        let p = &self.data["current"];
        self.origin["project"] == p["id"] && self.origin["rev"] == p["rev"]
            && self.origin["state"] == state["id"] && self.origin["binding"] == state["binding"]
            && self.origin["original"] == state["original"]
    }

    pub(crate) fn bbb_source(&mut self, ui: &mut Ui, busy: bool) {
        if self.origin.is_object() {
            ui.strong(format!("Loaded · {} · revision {}", self.origin_label, self.origin["rev"]));
        }
        let Some(s) = self.active_project_state() else {return};
        if self.is_loaded(s) {return;}
        let label = format!("Project selection · {}", Self::state_label(s));
        ui.horizontal_wrapped(|ui| {
            ui.label(label);
            if ui.add_enabled(!busy && self.rx.is_none() && self.pending.is_null(),
                egui::Button::new("Use project selection…")).clicked() {
                self.send(json!({"op":"open","state":self.selected,"destination":"bbb"}));
            }
        });
        if self.rx.is_some() { ui.label("Loading project…"); }
    }

    fn matches_open(&self, r: &J) -> bool {
        let req = &r["submittedDraft"];
        let src = &r["origin"];
        let current = &self.data["current"];
        let identity = if r["document"].is_object() {
            &r["document"]["identity"]
        } else if let Some(preview) = &self.prepared {
            preview.identity()
        } else {
            return false;
        };
        identity.is_object()
            && *identity == src["binding"]
            && req["op"] == "open"
            && req["project"].is_string()
            && req["state"].is_string()
            && req["rev"].is_number()
            && req["state"] == src["state"]
            && ["project", "rev"].iter().all(|k| req[*k] == src[*k])
            && current["id"] == src["project"]
            && current["rev"] == src["rev"]
            && r["current"]["id"] == current["id"]
            && r["current"]["rev"] == current["rev"]
            && list(&current["states"]).iter().any(|s| {
                s["id"] == src["state"]
                    && s["binding"].is_object()
                    && s["binding"] == src["binding"]
                    && s["binding"]["record"] == r["record"]
                    && s["original"] == src["original"]
            })
            && (if req["id"].is_string() {
                list(&current["results"]).iter().any(|x| {
                    x["id"] == req["id"]
                        && x["state"] == src["state"]
                        && x["kind"] == r["destination"]
                        && r["payload"].is_object()
                })
            } else {
                r["destination"] == req["destination"] && r["payload"].is_null()
            })
    }

    fn send(&mut self, mut job: J) {
        if matches!(val(&job["op"]), "attach" | "evidence") && job["confirmed"] != true {
            job["project"] = self.data["current"]["id"].clone();
            job["rev"] = self.data["current"]["rev"].clone();
            job["selectedAtOpen"] = self.selected.clone().into();
            if job["op"]=="attach" && job.get("activePose").is_none(){
                if let Some(text)=job["text"].as_str(){
                    job["inputReceipt"]=document::source_hash(text)[..12].into();
                }
            }
            self.confirm = job;
            return;
        }
        if job["op"] == "preview" {
            self.preview = J::Null;
        }
        if self.rx.is_some() {
            self.status = "Wait for the current project operation.".into();
            return;
        }
        if job["op"] == "study_report" || (job["op"] == "catalog" && job["project"].is_string()) {
            self.study_reply = J::Null;
        }
        if backups::operation(&job) {
            self.backups.clear_result();
        }
        job["action"] = "project".into();
        if job.get("project").is_none() {
            job["project"] = self.data["current"]["id"].clone();
            job["rev"] = self.data["current"]["rev"].clone();
        }
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        let cancel = jobs::Cancel::default();
        self.cancel = matches!(
            val(&job["op"]),
            "analysis" | "report" | "study_report" | "export" | "preview" | "campaign_plan" | "campaign_run" | "series_report"
        )
        .then(|| cancel.clone());
        let overview=(self.page==9 && job["op"]=="series_report").then(||json!({
            "project":job["project"],"rev":job["rev"],"states":job["states"],"reference":job["reference"]}));
        self.status = "Working locally…".into();
        std::thread::spawn(move || {
            let receipt = match creation::begin(&mut job) {
                Ok(p) => p,
                Err(e) => {let _ = tx.send((Err(e),None)); return;}
            };
            let preview = (job["op"] == "preview").then(|| job.clone());
            let submitted = matches!(
                val(&job["op"]),
                "campaign_plan" | "series_report" | "pose" | "open" | "analysis" | "report"
            )
            .then(|| job.clone());
            let reply = jobs::invoke_task(job, None, cancel).map(|mut value| {
                if let Some(request)=overview {value["overviewRequest"]=request;}
                if let Some(request)=submitted {value["submittedDraft"]=request;}
                if let Some(request) = preview {
                    value["request"] = request;
                }
                value
            });
            let _ = tx.send((reply,receipt));
        });
    }

    fn choose(&mut self, id: &str) {
        self.study_reply = J::Null;
        self.research = Default::default();
        self.overview=Default::default();
        self.selected = id.into();
        let s = list(&self.data["current"]["states"])
            .iter()
            .find(|s| s["id"] == id);
        self.annotation = s.cloned().unwrap_or_default();
        self.preview = J::Null;
        self.measurement = json!({"state":id,"qualifier":"="});
    }

    fn accept(&mut self, mut r: J) {
        // The worker may have queued success before the user pressed Cancel.
        // Only cancellable reads have a flag. Check before any save dialog or UI update.
        if r["op"] != "campaign_run" && self.cancel.as_ref().is_some_and(|flag|
            flag.load(std::sync::atomic::Ordering::Relaxed))
        {
            if r["op"] == "study_report" {
                self.study_reply = J::Null;
                self.status = "Study check cancelled.".into();
            } else {
                self.status = "Project task cancelled.".into();
            }
            return;
        }
        if self.accept_index(&mut r) {
            return;
        }
        let changed = r["current"]["id"] != self.data["current"]["id"];
        let select = val(&r["selected"]).to_string();
        let op = val(&r["op"]).to_string();
        self.status = val(&r["message"]).to_string();
        if backups::operation(&r) {
            self.backups.accept(r);
            return;
        }
        if op == "study_report" {
            if study_report::matches(&r, &self.data["current"], &self.selected) {
                self.study_reply = r;
            } else {
                self.study_reply = J::Null;
                self.status = "Study selection changed. Check the links again.".into();
            }
            return;
        }
        if op=="series_report" && r["overviewRequest"].is_object() {
            if !self.overview.accept(&self.data["current"],&self.selected,&r["overviewRequest"],r["series"].clone()) {
                self.status="Selection changed. Compare the current states again.".into();
            }
            return;
        }
        if matches!(op.as_str(), "series_report" | "campaign_plan") {
            if !self.campaign.accept(&self.data["current"], r) {
                self.status="Draft or selection changed. Review the current inputs again.".into();
            }
            return;
        }
        if matches!(op.as_str(), "analysis" | "report")
            && !self.research.matches_reply(&self.data["current"], &self.selected, &r) {
            self.status = "Inputs changed. Run the comparison again before exporting.".into();
            return;
        }
        if op == "analysis" {
            self.research.accept(r["analysis"].take());
            return;
        }
        if op == "preview" {
            self.preview = r;
            self.status = "Check all rows before saving.".into();
            return;
        }
        if op == "pose" {
            let req=&r["submittedDraft"];
            let src=&r["poseSource"];
            let current=&self.data["current"];
            if req["op"]!="pose" || ["id","state","pose"].iter().any(|k|!req[*k].is_string())
                || req["project"]!=current["id"] || req["rev"]!=current["rev"]
                || r["current"]["id"]!=current["id"] || r["current"]["rev"]!=current["rev"]
                || src["state"]!=req["state"] || src["study"]!=req["id"]
                || req["pose"]!=r["pose"] || r["selected"]!=src["state"]
                || !list(&current["results"]).iter().any(|a|a["id"]==src["study"] &&
                    a["state"]==src["state"] && a["summary"]["archive"]==src["archive"]
                    && list(&a["summary"]["poses"]).iter().any(|p|p["id"]==req["pose"] &&
                    p["rank"]==src["rank"] && p["run"]==src["run"])) {
                self.pending=J::Null;
                self.status="Pose or project changed. Reopen the saved study.".into();
                return;
            }
        }
        // Never satisfy a fresh reply with the preview cached for an earlier modal.
        if op=="open" || op=="pose" || op=="resolve" {self.prepared=None;}
        if op == "open" && !self.matches_open(&r) {
            self.pending = J::Null;
            self.prepared = None;
            self.status = "Project or state changed. Choose the saved record again.".into();
            return;
        }
        if op == "open" || op == "pose" || op == "resolve" {
            self.pending = r;
            return;
        }
        if let Some(bytes) = r["download"].as_str() {
            self.status = dialogs::save_owned(val(&r["filename"]), bytes.as_bytes().to_vec());
            return;
        }
        let requested_series = self.page == 5 && self.data["current"].is_null();
        if changed || op == "recover" {
            self.manage = false;
            self.compare.clear();
            self.compare_search.clear();
            self.search.clear();
            self.page = 0;
            self.smi.clear();
            self.recovery = J::Null;
        }
        if changed || matches!(op.as_str(), "edit" | "catalog" | "recover" | "archive") {
            self.draft = r["current"].clone();
            self.archived = r["current"]["archived"] == true;
        }
        if op == "create" {
            self.new_name.clear();
        }
        if op == "import" {
            self.smi.clear();
            self.search.clear();
            self.page = 0;
        }
        if op == "attach" {
            self.page = 2;
            self.search.clear();
        }
        if changed || self.data["current"]["rev"] != r["current"]["rev"] {
            self.overview=Default::default();
            self.recovery = J::Null;
            self.study_reply = J::Null;
            self.research = Default::default();
            if changed || op!="campaign_run" {
                self.campaign = Default::default();
            }
        }
        if op=="campaign_run" {
            self.campaign.invalidate();
            self.campaign.receipt=r["campaign"].take();
        }
        self.data = r.take();
        let states = list(&self.data["current"]["states"]);
        let next = if !select.is_empty() {
            select
        } else if !changed && states.iter().any(|s| s["id"] == self.selected) {
            self.selected.clone()
        } else {
            val(&self.data["current"]["states"][0]["id"]).into()
        };
        if changed
            || self.selected != next
            || matches!(op.as_str(), "catalog" | "measure" | "recover" | "annotate")
        {
            self.choose(&next);
        }
        if requested_series || op == "practice" {
            self.page = 5;
        }
        self.preview = J::Null;
    }

    fn draw(&mut self, ui: &mut Ui, workspace: Option<&str>, docked: bool) -> J {
        let mut job = J::Null;
        self.catalog_ui(ui, &mut job);
        let p = &self.data["current"];
        if !p["id"].is_string() {
            return job;
        }
        ui.add_space(6.);
        ui.separator();
        ui.add_space(6.);
        ui.label(egui::RichText::new(val(&p["name"])).size(21.).strong());
        let count = |field: &str, noun: &str| {
            let n = list(&p[field]).len();
            format!("{n} {noun}{}", if n == 1 { "" } else { "s" })
        };
        ui.weak(format!(
            "Revision {}   ·   {}   ·   {}   ·   {}",
            p["rev"], count("states", "state"), count("assays", "observation"), count("results", "result")
        ));
        if p["archived"] == true {
            ui.strong("Archived · Restore in Project & history to add records");
        }
        use appearance::Pane;
        if let Some(next) = appearance::views(ui, "project_section", "Project view", self.page, &[
            Pane::new(0, "Compounds", "Browse registered molecular states and their sources"),
            Pane::new(1, "Compare", "Compare two saved molecular states"),
            Pane::new(2, "Studies", "Trace a docking pose to its linked solvent batches"),
            Pane::new(3, "Measurements", "Record assay results, units and experimental conditions"),
            Pane::new(4, "Project & history", "Review revisions, archive or restore a project"),
            Pane::new(5, "SAR", "Compare activity under matching assay conditions"),
            Pane::new(6, "Ionization", "Explore pH and pKa assumptions for this state"),
            Pane::new(7, "BBB forms", "Compare saved BBB reports across chemical forms"),
            Pane::new(8, "Series study", "Plan and review a matched compound series"),
            Pane::new(9, "Research overview", "Inspect the evidence and gaps for this project"),
        ]) {
            self.page = next;
        }
        ui.add_space(8.);
        if self.page == 8 {
            self.campaign.show(ui, p, &mut job, &mut self.status);
            return job;
        }
        if self.page == 4 {
            project_options(
                ui,
                p,
                &self.data["history"],
                &mut self.draft,
                &mut self.recovery,
                &mut job,
            );
            return job;
        }
        if p["archived"] != true {
            if self.page == 0 {
                ui.horizontal_wrapped(|ui| {
                    if ui
                        .button("Add structures…")
                        .on_hover_text("MOL, SDF, CDXML or a single SMILES file")
                        .clicked()
                    {
                        job = json!({"pick":"import"});
                    }
                    if let Some(label) = workspace {
                        if ui.button("Add Workspace record").clicked() {
                            job = json!({"capture":true});
                        }
                        ui.weak(label);
                    }
                });
                ui.horizontal_wrapped(|ui| {
                    ui.add(
                        egui::TextEdit::singleline(&mut self.smi)
                            .hint_text("One isomeric SMILES")
                            .desired_width(240.),
                    );
                    if ui
                        .add_enabled(!self.smi.trim().is_empty(), egui::Button::new("Add SMILES"))
                        .clicked()
                    {
                        job = json!({"op":"import","filename":"SMILES.smi","text":self.smi});
                    }
                });
            }
            if self.page == 2 {
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Add docking archive…").clicked() {
                        job = json!({"pick":"attach"});
                    }
                    if ui
                        .add_enabled(docked, egui::Button::new("Keep active docking study"))
                        .clicked()
                    {
                        job = json!({"keep":true});
                    }
                });
                if !self.selected.is_empty() {
                    ui.horizontal_wrapped(|ui| {
                        if ui.button("Attach to selected state…").clicked() {
                            job = json!({"pick":"attach","target":self.selected});
                        }
                        if ui
                            .add_enabled(docked, egui::Button::new("Link open MD batch"))
                            .on_hover_text("Open the exact source pose and its saved batch first")
                            .clicked()
                        {
                            job = json!({"link":true,"state":self.selected});
                        }
                    });
                }
                ui.weak("Portable v3 archives include their ligand. Trajectories stay in Local studies on this Mac.");
            }
        }
        self.compound_page(ui, workspace, job)
    }

    fn compound_page(&mut self,ui:&mut Ui, workspace:Option<&str>,mut job:J)->J {
        let p=&self.data["current"];
        let states = list(&p["states"]);
        if states.is_empty() {
            ui.label("No compounds yet. Add a structure or a portable docking archive.");
            return job;
        }
        let mut choice = None;
        let query = self.browser(ui, &mut choice, &mut job);
        if let Some(id) = choice.filter(|id| *id != self.selected) {
            self.choose(&id);
        }
        let p = &self.data["current"];
        let states = list(&p["states"]);
        let Some(s) = states.iter().find(|s| s["id"] == self.selected) else {
            return job;
        };
        if !matches_state(s, &query) {
            ui.weak("Select a matching record or clear the search.");
            return job;
        }
        ui.horizontal_wrapped(|ui| {
            ui.heading(val(&s["name"]));
            ui.weak(format!(
                "{}   ·   {}   ·   Record {}",
                val(&s["properties"]["formula"]),
                val(&s["filename"]),
                s["binding"]["record"].as_u64().unwrap_or(0) + 1
            ));
            if ui.button("Copy state ID").clicked() {
                ui.ctx().copy_text(self.selected.clone());
            }
        });
        let writable = p["archived"] != true;
        if self.page == 9 {
            self.overview.show(ui,p,s,&mut self.page,&mut job,&mut self.status);
            if self.page == 5 {
                self.research.focus_reference(list(&p["assays"]), &self.selected, self.overview.reference());
            }
            if job["op"]=="draft_series" {
                self.campaign.from_selection(&job);
                self.page=8;
                job=if list(&job["states"]).len()==1 {
                    self.campaign.inspect()
                } else {J::Null};
            }
            return job;
        }
        if self.page == 5 && list(&p["assays"]).is_empty() {
            ui.strong("No measurements in this project");
            if ui.button("Open measurements").clicked() { self.page = 3; }
            return job;
        }
        if self.page >= 5 {
            self.research.show(ui, p, s, self.page, &mut job);
            if job["measurements"] == true {
                self.page = 3;
                return J::Null;
            }
            if let Some(id) = job["select_state"].as_str() {
                self.search.clear();
                self.choose(id);
                self.page = 0;
            }
            return job;
        }
        match self.page {
            0 => {
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Research overview").clicked() {self.page=9;}
                    for (label, dest) in [
                        ("Workspace", "workspace"),
                        ("Properties", "properties"),
                        ("BBB", "bbb"),
                        ("Docking", "docking"),
                    ] {
                        if ui.button(label).clicked() {
                            job = json!({"op":"open","state":s["id"],"destination":dest});
                        }
                    }
                    if p["archived"]!=true && list(&p["results"]).iter().any(|r|r["kind"]=="study")
                        && ui.button("Dock in saved pocket…").on_hover_text("Choose a saved receptor and review this state. No search starts here.").clicked(){
                        self.campaign.one_state(&self.selected,&p["results"]);
                        self.page=8;
                    }
                    if ui.button("Save original…").clicked() {
                        job = json!({"op":"original","state":s["id"]});
                    }
                });
                for warning in list(&s["warnings"]) {
                    ui.colored_label(ui.visuals().warn_fg_color, val(warning));
                }
                if states
                    .iter()
                    .any(|t| t["id"] != s["id"] && t["canonical"] == s["canonical"])
                {
                    ui.label(
                        "Another state has the same canonical SMILES. Records remain separate.",
                    );
                }
                ui.label(val(&s["canonical"]));
                ui.group(|ui| properties(ui, s, None));
                ui.horizontal_wrapped(|ui| {
                    for (label, op) in [
                        ("Save 3D conformer", "conformer"),
                        ("Predict & save BBB", "bbb"),
                    ] {
                        if ui
                            .add_enabled(
                                writable && list(&s["warnings"]).is_empty(),
                                egui::Button::new(label),
                            )
                            .clicked()
                        {
                            job = json!({"op":op,"state":s["id"]});
                        }
                    }
                });
                results(ui, p, s, false, &mut job);
                ui.push_id("state-editor",|ui|{
                    ui.collapsing("State details and lineage",|ui|{
                        ui.label(format!("Compound {}   ·   State {}",val(&s["compound"]),self.selected));
                        if !val(&s["parent"]).is_empty(){ui.label(format!("Parent {}",val(&s["parent"])));}
                        ui.label(format!("Original SHA-256  {}",val(&s["original"])));
                        ui.label(format!("Ordered graph  {}",val(&s["binding"]["graphSHA256"])));
                        ui.add_enabled_ui(writable,|ui|{
                            ui.horizontal_wrapped(|ui|{
                                for (k,l) in [("name","Name"),("lab","Lab ID"),("series","Series"),("tags","Tags")]{
                                    field(ui,&mut self.annotation,k,l,false);
                                }
                            });
                            field(ui,&mut self.annotation,"notes","Notes",true);
                            if ui.button("Save details").clicked(){
                                job=self.annotation.clone();job["op"]="annotate".into();job["state"]=s["id"].clone();
                            }
                            if let Some(label)=workspace {
                                ui.label(format!("Same compound, alternate state from {label}. Prior calculations stay on their source state."));
                                if ui.button("Register Workspace as child state").clicked(){
                                    job=json!({"capture":true,"parent":s["id"]});
                                }
                            }
                        });
                    });
                });
            }
            1 => {
                ui.add(
                    egui::TextEdit::singleline(&mut self.compare_search).hint_text("Compare with…"),
                );
                let filter = self.compare_search.trim().to_lowercase();
                egui::ScrollArea::vertical()
                    .id_salt("second-state")
                    .max_height(108.)
                    .show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            for t in states
                                .iter()
                                .filter(|t| t["id"] != s["id"] && matches_state(t, &filter))
                            {
                                ui.selectable_value(
                                    &mut self.compare,
                                    val(&t["id"]).to_string(),
                                    format!("{} · {}", val(&t["name"]), short(&t["id"])),
                                );
                            }
                        });
                    });
                if let Some(t) = states
                    .iter()
                    .find(|t| t["id"] == self.compare && t["id"] != s["id"])
                {
                    properties(ui, s, Some(t));
                    ui.label(format!("A   {}", val(&s["canonical"])));
                    ui.label(format!("B   {}", val(&t["canonical"])));
                } else {
                    ui.weak("Select a second state to compare its descriptors.");
                }
            }
            2 => study_report::show(ui, p, s, &self.study_reply, &mut job),
            3 => measurements(ui, p, s, &mut self.measurement, &mut self.preview, &mut job),
            _ => {}
        }
        job
    }

    fn browser(&mut self, ui: &mut Ui, choice: &mut Option<String>, job: &mut J) -> String {
        ui.horizontal_wrapped(|ui| {
            ui.add(
                egui::TextEdit::singleline(&mut self.search)
                    .hint_text("Name, ID, tag, formula or SMILES")
                    .desired_width(260.),
            );
            if !self.search.is_empty() && ui.button("Clear").clicked() {
                self.search.clear();
            }
            if ui.button("Registry CSV…").clicked() {
                *job = json!({"op":"registry"});
            }
        });
        let q = self.search.trim().to_lowercase();
        egui::ScrollArea::vertical()
            .id_salt("state-list")
            .max_height(124.)
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (i, s) in list(&self.data["current"]["states"])
                        .iter()
                        .enumerate()
                        .filter(|(_, s)| matches_state(s, &q))
                    {
                        let count = list(&self.data["current"]["results"])
                            .iter()
                            .filter(|r| r["state"] == s["id"] && r["kind"] == "study")
                            .count();
                        let suffix = if count > 0 {
                            format!(" · {count} studies")
                        } else {
                            String::new()
                        };
                        let title = format!("{}  ·  #{}{}", val(&s["name"]), i + 1, suffix);
                        if ui
                            .selectable_label(s["id"] == self.selected, title)
                            .on_hover_text(val(&s["canonical"]))
                            .clicked()
                        {
                            *choice = Some(val(&s["id"]).into());
                        }
                    }
                });
            });
        q
    }
}

fn project_options(ui: &mut Ui, p: &J, history: &J, draft: &mut J, recovery: &mut J, job: &mut J) {
    ui.weak(format!(
        "Project {}   ·   {}",
        val(&p["id"]),
        val(&p["updated"])
    ));
    ui.add_enabled_ui(p["archived"]!=true,|ui|{
        ui.horizontal_wrapped(|ui|{
            field(ui,draft,"name","Project name",false);
            field(ui,draft,"tags","Tags",false);
        });
        field(ui,draft,"notes","Objective and project notes",true);
        if ui.button("Save project details").clicked(){
            *job=json!({"op":"edit","name":draft["name"],"tags":draft["tags"],"notes":draft["notes"]});
        }
    });
    ui.horizontal_wrapped(|ui| {
        for (label, op) in [
            ("Duplicate", "duplicate"),
            (
                if p["archived"] == true {
                    "Restore project"
                } else {
                    "Archive project"
                },
                "archive",
            ),
            ("Export snapshot…", "export"),
        ] {
            if ui.button(label).clicked() {
                *job = json!({"op":op});
            }
        }
    });
    ui.weak("Snapshots include current structures, saved results and measured rows. Earlier project revisions and solvent trajectories remain local.");
    ui.heading("Recent revisions");
    for row in list(history) {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("v{}", row["rev"]));
            ui.label(val(&row["change"]));
            ui.weak(val(&row["updated"]));
            if p["archived"] != true && row["rev"] != p["rev"] && ui.button("Recover…").clicked()
            {
                *recovery = json!({"op":"recover","project":p["id"],"rev":p["rev"],"version":row["rev"]});
            }
            if p["archived"] != true && p["id"] == recovery["project"]
                && p["rev"] == recovery["rev"] && row["rev"] == recovery["version"] {
                ui.label(format!("Restore v{} after v{}? Both versions will be kept.",row["rev"],p["rev"]));
                if ui.button("Confirm recovery").clicked() {
                    *job = recovery.take();
                }
                if ui.button("Cancel").clicked() {
                    *recovery = J::Null;
                }
            }
        });
    }
}

fn properties(ui: &mut Ui, a: &J, b: Option<&J>) {
    ui.weak(format!(
        "Calculated descriptors   ·   RDKit {}",
        val(&a["rdkit"])
    ));
    if b.is_none() {
        ui.horizontal_wrapped(|ui| {
            for (key, title) in DESCRIPTORS {
                ui.vertical(|ui| {
                    ui.weak(*title);
                    ui.strong(number(&a["properties"][*key]));
                });
                ui.add_space(8.);
            }
        });
        return;
    }
    let b = b.unwrap();
    egui::ScrollArea::horizontal()
        .id_salt("compare-table")
        .show(ui, |ui| {
            egui::Grid::new("compare-states")
                .spacing([24., 8.])
                .striped(true)
                .show(ui, |ui| {
                    ui.strong("Property");
                    ui.strong(format!("A · {}", short(&a["id"])));
                    ui.strong(format!("B · {}", short(&b["id"])));
                    ui.strong("B − A");
                    ui.end_row();
                    for (k, title) in DESCRIPTORS {
                        let (x, y) = (&a["properties"][*k], &b["properties"][*k]);
                        ui.label(*title);
                        ui.monospace(number(x));
                        ui.monospace(number(y));
                        ui.monospace(
                            x.as_f64()
                                .zip(y.as_f64())
                                .map_or("—".into(), |(x, y)| format!("{:+.3}", y - x)),
                        );
                        ui.end_row();
                    }
                });
        });
}

const DESCRIPTORS: &[(&str, &str)] = &[
    ("molar_mass_g_mol", "MW · g/mol"),
    ("exactMass", "Exact · Da"),
    ("clogp", "cLogP"),
    ("tpsa_A2", "TPSA · Å²"),
    ("hbd", "HBD"),
    ("hba", "HBA"),
    ("formal_charge", "Charge"),
    ("rotatable_bonds", "Rotors"),
    ("rings", "Rings"),
    ("fractionCSP3", "Fraction Csp³"),
];

fn saved_schedule(ui: &mut Ui, summary: &J) {
    ui.weak(val(&summary["key"]));
    let runs = list(&summary["runs"]);
    if runs.is_empty() {
        ui.strong("Historical summary · readings unavailable");
        ui.label(format!(
            "{} complete  ·  {}",
            summary["complete"],
            list(&summary["statuses"])
                .iter()
                .map(val)
                .collect::<Vec<_>>()
                .join("  ·  ")
        ));
        ui.weak("These are the original reported statuses. Open the batch to check the underlying readings.");
        return;
    }
    let historical = summary["historical"] == true;
    if historical {
        ui.strong("Historical summary · readings unavailable");
    }
    let review = runs
        .iter()
        .filter(|r| !matches!(val(&r["status"]), "Pending" | "Recorded"))
        .count();
    ui.horizontal_wrapped(|ui| {
        ui.strong(format!(
            "{} of {} complete",
            summary["complete"],
            runs.len()
        ));
        if review > 0 {
            ui.colored_label(
                crate::chart::ink(ui).threshold,
                format!("{review} for review"),
            );
        }
    });
    for (i, row) in runs.iter().enumerate() {
        ui.push_id(i, |ui| {
            ui.separator();
            let status = val(&row["status"]);
            ui.horizontal_wrapped(|ui| {
                ui.strong(format!("{} K  ·  Seed {}", row["temperature"], row["seed"]));
                match status {
                    "Recorded" => ui.label(status),
                    "Pending" => ui.weak(status),
                    _ => ui.colored_label(crate::chart::ink(ui).threshold, status),
                };
            });
            if status == "Pending" {
                return;
            }
            if historical {
                ui.weak(format!("{} reported samples", row["samples"]));
            } else {
                ui.weak(format!(
                    "{} samples  ·  {} of 5 late NPT readings",
                    row["samples"], row["late"]
                ));
            }
            if row["flagsAvailable"] == false {
                ui.weak("Saved diagnostic warnings unavailable");
            }
            for flag in list(&row["flags"]) {
                ui.label(egui::RichText::new(val(flag)).small());
            }
        });
    }
    if !historical {
        ui.weak("Checked against the saved readings. Recorded does not establish equilibration or convergence.");
    }
}

fn results(ui: &mut Ui, p: &J, s: &J, studies: bool, job: &mut J) {
    if studies && list(&p["results"]).iter().any(|r| r["state"]==s["id"] && r["kind"]=="study") {
        ui.collapsing("About linked batches", |ui| {
            ui.label("Open a pose and choose Linked batches to check saved solvent runs against its original system. Export JSON includes the saved preparation details.");
        });
    }
    let mut count = 0;
    for r in list(&p["results"]).iter().rev().filter(|r| {
        r["state"] == s["id"] && (r["kind"] == "study" || r["kind"] == "evidence") == studies
    }) {
        count += 1;
        let d = &r["summary"];
        let imported = r["imported"] == true;
        ui.push_id(val(&r["id"]), |ui| {
            ui.group(|ui| {
                ui.horizontal_wrapped(|ui| {
                    if r["kind"]=="evidence" {
                        ui.strong(format!("Saved MD index   ·   Run {}   ·   Pose {}",d["run"],d["rank"]));
                    } else if studies {
                        ui.strong(format!("Docking · {} poses", list(&d["poses"]).len()));
                    } else if r["kind"] == "bbb" {
                        ui.strong(format!(
                            "BBB   ·   {}   {}   {}",
                            val(&d["status"]),
                            val(&d["label"]),
                            number(&d["score"])
                        ));
                    } else {
                        ui.strong(format!(
                            "ETKDGv3   ·   {} atoms   ·   {} stereo checks",
                            d["atoms"], d["checked"]
                        ));
                    }
                    ui.weak(val(&r["created"]));
                    if ui.button("Export JSON…").clicked() {
                        *job = json!({"op":"download","id":r["id"]});
                    }
                });
                if imported {
                    ui.weak("Imported record · integrity checked, origin unverified");
                }
                if r["kind"]=="evidence" {
                    saved_schedule(ui, d);
                    ui.label("Historical link · Recheck diagnostics in Linked batches.");
                    let mut parents = list(&p["results"]).iter().filter(|item| item["kind"]=="study"
                        && item["state"]==s["id"] && item["summary"]["archive"]==d["archive"]);
                    if let (Some(parent),None)=(parents.next(),parents.next()){
                        if ui.button("Reopen source pose").clicked(){
                            *job=json!({"op":"pose","state":s["id"],"id":parent["id"],"pose":d["pose"]});
                        }
                    }
                } else if studies {
                    ui.weak(format!(
                        "Archive {}   ·   Receptor {}   ·   Vina score in kcal/mol",
                        short(&d["archive"]),
                        short(&d["receptor"])
                    ));
                    ui.horizontal_wrapped(|ui| {
                        for pose in list(&d["poses"]) {
                            if ui
                                .button(format!(
                                    "Run {} · Pose {}   {}",
                                    pose["run"],
                                    pose["rank"],
                                    number(&pose["score"])
                                ))
                                .clicked()
                            {
                                *job = json!({"op":"pose","state":s["id"],"id":r["id"],"pose":pose["id"]});
                            }
                        }
                    });
                } else {
                    if r["kind"] == "bbb" {
                        ui.label(val(&d["reason"]));
                        ui.weak(format!(
                            "{}   ·   Nearest similarity {}   ·   Fit overlap {}",
                            val(&d["domain"]),
                            number(&d["similarity"]),
                            d["usedForFit"].as_bool().map_or("unknown", |v| if v {
                                "yes"
                            } else {
                                "no"
                            })
                        ));
                        ui.weak(
                            "Exploratory class score. Brain exposure and transport remain unknown.",
                        );
                    }
                    if !imported
                        && ui
                            .button(if r["kind"] == "bbb" {
                                "Open BBB report"
                            } else {
                                "View in 3D"
                            })
                            .clicked()
                    {
                        *job = json!({"op":"open","state":s["id"],"id":r["id"]});
                    }
                }
            });
        });
    }
    if studies && count == 0 {
        ui.weak(
            "No docking archive for this state. Choose a state with studies or add an archive.",
        );
    }
}

fn observation(ui: &mut Ui, r: &J) {
    ui.horizontal_wrapped(|ui| {
        ui.strong(format!(
            "{}  {} {} {}",
            val(&r["endpoint"]),
            val(&r["qualifier"]),
            val(&r["value"]),
            val(&r["unit"])
        ));
        ui.label(format!(
            "{}  ·  {}  ·  {}",
            val(&r["target"]),
            val(&r["assay"]),
            val(&r["source"])
        ));
        ui.weak(if r["scope"] == "compound" {
            "Whole compound"
        } else {
            "Specific state"
        });
    });
    ui.label(
        [
            "material",
            "species",
            "construct",
            "conditions",
            "time",
            "replicate",
            "n",
            "uncertainty_type",
            "uncertainty",
            "notes",
        ]
        .iter()
        .filter(|k| !val(&r[**k]).is_empty())
        .map(|k| format!("{} {}", k.replace('_', " "), val(&r[*k])))
        .collect::<Vec<_>>()
        .join("  ·  "),
    );
}
fn measurements(ui: &mut Ui, p: &J, s: &J, draft: &mut J, preview: &mut J, job: &mut J) {
    ui.weak(
        "Measured observations only   ·   Preserve original units and qualifiers   ·   No pooling",
    );
    ui.horizontal_wrapped(|ui| {
        if ui.button("Project CSV / template…").clicked() {
            *job = json!({"op":"csv"});
        }
        if p["archived"] != true && ui.button("Preview CSV…").clicked() {
            *preview = J::Null;
            *job = json!({"pick":"preview"});
        }
    });
    if preview["token"].is_string() {
        ui.group(|ui| {
            ui.strong(format!(
                "Measurements to review · {}",
                list(&preview["preview"]).len()
            ));
            if let Some(filename) = preview["request"]["filename"].as_str() {
                ui.label(filename);
            }
            if preview["previous"].is_object() {
                ui.strong("Earlier value · retained in project history");
                observation(ui, &preview["previous"]["row"]);
                ui.strong("Replacement");
            }
            for r in list(&preview["preview"]) {
                if let Some(state) = list(&p["states"]).iter().find(|t| t["id"] == r["state"]) {
                    ui.label(val(&state["name"]));
                }
                observation(ui, r);
            }
            ui.horizontal_wrapped(|ui| {
                if ui.button("Save reviewed rows").clicked() {
                    *job = preview["request"].clone();
                    job["op"] = "measure".into();
                    job["token"] = preview["token"].clone();
                }
                if ui.button("Discard preview").clicked() {
                    *preview = J::Null;
                }
            });
        });
    } else if p["archived"] != true {
        ui.horizontal_wrapped(|ui| {
            ui.label("Measured material");
            let mut whole = draft["scope"] == "compound";
            ui.selectable_value(&mut whole, false, "Specific state");
            ui.selectable_value(&mut whole, true, "Whole compound");
            draft["scope"] = if whole { "compound" } else { "state" }.into();
        });
        if draft["scope"] == "compound" {
            ui.weak("This state supplies the descriptors. The measurement belongs to the compound once.");
        }
        if draft["replace"].is_string() {
            ui.horizontal_wrapped(|ui| {
                ui.strong("Correcting a measurement");
                if ui.button("Cancel correction").clicked() {
                    *draft = json!({"state":s["id"],"qualifier":"="});
                }
            });
        }
        ui.label("Use the same material and fill in SAR context for comparisons.");
        ui.horizontal_wrapped(|ui| {
            for (k, l) in [
                ("material", "Material / form"),
                ("endpoint", "Endpoint"),
                ("qualifier", "Qualifier"),
                ("value", "Value"),
                ("unit", "Unit"),
                ("target", "Target"),
                ("assay", "Assay / protocol"),
                ("source", "Source"),
            ] {
                field(ui, draft, k, l, false);
            }
        });
        ui.collapsing("SAR context, replicates and uncertainty", |ui| {
            ui.horizontal_wrapped(|ui| {
                for (k, l) in [
                    ("species", "Species"),
                    ("construct", "Construct"),
                    ("conditions", "Conditions"),
                    ("time", "Time with unit"),
                    ("replicate", "Replicate ID"),
                    ("n", "n"),
                    ("uncertainty_type", "SD or SE"),
                    ("uncertainty", "Uncertainty"),
                ] {
                    field(ui, draft, k, l, false);
                }
            });
            field(ui, draft, "notes", "Notes", true);
        });
        if ui.button("Preview observation").clicked() {
            *job = json!({"op":"preview","row":draft,"replace":draft["replace"]});
        }
    }
    ui.separator();
    for r in list(&p["assays"])
        .iter()
        .filter(|r| r["row"]["state"] == s["id"])
    {
        ui.push_id(val(&r["id"]), |ui| {
            observation(ui, &r["row"]);
            if p["archived"] != true
                && !preview["token"].is_string()
                && ui.button("Correct observation").clicked()
            {
                *draft = r["row"].clone();
                draft["replace"] = r["id"].clone();
            }
        });
    }
}

impl App {
    fn active_project_study(&self) -> bool {
        can_keep(self.system, self.study.page, self.pose,
            self.jobs.busy() || self.study.preview.active(), &self.jobs.custom)
    }

    fn project_source_matches(&self, pending:&J) -> bool {
        if !same_destination(val(&pending["selectedAtOpen"]), &self.projects.selected, &pending["target"]) { return false; }
        if pending.get("activePose").is_none(){return true;}
        self.active_project_study() && pending["activePose"] == self.pose
            && pending["originAtOpen"] == self.study.origin
            && match val(&pending["op"]) {
                "attach" => pending["text"] == self.jobs.custom.to_string(),
                "evidence" => pending["archiveAtOpen"] == self.jobs.custom
                    && self.motion.solvent.project_evidence(&self.jobs.custom,self.pose)
                        .is_ok_and(|index| index == pending["data"]),
                _=>false,
            }
    }

    pub(crate) fn projects_ui(&mut self, ui: &mut Ui) {
        let workspace = (self.file_error.is_none() && !self.jobs.busy() && !self.editor.active())
            .then(|| format!("{} · Record {}", self.file, self.record + 1));
        let docked = self.active_project_study();
        let mut job = ui
            .add_enabled_ui(self.projects.rx.is_none(), |ui| {
                self.projects.draw(ui, workspace.as_deref(), docked)
            })
            .inner;
        if let Some(op) = job["pick"].as_str().map(str::to_owned) {
            let (ext, limit): (&'static [&'static str], u64) = match op.as_str() {
                "unpack" => (&["json"], 76_000_000),
                "preview" => (&["csv"], 2_000_000),
                "attach" => (&["json"], 64_000_000),
                _ => (&["mol", "sdf", "cdxml", "smi"], 8 * 1024 * 1024),
            };
            let target = job["target"].clone();
            let selected = self.projects.selected.clone();
            let project = self.projects.data["current"]["id"].clone();
            let rev = self.projects.data["current"]["rev"].clone();
            pick(ext, limit, move |app, result| match result {
                Ok((name, text))
                    if app.projects.data["current"]["id"] == project
                        && app.projects.data["current"]["rev"] == rev
                        && (op!="attach" || same_destination(&selected, &app.projects.selected, &target)) =>
                {
                    app.projects
                        .send(json!({"op":op,"filename":name,"text":text,"target":target}))
                }
                Ok(_) => app.projects.status = "Project changed. Pick the file again.".into(),
                Err(e) => app.projects.status = e,
            });
            return;
        }
        let active_request = docked && (job["keep"] == true || job["link"] == true);
        if job["keep"] == true && docked {
            job = json!({"op":"attach","text":self.jobs.custom.to_string(),"origin":self.study.origin});
        } else if job["link"] == true && docked {
            match self
                .motion
                .solvent
                .project_evidence(&self.jobs.custom, self.pose)
            {
                Ok(data) => {
                    job = json!({"op":"evidence","data":data,"state":self.projects.selected})
                }
                Err(e) => self.projects.status = e.into(),
            }
        } else if job["capture"] == true && workspace.is_some() {
            job = json!({"op":"import","filename":self.file,"text":self.source,"record":self.record,"parent":job["parent"]});
        }
        if active_request && matches!(val(&job["op"]),"attach"|"evidence"){
            job["activePose"]=self.pose.into();
            job["originAtOpen"]=self.study.origin.clone();
            if job["op"]=="evidence" {job["archiveAtOpen"]=self.jobs.custom.clone();}
        }
        if let Some(cancel) = &self.projects.cancel {
            if ui.button("Cancel project task").clicked() {
                cancel.store(true, std::sync::atomic::Ordering::Relaxed);
            }
        }
        if job["saveStudyReport"] == true {
            let projects = &mut self.projects;
            let p = &projects.data["current"];
            if study_report::matches(&projects.study_reply, p, &projects.selected) {
                let filename = format!("studies-{}-v{}.html", short(&projects.study_reply["studyReport"]["state"]), p["rev"]);
                projects.status = dialogs::save_owned(&filename, val(&projects.study_reply["document"]).as_bytes().to_vec());
            }
        } else if job["op"].is_string() {
            self.projects.send(job);
        }
    }

    pub(crate) fn poll_projects(&mut self, ctx: &egui::Context) {
        if std::mem::take(&mut self.motion.solvent.resolve_project) {
            self.projects
                .send(json!({"op":"resolve","archive":self.motion.solvent.project_archive()}));
        } else if self.tab == 9 && self.projects.rx.is_none() && self.projects.data.is_null() {
            self.projects.data = json!({});
            self.projects.send(json!({"op":"catalog"}));
        }
        if let Some(rx) = &self.projects.rx {
            let reply = match rx.try_recv() {
                Err(mpsc::TryRecvError::Empty) => {
                    ctx.request_repaint_after(std::time::Duration::from_millis(60));
                    return;
                }
                Err(_) => Err("Project worker interrupted. Refresh before retrying.".into()),
                Ok((mut value, receipt)) => {
                    if value.is_ok() {
                        if let Some(request) = receipt {
                            // Only acknowledge after the UI has received the result.
                            if request.acknowledge().is_err() {
                                if let Ok(ref mut reply) = value {
                                    reply["message"]="Saved. Receipt cleanup failed. Check My Projects before making another copy.".into();
                                }
                            }
                        }
                    }
                    value
                },
            };
            self.projects.rx = None;
            match reply {
                Ok(r) => self.projects.accept(r),
                Err(e) => {
                    self.projects.status = e.clone();
                    if self.tab != 9 {
                        self.jobs.status = e;
                    }
                }
            }
            self.projects.cancel = None;
        }
        if self.projects.confirm.is_object() {
            let pending = &self.projects.confirm;
            let p = &self.projects.data["current"];
            if pending["project"] != p["id"] || pending["rev"] != p["rev"] || !same_destination(val(&pending["selectedAtOpen"]), &self.projects.selected, &pending["target"]) {
                self.projects.confirm = J::Null;
                self.projects.status = "Project or study changed. Choose the source again.".into();
                return;
            }
            let sid = if pending["target"].is_string() {
                &pending["target"]
            } else if pending["state"].is_string() {
                &pending["state"]
            } else {
                &pending["origin"]["state"]
            };
            let mut keep = false;
            let mut cancel = false;
            let dialog=egui::Modal::new("project-destination".into()).show(ctx,|ui|{
                ui.set_width(365f32.min(ctx.screen_rect().width()-40.));
                ui.heading(if pending["op"]=="evidence" {"Link saved batch?"} else {"Keep docking archive?"});
                ui.strong(format!("{}  ·  v{}", val(&p["name"]),p["rev"]));
                if pending["activePose"].is_number(){
                    ui.label(self.study.export_subject(&self.jobs.custom));
                    ui.label(format!("Archive {} · selected pose {} of {}",short(&self.jobs.custom["outputSHA256"]),self.pose+1,list(&self.jobs.custom["poses"]).len()));
                }else if let Some(hash)=pending["inputReceipt"].as_str(){
                    ui.label(format!("File fingerprint {hash}"));
                }
                if let Some(state)=list(&p["states"]).iter().find(|s|s["id"]==*sid){
                    ui.label(format!("{}   ·   Record {}",val(&state["name"]),state["binding"]["record"].as_u64().unwrap_or(0)+1));
                    ui.weak(val(&state["canonical"]));
                }else{
                    ui.label("Reuse a unique exact input or register a new state. Multiple matches need an explicit selection.");
                }
                if pending["op"]=="evidence" {
                    ui.label("Keep the schedule and diagnostic traces with this pose. Retain the original batch for coordinates and playback.");
                }
                ui.horizontal_wrapped(|ui|{
                    cancel=ui.button("Cancel").clicked();
                    keep=ui.button("Save to project").clicked();
                });
            });
            if cancel || dialog.should_close() {
                self.projects.confirm = J::Null;
            } else if keep {
                if !self.project_source_matches(pending) {
                    self.projects.confirm=J::Null;
                    self.projects.status="Source changed. Select the original study and pose again.".into();
                    return;
                }
                let mut request = self.projects.confirm.take();
                for key in ["inputReceipt","activePose","originAtOpen","archiveAtOpen","selectedAtOpen"] {
                    request.as_object_mut().unwrap().remove(key);
                }
                request["confirmed"] = true.into();
                self.projects.send(request);
            }
            return;
        }
        if self.projects.pending.is_null() {
            return;
        }
        if self.projects.pending["op"] == "open" && self.projects.prepared.is_none() {
            let r = &mut self.projects.pending;
            let info = r["document"].take();
            match document::Prepared::parse(
                val(&r["filename"]),
                val(&r["text"]),
                r["record"].as_u64().unwrap_or(u64::MAX) as usize,
                None,
                Some((ctx, info)),
            ) {
                Ok(doc) => self.projects.prepared = Some(doc),
                Err(e) => {
                    self.projects.pending = J::Null;
                    self.projects.status = e.clone();
                    self.jobs.status = e;
                    return;
                }
            }
        }
        let r = &self.projects.pending;
        let document = r["op"] == "open";
        let busy = self.jobs.busy()
            || self.editor.active()
            || self.study.preview.active()
            || self.motion.refine.in_progress()
            || self.motion.solvent.worker_active();
        let mut confirmed = false;
        let mut cancelled = false;
        let dialog=egui::Modal::new("project-stage".into()).show(ctx,|ui|{
            ui.set_width(380f32.min(ctx.screen_rect().width()-48.));
            if document{
                ui.heading("Load project record?");
                if let Some(state) = list(&r["current"]["states"]).iter().find(|s| s["id"] == r["origin"]["state"]) {
                    ui.strong(Projects::state_label(state));
                }
                if let Some(doc)=&self.projects.prepared{doc.show_drawing(ui);}
                ui.label(format!("{} · Record {}",val(&r["filename"]),r["record"].as_u64().unwrap_or(0)+1));
                ui.label("This replaces the active Workspace structure and its unsaved previews.");
                if r["destination"]=="docking"{
                    ui.label("In Custom study, select a receptor, then choose Ligand → Use Workspace record. Save an existing study before replacing it.");
                }
            }else{
                ui.heading("Open saved docking pose?");
                ui.label(format!("Project {} · {}",val(&r["current"]["name"]),if r["op"]=="resolve"{"Matching batch required"}else{val(&r["pose"])}));
                if let Some(summary)=pose_identity(r) {
                    ui.label(summary);
                }
                ui.label("This replaces the active docking setup and unsaved results. Saved studies and trajectories stay intact.");
            }
            if busy{ui.label("Finish the current job or apply or discard pending edits first.");}
            ui.horizontal_wrapped(|ui|{
                cancelled=ui.button("Cancel").clicked();
                confirmed=ui.add_enabled(!busy,egui::Button::new("Open saved record")).clicked();
            });
        });
        if cancelled || dialog.should_close() {
            self.projects.prepared = None;
            self.projects.pending = J::Null;
        } else if confirmed {
            let mut r = self.projects.pending.take();
            if let Err(e) = self.load_project_record(ctx, &mut r) {
                self.projects.prepared=None;
                self.jobs.status = e.clone();
                self.projects.status = e;
            }
        }
    }

    fn load_project_record(&mut self, ctx: &egui::Context, r: &mut J) -> Result<(), String> {
        if (r["op"]!="open" || r["destination"]=="docking") && !self.allow_study_change(){
            return Err("Finish the active task or close the pose preview before entering Docking.".into());
        }
        if r["op"] == "open" {
            if !self.projects.matches_open(r) {
                self.projects.prepared = None;
                return Err("The saved project changed. Open the record again.".into());
            }
            let name = val(&r["filename"]).to_string();
            let text = val(&r["text"]).to_string();
            let index = r["record"].as_u64().ok_or("Record missing")? as usize;
            let doc = self
                .projects
                .prepared
                .take()
                .ok_or("Preview expired. Choose the record again.")?;
            self.install_document(name, text, index, doc);
            self.jobs.props = J::Null;
            self.jobs.report = J::Null;
            self.projects.origin = r["origin"].clone();
            self.projects.origin_label = list(&self.projects.data["current"]["states"]).iter()
                .find(|s| s["id"] == r["origin"]["state"])
                .map(Projects::state_label).unwrap_or_default();
            self.inspector = true;
            self.tab = match val(&r["destination"]) {
                "properties" => 2,
                "bbb" => {
                    if r["payload"].is_object() {
                        self.accept_bbb(ctx, r["payload"].take());
                    }
                    5
                }
                "conformer" => {
                    self.reopen_conformer(r["payload"].take());
                    1
                }
                "docking" => {
                    self.return_to_custom_study();
                    self.jobs.status =
                        "Select Ligand → Use Workspace record after choosing a receptor.".into();
                    0
                }
                _ => 1,
            };
        } else {
            let a: J = serde_json::from_str(val(&r["archive"])).map_err(|_| "Invalid archive")?;
            if r["op"]=="pose" {
                let source=&r["poseSource"];
                if pose_identity(r).is_none() || source["state"]!=r["selected"]
                    || source["archive"]!=a["archiveSHA256"]
                    || source["start"].as_u64()!=Some(a["review"]["embeddingSeed"].as_u64().unwrap_or(1700))
                    || !list(&r["current"]["results"]).iter().any(|item| item["id"]==source["study"]
                        && item["state"]==source["state"] && item["summary"]["archive"]==source["archive"])
                    || !list(&a["poses"]).iter().any(|p|p["id"]==r["pose"] && p["rank"]==source["rank"] && p["run"]==source["run"]) {
                    return Err("Pose identity changed. Reopen the verified study.".into());
                }
            }
            let pose = if r["op"] == "resolve" {
                self.motion.solvent.project_pose(&a)?
            } else {
                let mut hits = list(&a["poses"])
                    .iter()
                    .enumerate()
                    .filter(|(_, p)| p["id"] == r["pose"]);
                let (i, _) = hits.next().ok_or("No matching pose")?;
                if hits.next().is_some() {
                    return Err("Ambiguous pose".into());
                }
                i
            };
            if !self.return_to_custom_study(){return Err("Docking is busy.".into());}
            self.study_reply("study_restore", a);
            self.study.origin = r["origin"].clone();
            self.pose = pose;
            self.heatmap = false;
            self.v.revision += 1;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;

    fn fixture() -> Projects {
        let mut view = Projects::default();
        view.accept(json!({"op":"catalog","current":{"id":"p","rev":1,"name":"Trial","states":[
            {"id":"alpha","name":"State A","filename":"sample.sdf","binding":{"record":0},"canonical":"CCO","properties":{"formula":"C2H6O"}},
            {"id":"bravo","name":"State B","filename":"sample.sdf","binding":{"record":1},"canonical":"CO","properties":{"formula":"CH4O"}}
        ],"results":[],"assays":[]}}));
        view
    }
    #[test]
    fn opening_checks_the_preview_identity_even_at_the_same_index() {
        let mut view = fixture();
        let current = &mut view.data["current"];
        let binding =
            json!({"record":0,"sourceSHA256":"a".repeat(64),"graphSHA256":"c".repeat(64)});
        current["states"][0]["binding"] = binding.clone();
        let mut reply = json!({"submittedDraft":{"op":"open","project":"p","rev":1,"state":"alpha","destination":"workspace"},
            "origin":{"project":"p","rev":1,"state":"alpha","binding":binding},
            "current":current,"destination":"workspace","record":0,"document":{"identity":binding}});
        assert!(view.matches_open(&reply));
        reply["document"]["identity"]["sourceSHA256"] = "b".repeat(64).into();
        assert!(!view.matches_open(&reply));
        reply["document"] = J::Null;
        assert!(!view.matches_open(&reply));
    }
    #[test]
    fn matching_pose_numbers_are_bound_to_the_requested_archive() {
        let mut view=fixture();
        let p=&mut view.data["current"];
        p["results"]=json!([{"id":"study2","state":"alpha","summary":{"archive":"b","poses":[{"id":"1.2","run":1,"rank":2}]}}]);
        let mut reply=json!({"op":"pose","selected":"alpha","current":p,"pose":"1.2",
            "poseSource":{"state":"alpha","study":"study2","archive":"b","start":1704,"run":1,"rank":2},
            "submittedDraft":{"op":"pose","project":"p","rev":1,"id":"study2","state":"alpha","pose":"1.2"}});
        view.accept(reply.clone());
        let info=pose_identity(&view.pending).unwrap();
        for label in ["State A","study2","1704","Run 1","Pose 2"] {assert!(info.contains(label));}
        reply["submittedDraft"]["id"]="study1".into();
        view.accept(reply);
        assert!(view.pending.is_null());
    }
    #[test]
    fn reference_requires_unique_state_or_explicit_choice_and_fresh_reply() {
        let mut view = fixture();
        view.choose("bravo");
        let mut rows = vec![json!({"id":"one","row":{"state":"alpha"}})];
        let a = &mut view.research;
        a.focus_reference(&rows, "bravo", "");
        assert!(a.reference_id().is_empty());
        rows.push(json!({"id":"two","row":{"state":"bravo"}}));
        a.focus_reference(&rows, "bravo", "");
        assert_eq!(a.reference_id(), "two");
        rows.push(json!({"id":"three","row":{"state":"bravo"}}));
        a.focus_reference(&rows, "bravo", "");
        assert!(a.reference_id().is_empty());
        a.focus_reference(&rows, "bravo", "three");
        rows.reverse();
        let mut p = json!({"id":"p","rev":1,"assays":rows});
        let mut r = json!({"op":"analysis","submittedDraft":{"project":"p","rev":1,
            "op":"analysis","state":"bravo","reference":"three","descriptor":"clogp","counter":"","counterConstruct":""},
            "analysis":{"id":"p","revision":1,"selected":"bravo","sar":{"reference":"three",
                "descriptor":"clogp","counter":"","counterConstruct":""}}});
        assert!(a.matches_reply(&p,"bravo",&r));
        assert!(!a.matches_reply(&p,"alpha",&r));
        for k in ["reference","descriptor","counter","counterConstruct"] {
            let mut other = r.clone();
            other["analysis"]["sar"][k] = "different".into();
            assert!(!a.matches_reply(&p,"bravo",&other));
        }
        a.accept(r["analysis"].clone());
        let mut report = r.clone();
        report["op"] = "report".into();
        report["submittedDraft"]["op"] = "report".into();
        report["download"] = "<html/>".into();
        report["current"] = p.clone();
        assert!(a.matches_reply(&p,"bravo",&report));
        report["analysis"]["scenario"] = json!({});
        assert!(!a.matches_reply(&p,"bravo",&report));
        report["analysis"]["scenario"] = J::Null;
        report["analysis"]["selected"] = "alpha".into();
        assert!(!a.matches_reply(&p,"bravo",&report));
        r["analysis"]["sar"]["reference"]="two".into();
        assert!(!a.matches_reply(&p,"bravo",&r));
        r["analysis"]["sar"]["reference"]="three".into();
        p["rev"]=2.into();
        assert!(!a.matches_reply(&p,"bravo",&r));
        p["rev"]=1.into();
        rows.push(rows[0].clone());
        p["assays"]=json!(rows);
        assert!(!a.matches_reply(&p,"bravo",&r));
        a.focus_reference(&rows,"bravo","three");
        assert!(a.reference_id().is_empty());
        a.focus_reference(&rows,"bravo","one");
        assert_eq!(a.reference_id(),"one");
        a.focus_reference(&rows,"bravo","deleted");
        assert!(a.reference_id().is_empty());
        r["submittedDraft"]["reference"] = "".into();
        r["analysis"]["sar"] = J::Null;
        assert!(a.matches_reply(&p,"bravo",&r));
        a.focus_reference(&rows,"bravo","one");
        view.choose("alpha");
        assert!(view.research.reference_id().is_empty());
    }

    #[test]
    fn project_selection_is_distinct_from_loaded_source() {
        let mut view = fixture();
        view.origin = json!({"project":"p","rev":1,"state":"alpha","binding":{"record":0}});
        assert!(view.is_loaded(view.active_project_state().unwrap()));
        view.choose("bravo");
        assert!(!view.is_loaded(view.active_project_state().unwrap()));
        assert_eq!(view.origin["state"], "alpha");
        assert!(view.pending.is_null() && view.rx.is_none());
        view.choose("alpha");
        view.origin["rev"]=0.into();
        assert!(!view.is_loaded(view.active_project_state().unwrap()));
    }
    #[test]
    fn registry_actions_follow_exact_selection_at_both_widths() {
        for (width, scale) in [(420., 1.3), (1024., 1.)] {
            let mut view = fixture();
            let mut panel = Panel::new(width);
            panel.scale(scale);
            let mut requests = Vec::new();
            let mut draw = |ui: &mut Ui| {
                let r = view.draw(ui, Some("sample.sdf · Record 2"), false);
                if !r.is_null() {
                    requests.push(r);
                }
            };
            panel.click("State B  ·  #2", &mut draw);
            panel.click("Workspace", &mut draw);
            panel.section("Compounds","Studies",&mut draw);
            panel.click("Add docking archive…", &mut draw);
            panel.section("Studies","Measurements",&mut draw);
            panel.click("Preview CSV…", &mut draw);
            assert_eq!(
                requests[0],
                json!({"op":"open","state":"bravo","destination":"workspace"})
            );
            assert_eq!(requests[1]["pick"], "attach");
            assert_eq!(requests[2]["pick"], "preview");
            assert_eq!(view.measurement["state"], "bravo");
        }
    }

    #[test]
    fn cancelled_reads_discard_queued_success_before_presentation() {
        let mut view = fixture();
        for op in ["analysis", "preview", "report", "export"] {
            let flag = jobs::Cancel::default();
            flag.store(true, std::sync::atomic::Ordering::Relaxed);
            view.cancel = Some(flag);
            let original = view.data.clone();
            view.accept(json!({"op":op, "message":"late", "preview":[1], "analysis":{"selected":1}}));
            assert_eq!(view.status, "Project task cancelled.");
            assert_eq!(view.data, original);
            assert!(view.preview.is_null());
        }
    }

    #[test]
    fn recovery_confirmation_is_bound_to_the_displayed_head() {
        let mut view = fixture();
        let mut p = view.data["current"].clone();
        p["rev"] = 2.into();
        view.accept(json!({"op":"catalog","current":p}));
        let history = json!([{"rev":1, "updated":"earlier", "change":"Created"}]);
        let mut job = J::Null;
        let mut panel = Panel::new(480.);
        let click = |view: &mut Projects, panel: &mut Panel, job: &mut J, name: &str| {
            panel.click(name, |ui| project_options(ui, &view.data["current"], &history,
                &mut view.draft, &mut view.recovery, job));
        };
        click(&mut view, &mut panel, &mut job, "Recover…");
        assert_eq!(view.recovery["rev"], 2);
        let outdated = view.recovery.clone();
        p["rev"] = 3.into();
        view.accept(json!({"op":"catalog","current":p}));
        assert!(view.recovery.is_null());
        view.recovery = outdated;
        panel.show(|ui| project_options(ui, &p, &history, &mut view.draft, &mut view.recovery, &mut job));
        assert!(!panel.labels.iter().any(|(s,_,_)|s=="Confirm recovery"));
        click(&mut view, &mut panel, &mut job, "Recover…");
        click(&mut view, &mut panel, &mut job, "Confirm recovery");
        assert_eq!(job,json!({"op":"recover","version":1,"project":"p","rev":3}));
        assert!(view.recovery.is_null());
    }

    #[test]
    fn report_belongs_to_the_selected_revision_and_leaves_the_draft_intact() {
        let mut view = fixture();
        view.draft["name"] = "Unsaved".into();
        view.data["current"]["states"][0]["binding"]["sourceSHA256"] = "a".repeat(64).into();
        view.data["current"]["states"][0]["original"] = "b".repeat(64).into();
        let r = json!({"op":"study_report", "document":"mock",
            "studyReport":{"project":"p","rev":1,"state":"alpha","schema":"oxiranyl-study-report/1","archives":[],
             "source":"a".repeat(64),"original":"b".repeat(64),"record":1}});
        for (k, value) in [
            ("source", json!("c".repeat(64))),
            ("record", json!(2)),
            ("original", json!("c".repeat(64))),
        ] {
            let mut wrong = r.clone();
            wrong["studyReport"][k] = value;
            assert!(!study_report::matches(
                &wrong,
                &view.data["current"],
                "alpha"
            ));
        }
        view.accept(r.clone());
        assert_eq!(view.study_reply, r);
        let cancelled = jobs::Cancel::default();
        cancelled.store(true, std::sync::atomic::Ordering::Relaxed);
        view.cancel = Some(cancelled);
        view.accept(r.clone());
        assert!(view.study_reply.is_null());
        assert_eq!(view.status, "Study check cancelled.");
        view.cancel = None;
        view.accept(r.clone());
        assert_eq!(view.draft["name"], "Unsaved");
        view.choose("bravo");
        assert!(view.study_reply.is_null());
        view.accept(r.clone());
        assert!(view.study_reply.is_null());
        view.choose("alpha");
        view.data["current"]["rev"] = 2.into();
        view.accept(r);
        assert!(view.study_reply.is_null());
    }

    #[test]
    fn studies_reopen_exact_pose_and_offer_checked_export() {
        for width in [420., 1024.] {
            let mut view = Projects::default();
            view.sample_page(0);
            view.sample_page(2);
            let mut panel = Panel::new(width);
            let mut jobs = Vec::new();
            let mut draw = |ui: &mut Ui| {
                let job = view.draw(ui, None, false);
                if !job.is_null() { jobs.push(job); }
            };
            panel.click("Run 1 · Pose 2 · Archive 1", &mut draw);
            panel.click("Export checked report…", &mut draw);
            panel.click("Check study links", &mut draw);
            assert_eq!(jobs[0], json!({"op":"pose","state":"alpha","id":"example","pose":"1.2"}));
            assert_eq!(jobs[1], json!({"saveStudyReport":true}));
            assert_eq!(jobs[2], json!({"op":"study_report","state":"alpha"}));
        }
    }

    #[test]
    fn registry_copy_is_independent_of_project_selection_and_drafts() {
        for width in [410., 1024.] {
            let mut view = fixture();
            view.choose("bravo");
            view.page = 4;
            view.draft["name"] = json!("unsaved");
            view.preview = json!({"token":"kept"});
            let previous = view.data.clone();
            let mut panel = Panel::new(width);
            let mut job = J::Null;
            panel.click("Back up all projects", |ui| {
                let r = view.draw(ui, None, false);
                if r.is_object() { job = r; }
            });
            assert_eq!(job, json!({"op":"backup_registry"}));
            let name = format!("registry-20261228T012345123456Z-{}.sqlite3","a".repeat(64));
            view.accept(json!({"op":"backup_registry","backup":{"name":name,"projects":2,"revisions":104,"blobs":8}}));
            panel.click("Check copy", |ui| {
                let r = view.draw(ui, None, false);
                if r.is_object() { job = r; }
            });
            assert_eq!(job, json!({"op":"check_backup","name":name}));
            view.accept(json!({"op":"list_backups","backups":[]}));
            panel.show(|ui| { view.draw(ui, None, false); });
            panel.label("No completed registry copies found.");
            assert_eq!(view.data, previous);
            assert_eq!(view.selected, "bravo");
            assert_eq!(view.draft["name"], "unsaved");
            assert_eq!(view.preview["token"], "kept");
            assert_eq!(view.page, 4);
            view.data = J::Null;
            panel.click("Find copies", |ui| {
                let r = view.draw(ui, None, false);
                if r.is_object() { job = r; }
            });
            assert_eq!(job, json!({"op":"list_backups"}));
        }
    }

    #[test]
    fn saved_index_distinguishes_legacy_pending_and_flagged_runs() {
        let mut panel = crate::ui_test::Panel::new(365.);
        let mut record = json!({"key":"fixture","complete":1,"statuses":["Recorded","Pending"]});
        panel.show(|ui| saved_schedule(ui, &record));
        panel.label("Historical summary · readings unavailable");
        record["runs"] = json!([
            {"temperature":298,"seed":42,"samples":51,"late":1,"status":"Incomplete diagnostics",
             "flags":["Check late window"]},
            {"temperature":350,"seed":42,"status":"Pending"}]);
        panel.show(|ui| saved_schedule(ui, &record));
        for text in [
            "1 of 2 complete",
            "1 for review",
            "298 K  ·  Seed 42",
            "350 K  ·  Seed 42",
            "Pending",
            "51 samples  ·  1 of 5 late NPT readings",
            "Check late window",
        ] {
            panel.label(text);
        }
    }

    #[test]
    fn choose_b_then_compare_never_sends_the_first_row_for_a() {
        for (width, scale) in [(435., 1.25), (1050., 1.)] {
            let mut view = fixture();
            view.sample_page(5);
            let mut panel = Panel::new(width);
            panel.scale(scale);
            let mut requests = Vec::new();
            let mut draw = |ui: &mut Ui| {
                let r = view.draw(ui, None, false);
                if !r.is_null() { requests.push(r); }
            };
            panel.click("State B  ·  #2", &mut draw);
            panel.click("Compare series", &mut draw);
            assert_eq!(requests.len(), 1);
            assert_eq!(requests[0]["reference"], "second");
            assert_eq!(requests[0]["state"], "bravo");
        }
    }

    #[test]
    fn project_research_controls_and_destinations() {
        for (width, scale) in [(435., 1.25), (1050., 1.)] {
            let mut view = fixture();
            view.sample_page(5);
            let mut panel = Panel::new(width);
            panel.scale(scale);
            let mut requests = Vec::new();
            let mut draw = |ui: &mut Ui| {
                let r = view.draw(ui, None, false);
                if !r.is_null() {
                    requests.push(r);
                }
            };
            panel.click("Compare series", &mut draw);
            panel.section("SAR","BBB forms",&mut draw);
            panel.click("Compare saved forms", &mut draw);
            panel.section("BBB forms","Ionization",&mut draw);
            panel.click("Calculate scenario", &mut draw);
            assert_eq!(requests.len(), 3);
            assert!(requests
                .iter()
                .all(|r| r["op"] == "analysis" && r["state"] == "alpha"));
            assert_eq!(requests[2]["scenario"]["mode"], "acid");
            view.send(json!({"op":"attach","text":"example"}));
            assert!(view.rx.is_none());
            assert_eq!(view.confirm["project"], "p");
            view.choose("bravo");
            assert!(view.research.empty());
        }
    }
    #[test]
    fn preview_clears_on_switch_or_replacement_and_restore_waits() {
        let mut view = fixture();
        view.page = 3;
        view.preview = json!({"token":"a","preview":[]});
        let mut panel = Panel::new(640.);
        panel.click("Preview CSV…", |ui| {
            view.draw(ui, None, false);
        });
        assert!(view.preview.is_null());
        view.preview = json!({"token":"b"});
        view.choose("bravo");
        assert!(view.preview.is_null());
        view.accept(json!({"op":"resolve","current":{"id":"other"},"archive":"pending"}));
        assert_eq!(view.pending["archive"], "pending");
        assert_eq!(view.data["current"]["id"], "p");
        view.compounds();
        assert_eq!(view.page, 0);
    }
}
