//! Guided local study for the packaged Mac. All computation runs off the UI thread.
use super::*;
use glam::Vec3;
use serde_json::json;
mod protocol;
mod eligibility;
mod receptor;
#[cfg(target_os="macos")]
mod preparation;
#[cfg(target_os="macos")]
mod inspection;
#[cfg(target_os="macos")]
mod cavities;
#[cfg(target_os="macos")]
pub(crate) use cavities::SiteMarker;
#[cfg(target_os="macos")]
mod starts;
mod subunits;
pub(crate) mod ensemble;
mod box_tools;
mod pocket_review;
mod reference_delta;
pub(crate) use protocol::dashboard;

// Inclusive on-disk UTF-8 limit shared with chemflow.study_plan.ARCHIVE_BYTES.
pub const ARCHIVE_BYTES: usize = 64_000_000;
pub fn encode_archive(value: &J) -> std::io::Result<Vec<u8>> {
    struct Bounded(Vec<u8>);
    impl std::io::Write for Bounded {
        fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
            if data.len() > ARCHIVE_BYTES - self.0.len() {
                return Err(std::io::Error::other("Study exceeds 64,000,000 bytes."));
            }
            self.0.extend_from_slice(data);
            Ok(data.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut out = Bounded(Vec::new());
    serde_json::to_writer(&mut out, value)?;
    Ok(out.0)
}
pub fn save_archive(name: &str, value: &J) -> String {
    match encode_archive(value) {
        Ok(bytes) => crate::dialogs::save_owned(name, bytes),
        Err(_) => "Could not encode study within 64,000,000 bytes. No file was changed.".into(),
    }
}
pub fn suffix(name: &str) -> String {
    format!(
        ".{}",
        name.rsplit('.').next().unwrap_or_default().to_lowercase()
    )
}

// Drafts contain the original input text and settings only. Worker responses,
// transient previews, review state and authorization are never restored.
#[derive(Default,serde::Serialize,serde::Deserialize)]
pub struct Wizard {
    pub page: usize,
    protocol: protocol::Protocol,
    #[serde(default)]
    start_seed: Option<u64>,
    #[cfg(target_os="macos")]
    #[serde(skip)]
    starts: starts::Survey,
    #[serde(default)]
    scope: receptor::Selection,
    #[serde(skip)]
    subunit_query:String,
    protein: String,
    coordinates: String,
    model_index: usize,
    #[serde(skip)]
    model_count: usize,
    #[serde(skip)]
    pub preview: variant::Editor,
    #[cfg(target_os="macos")]
    #[serde(skip)]
    local: preparation::Preparation,
    #[cfg(target_os="macos")]
    #[serde(skip)]
    inspection: Option<inspection::Inspection>,
    #[cfg(target_os="macos")]
    #[serde(skip)]
    inspected_site:J,
    #[serde(skip)]
    suggestions: Option<pocket_review::Suggestions>,
    #[cfg(target_os="macos")]
    #[serde(skip)]
    voids: cavities::Search,
    #[serde(default)]
    void_site:J,
    #[serde(skip)]
    edit_trace:J,
    #[serde(skip)]
    pub edit_atom: usize,
    #[serde(skip)]
    pub edit_visible: bool,
    #[serde(skip)]
    edit_element: usize,
    #[serde(skip)]
    pending_edit: Option<String>,
    #[serde(skip)]
    confirm_variant: bool,
    filename: String,
    original_sha: String,
    receptor: String,
    prepared: String,
    #[serde(skip)]
    pub(crate) origin: J,
    ligand: String,
    ligand_file: String,
    record: usize,
    #[serde(skip)]
    entries: J,
    #[serde(skip)]
    review: J,
    #[serde(skip)]
    error: String,
    #[serde(skip)]
    comparison: String,
    #[serde(skip)]
    pub catalog: Option<pocket::Catalog>,
    pub cloud: bool,
    pub labels: bool,
    pub box_visible: bool,
    #[serde(skip)]
    pub approved: bool,
    #[serde(skip)]
    pub site_confirmed: bool,
    #[serde(skip)]
    box_tools: box_tools::BoxTools,
    #[serde(skip)]
    reuse: bool,
    #[serde(skip)]
    reset: bool,
}

fn data_cutoff(r:&J)->f32 {r["analysis"]["cutoff"].as_f64().unwrap_or(2.) as f32}

fn valid_pose_edit(data: &J, binding: &J, archive: &J) -> bool {
    let Some(index) = binding["pose"].as_u64() else { return false; };
    let atoms = list(&archive["poses"][index as usize]["atoms"]);
    let frames = list(&data["frames"]);
    let xyz = |v:&J| v.as_f64().is_some_and(|x| x.is_finite() && x.abs() < 100000.);
    data["binding"] == *binding && data["converged"] == true
        && binding["atom"].as_u64().is_some_and(|i| (i as usize) < atoms.len())
        && ["atom","element","pose","outputSHA256"].iter().all(|&k| data[k]==binding[k])
        && ["before","element","sourceFormula","formula","block"].iter()
            .all(|&k| data[k].as_str().is_some_and(|s| !s.is_empty()))
        && (2..=101).contains(&frames.len())
        && frames.iter().all(|frame| {
            let points=list(&frame["xyz"]);
            frame["energy"].as_f64().is_some_and(f64::is_finite) && points.len()==atoms.len()
                && points.iter().all(|p| list(p).len()==3 && list(p).iter().all(xyz))
        })
        && list(&frames[0]["xyz"]).iter().zip(atoms).all(|(p,a)| *p==a[1])
}

impl Wizard {
    pub(crate) fn empty_setup(&self) -> bool {
        self.coordinates.is_empty()
            && self.ligand.is_empty()
            && self.filename.is_empty()
            && self.receptor.is_empty()
    }
    fn edit_binding(&self, r: &J, pose: usize, file: &str, record: usize) -> J {
        json!({"archiveSHA256":r["archiveSHA256"],"ligandSHA256":r["ligandSHA256"],
               "outputSHA256":r["outputSHA256"],"record":record,"suffix":suffix(file),
               "atom":self.edit_atom,"pose":pose,"element":variant::ELEMENTS[self.edit_element]})
    }

    fn load_verified_inputs(&mut self,r:&J){
        let f=&r["inputs"];
        if r["schema"] != "oxiranyl-mac-study/3" || r["review"]["portable"] != true || !f.is_object(){return;}
        let p=&r["review"];
        let s=&p["settings"];
        let text=|v:&J| v.as_str().unwrap_or_default().to_owned();
        self.protein=text(&f["protein"]);
        self.coordinates=text(&f["coordinates"]);
        self.receptor=text(&f["receptor"]);
        self.scope.sync(&r["model"]);
        self.reset_starts();
        self.start_seed=p["embeddingSeed"].as_u64();
        self.ligand=text(&f["ligand"]);
        self.prepared="Verified receptor.pdbqt".into();
        self.filename=format!("Model.{}",self.protein);
        self.ligand_file=format!("Ligand{}",text(&p["suffix"]));
        self.original_sha=text(&p["originalSHA256"]);
        self.model_index=p["modelIndex"].as_u64().unwrap_or(0) as usize;
        self.model_count=r["model"]["modelCount"].as_u64().unwrap_or(1) as usize;
        self.record=p["record"].as_u64().unwrap_or(0) as usize;
        let t=&mut self.protocol;
        t.portable=true;
        t.reference=text(&f["reference"]);
        t.same_frame = !t.reference.is_empty();
        if t.same_frame{t.name="Included reference".into();}
        t.atom=p["atomIndex"].as_u64().map(|v|v as usize);
        self.void_site=p["cavity"].clone();
        t.site=match p["site"].as_str(){Some("cavity")=>"cavity",Some("atom")=>"atom",Some("residue")=>"residue",Some("component")=>"component",Some("model")=>"model",_=>"manual"};
        t.anchor=p["anchor"].as_u64().map(|v|v as usize);
        t.seed=s["seed"].as_u64().unwrap_or(1701) as u32;
        t.runs=s["runs"].as_u64().unwrap_or(1) as u32;
        t.modes=s["modes"].as_u64().unwrap_or(5) as u32;
        t.effort=s["effort"].as_u64().unwrap_or(4) as u32;
        t.cpu=s["cpu"].as_u64().unwrap_or(2) as u32;
        t.cutoff=data_cutoff(r);
        self.box_tools.resume(t,true);
    }
    pub fn export_subject(&self, data: &J) -> String {
        let mut items = vec!["Custom study".to_owned()];
        for name in [&self.filename, &self.ligand_file] {
            if !name.is_empty() {
                items.push(name.clone());
            }
        }
        if let Some(index) = data["review"]["record"]
            .as_u64()
            .and_then(|v| v.checked_add(1))
        {
            items.push(format!("ligand record {index}"));
        } else if !self.ligand_file.is_empty() {
            items.push(format!("ligand record {}", self.record + 1));
        }
        items.join(" · ")
    }
    pub fn restore_request(&self)->Option<J>{
        let p=&self.protocol;
        if self.coordinates.is_empty() || self.coordinates.len()>24_000_000 ||
            !matches!(self.protein.as_str(),"pdb"|"cif") || self.model_index>100_000 ||
            self.receptor.len()>12_000_000 || self.ligand.len()>8*1024*1024 ||
            self.record>1_000_000 || self.page>3 || p.reference.len()>300_000 ||
            !(1..=8).contains(&p.runs) || !(1..=2_000_000_000).contains(&p.seed) ||
            !(1..=20).contains(&p.modes) || !(1..=32).contains(&p.effort) ||
            !(1..=4).contains(&p.cpu) || !(0.5..=5.).contains(&p.cutoff) ||
            (self.page>0 && self.receptor.is_empty()) || (self.page>1 && self.ligand.trim().is_empty()) {return None;}
        Some(json!({"action":"study_structure","protein":self.protein,"coordinates":self.coordinates,
            "modelIndex":self.model_index,"originalSHA256":self.original_sha,"receptorSelection":self.scope.applied}))
    }
    pub fn resume_draft(&mut self,model:&J){
        self.invalidate();
        self.page=self.page.min(2);
        if !self.scope.applied.is_object() || self.scope.applied!=model["receptorScope"]["selection"] {
            self.require_chain_review();
        }
        self.model_count=model["modelCount"].as_u64().unwrap_or(1) as usize;
        let p=&mut self.protocol;
        p.same_frame=false;
        let valid=match (p.site,p.anchor){
            ("model"|"manual",None)=>true,
            ("cavity",_)=>true, // Never silently demote a stale or malformed proposal to manual.
            ("component",Some(i))=>i<list(&model["components"]).len(),
            ("residue",Some(i))=>i<list(&model["rows"]).len(),
            ("atom",Some(i))=>i<list(&model["rows"]).len() && p.atom.is_some_and(|j|j<list(&model["rows"][i][2]).len()),
            _=>false
        };
        if !valid {p.anchor=None;p.site="manual";}
        if p.site!="atom" { p.atom=None; }
        self.box_tools.resume(p,false);
    }
    fn require_chain_review(&mut self) {
        self.scope=Default::default();
        self.page=0;
        self.protocol=Default::default();
        self.receptor.clear();
        self.prepared.clear();
        self.box_visible=false;
        self.invalidate();
    }
    pub fn fingerprint(&self,state:&mut impl std::hash::Hasher){
        use std::hash::Hash;
        for s in [&self.protein,&self.original_sha,&self.coordinates,&self.receptor,&self.ligand,&self.ligand_file,
            &self.prepared,&self.filename,&self.protocol.reference,&self.protocol.name] {s.hash(state);}
        self.start_seed.hash(state);
        self.scope.applied.to_string().hash(state);
        if self.protocol.site=="cavity" { self.void_site.to_string().hash(state); }
        (self.protocol.settings().to_string(),self.page,self.record,self.model_index,self.protocol.site,
             self.protocol.anchor,self.protocol.atom,self.box_visible,self.protocol.portable).hash(state);
    }

    pub fn input_molecule(&self) -> Option<(&str, &str, usize)> {
        (!self.ligand.is_empty()
            && matches!(
                suffix(&self.ligand_file).as_str(),
                ".mol" | ".sdf" | ".cdxml"
            ))
        .then_some((&self.ligand_file, &self.ligand, self.record))
    }
    fn reset_starts(&mut self) {
        self.start_seed=None;
        #[cfg(target_os="macos")]
        {self.starts=starts::Survey::default();}
    }
    fn invalidate(&mut self) {
        self.protocol.clear_proposal();
        #[cfg(target_os="macos")]
        self.local.clear_draft();
        self.comparison.clear();
        self.review = J::Null;
        self.approved = false;
        self.site_confirmed = false;
        self.error.clear();
    }

    fn storage_controls(&mut self, ui:&mut Ui) {
        if ui.checkbox(&mut self.protocol.portable,"Include exact inputs in study").changed() {self.invalidate();}
        let note=match (self.protocol.site,self.protocol.portable) {
            ("cavity",false)=>"Review paused · exact inputs required for void reconstruction.",
            ("cavity",true)=>"Exact inputs included for void reconstruction.",
            _=>"Optional storage."
        };
        ui.label(note);
        small(ui,"Stores source files, receptor and prepared ligand unencrypted in saved results and local recovery. Use public or synthetic inputs only.");
    }

    fn payload(&self, jobs: &Jobs, action: &str) -> J {
        json!({"action":action,"protein":self.protein,"coordinates":self.coordinates,
           "modelIndex":self.model_index,"originalSHA256":self.original_sha,"receptor":self.receptor,"receptorSelection":self.scope.applied,
           "ligand":self.ligand,"suffix":suffix(&self.ligand_file),"record":self.record,
           "embeddingSeed":self.review["embeddingSeed"].as_u64().or(self.start_seed).unwrap_or(1700),
           "center":jobs.center,"size":jobs.size,"confirmed":action=="study_dock" && self.approved && self.site_confirmed && self.review["review"].is_string(),
           "cavityID":if self.protocol.site=="cavity" {self.void_site["candidate"]["identity"].clone()}else{J::Null},
           "site":self.protocol.site,"anchor":self.protocol.anchor,"atomIndex":self.protocol.atom,"settings":self.protocol.settings(),"portable":self.protocol.portable,
           "reference":self.protocol.reference,"sameFrame":self.protocol.same_frame,"review":self.review["review"]})
    }
}

fn accepts_protein(reader:bool, pending:bool, occupied:bool,system:usize,page:usize)->bool {
    reader && !pending && !occupied && system==4 && page==0
}
#[test]
fn protein_drop_only_in_an_empty_ready_wizard(){
    assert!(accepts_protein(true,false,false,4,0));
    for (reader,pending,occupied,system,page) in [(false,false,false,4,0),(true,true,false,4,0),
        (true,false,true,4,0),(true,false,false,2,0),(true,false,false,4,1)] {
        assert!(!accepts_protein(reader,pending,occupied,system,page));
    }
}
fn dropped_protein(files:&[egui::DroppedFile])->Result<(String,String),String>{
    let [one]=files else {return Err("Drop one local protein file at a time.".into())};
    let path=one.path.as_deref().ok_or("Choose a local PDB or mmCIF file.")?;
    if !path.extension().and_then(|e|e.to_str()).is_some_and(|ext| ["pdb","cif","mmcif"].iter().any(|e|ext.eq_ignore_ascii_case(e))) {
        return Err("Drop a PDB or mmCIF. For study JSON use Open saved study.".into())
    }
    if !path.is_file(){return Err("Choose a regular protein file.".into())}
    jobs::read_text_file(path,24_000_000)
}

#[test]
fn protein_drop_rejects_pathless_multiple_and_archives(){
    let mut d=egui::DroppedFile::default();
    assert!(dropped_protein(std::slice::from_ref(&d)).is_err());
    d.path=Some("study.json".into());
    assert!(dropped_protein(std::slice::from_ref(&d)).unwrap_err().contains("saved study"));
    assert!(dropped_protein(&[d.clone(),d]).unwrap_err().contains("one local"));
}
impl App {
    fn workspace_ready_for_docking(&self) -> bool {
        self.file_error.is_none() && !self.editor.active() && !self.jobs.busy()
    }

    // Only a portable archive has a verified link to its original record.
    fn pose_edit_source(&self) -> Option<(&str, &str, usize)> {
        let plan = &self.jobs.custom["review"];
        if self.jobs.custom["schema"] != "oxiranyl-mac-study/3" || plan["portable"] != true {
            return None;
        }
        let (name, source, record) = (&self.study.ligand_file, &self.study.ligand, self.study.record);
        if source.is_empty() || (plan["record"].is_number() && plan["record"] != record)
            || (plan["suffix"].is_string() && plan["suffix"] != suffix(name)) {
            return None;
        }
        Some((name,source,record))
    }

    fn inspect_candidate(&mut self,name:String,data:String,sha:String){
        #[cfg(target_os="macos")]
        self.inspect_file(name,data,sha,0);
        #[cfg(not(target_os="macos"))]
        self.choose_model(name,data,sha);
    }

    fn choose_model(&mut self, name: String, data: String, sha: String) {
        self.study = Wizard {
            protein: if suffix(name.to_lowercase().trim_end_matches(".gz")) == ".pdb" {
                "pdb"
            } else {
                "cif"
            }
            .into(),
            filename: name,
            coordinates: data,
            original_sha: sha,
            ..Default::default()
        };
        self.custom = None;
        self.jobs.custom = J::Null;
        self.inspector = true;
        self.v.revision += 1;
        self.jobs
            .submit(self.study.payload(&self.jobs, "study_structure"));
    }

    fn check_reused_model(&mut self) {
        if !self.study.scope.applied.is_object() ||
            self.study.scope.applied!=self.jobs.custom["receptorScope"]["selection"] {
            self.study.require_chain_review();
            self.custom=None;
            self.study.catalog=None;
            self.jobs.custom=J::Null;
            self.jobs.submit(self.study.payload(&self.jobs,"study_structure"));
        }
    }

    pub(crate) fn drop_protein(&mut self, files:&[egui::DroppedFile]) {
        let pending=self.jobs.busy() || dialogs::pending();
        #[cfg(target_os="macos")]
        let pending=pending || self.study.inspection.is_some();
        let occupied=self.custom.is_some() || !self.study.coordinates.is_empty() || !self.study.filename.is_empty();
        let reader=jobs::extended_reader();
        if !accepts_protein(reader,pending,occupied,self.system,self.study.page) {
            self.jobs.status=if !reader {"Protein import requires the bundled study reader."}
                else if pending {"Finish the current operation before dropping a protein."}
                else {"Use an empty New study → Protein. Current study unchanged."}.into();
            return;
        }
        match dropped_protein(files) {
            Ok((name,text))=>{self.inspector=true; self.inspect_candidate(name,text,String::new());}
            Err(msg)=>self.jobs.status=msg,
        }
    }

    fn load_protein(&mut self) {
        pick(&["pdb", "cif", "mmcif"], 24_000_000, |app, choice| match choice {
            Ok((n, text)) => app.inspect_candidate(n, text, String::new()),
            Err(e) => app.study.error = e,
        });
    }

    pub fn study_reply(&mut self, action: &str, data: J) {
        #[cfg(target_os="macos")]
        if action=="study_cavities" {self.void_reply(data);return;}
        #[cfg(target_os="macos")]
        if action=="study_starts" {
            self.study.receive_starts(data, &self.jobs);
            return;
        }
        #[cfg(target_os="macos")]
        if matches!(action,"study_inspect"|"study_resolve"){
            self.inspection_reply(action,data);
            return;
        }
        #[cfg(target_os="macos")]
        if action=="study_prepare_receptor" {
            if self.system==4 && self.tab==0 && !self.jobs.cancel.load(std::sync::atomic::Ordering::Relaxed) {
                self.study.prepared_reply(&self.jobs.custom,data,&self.jobs.status);
                if self.study.local.has_draft(){self.jobs.status="Review the proposed receptor on the Protein step.".into();}
            } else {
                self.study.local.clear_draft();
                self.jobs.status="Preparation discarded. Current receptor unchanged.".into();
            }
            return;
        }
        let pending = if action == "study_pose_edit" { self.study.pending_edit.take() } else { None };
        if data.is_null() {
            self.study.error = self.jobs.status.clone();
            self.study.approved = false;
            self.study.site_confirmed = false;
            return;
        }
        self.study.error.clear();
        match action {
            "study_regroup" | "study_replay" => {
                if data["archive"]!=self.jobs.custom["archiveSHA256"] || self.study.page!=4 {
                    self.study.error="Study changed. Response discarded.".into();
                    return;
                }
                if action=="study_regroup" {
                    self.study.protocol.derived=data;
                    self.study.protocol.family=None;
                    self.jobs.status="Recalculated pose families. Original results preserved.".into();
                }else {
                    self.study.review=data["review"].clone();
                    self.study.page=3;
                    self.study.approved=false;
                    self.study.site_confirmed=false;
                    self.study.protocol.derived=J::Null;
                    self.jobs.custom=self.jobs.custom["model"].take();
                    self.jobs.custom["action"]=json!("structure");
                    self.study.box_visible=true;
                    self.pose=0;
                    self.pocket.active=false;
                    self.v.revision+=1;
                    self.jobs.status="Prepared input hashes match. Confirm the new plan before running.".into();
                }
            }
            "study_pose_edit" => {
                let matches = self.pose_edit_source().is_some_and(|(name,source,record)| {
                    let r = &self.jobs.custom;
                    let binding = self.study.edit_binding(r, self.pose, name, record);
                    pending.as_deref() == Some(source) && valid_pose_edit(&data, &binding, r)
                });
                if self.system==4 && self.tab==0 && self.study.page==4 && matches {
                    self.study.confirm_variant=false;
                    self.study.edit_trace=pocket_review::trace(&self.jobs.custom["model"],&data).unwrap_or(J::Null);
                    self.study.preview.ready(data,&self.jobs.status);
                    self.study.preview.play_from_pose();
                    self.study.edit_visible=false;
                    self.v.style=3;
                    self.pocket.details=true;
                    self.study.cloud=false;
                    self.study.labels=true;
                    self.pocket.active=true;
                    self.v.overlay=false;
                    self.v.revision+=1;
                } else {
                    self.study.error="Study, ligand record or selection changed, or the preview was incomplete. Edit discarded.".into();
                }
            }
            "study_library" => {
                if list(&data["entries"]).is_empty() {
                    self.study.error="No local protein files. Import or download a PDB or mmCIF in Structure Library, then refresh.".into();
                }
                self.study.entries = data;
            }
            "study_select" => self.inspect_candidate(
                data["name"].as_str().unwrap().into(),
                data["coordinates"].as_str().unwrap().into(),
                data["originalSHA256"].as_str().unwrap().into(),
            ),
            "study_structure" | "study_dock" | "study_restore" => {
                self.rotate_recovery();
                let result = action != "study_structure";
                let model = if result { &data["model"] } else { &data };
                let p = Arc::new(Protein::read(&model["rows"], &model["ranges"]));
                if action == "study_restore" {
                    self.study = Wizard::default();
                    self.study.load_verified_inputs(&data);
                }
                if result && self.system == 4 {
                    self.v.overlay = self
                        .reference
                        .as_ref()
                        .and_then(|r| r.overlay(&data))
                        .is_some();
                }
                self.study.comparison.clear();
                self.custom_selection=None;
                self.study.catalog = Some(pocket::Catalog::custom(model));
                if !result {
                    if self.study.scope.applied != model["receptorScope"]["selection"] {
                        self.study.protocol=Default::default();
                        self.study.invalidate();
                        self.study.prepared.clear();
                        self.study.receptor.clear();
                        self.study.box_visible=false;
                    }
                    self.study.scope.sync(model);
                    self.study.model_count=model["modelCount"].as_u64().unwrap_or(1) as usize;
                    self.jobs.center = p.center.to_array();
                    self.jobs.size = 20.;
                    self.study.protocol.clear_proposal();
                    self.study.box_tools = Default::default();
                }
                self.leave_chain_preview();
                self.custom = Some(p);
                self.jobs.custom = data;
                self.study.page = if result { 4 } else { 0 };
                self.study.protocol.family=None;
                self.study.protocol.derived=J::Null;
                self.study.protocol.regroup_cutoff=data_cutoff(&self.jobs.custom);
                self.study.labels = result && !list(&self.jobs.custom["poses"]).is_empty();
                if self.system==4 { self.pocket.active=self.study.labels; }
                if result {
                    self.jobs.center=vec3(&self.jobs.custom["center"]).to_array();
                    self.jobs.size=num(&self.jobs.custom["size"]) as f32;
                }
                self.study.approved = false;
                self.study.site_confirmed = false;
                self.study.box_visible = false;
                self.v.revision += 1;
                if self.system == 4 {
                    self.pose = 0;
                    self.trial = 0;
                    self.v.reset();
                    self.v.full = !result;
                    if result { self.v.preferred.apply(&mut self.v); } else { self.v.style=1; }
                }
                self.jobs.status = if action == "study_restore" {
                    "Opened saved study. No calculation performed."
                } else if result && self.jobs.custom["status"]=="Incomplete" {
                    "Incomplete batch. Save the search history before starting over."
                } else if result {
                    "Docking complete. Save results before starting over."
                } else {
                    "Protein loaded."
                }
                .into();
            }
            "study_review" => {
                self.study.review = data;
                self.study.page = 3;
                self.study.approved = false;
                self.study.site_confirmed = false;
            }
            _ => (),
        }
    }

    pub fn reopen_study(&mut self) {
        pick(&["json"], ARCHIVE_BYTES as u64, |app, choice| match choice {
            Ok((_, text)) => app
                .jobs
                .submit(json!({"action":"study_restore","saved":text})),
            Err(e) => app.study.error = e,
        });
    }
    pub fn study_start(&mut self, ui: &mut Ui) {
        #[cfg(target_os="macos")]
        if self.study.inspection.is_some(){
            ui.vertical_centered(|ui|{
                ui.add_space(60.);
                title(ui,"Review the protein");
                ui.label("Inspect the candidate before replacing the active setup.");
                if !self.inspector && ui.button("Show inspection").clicked(){self.inspector=true;}
            });
            return
        }
        let width = ui.available_width().min(460.);
        ui.add_space((ui.available_height() * 0.20).min(100.));
        ui.vertical_centered(|ui|{
            ui.set_max_width(width);
            title(ui,"Choose a protein");
            ui.label("Drop one PDB or mmCIF here · up to 24 MB");
            ui.add_space(10.);
            ui.add_enabled_ui(!self.jobs.busy(),|ui|{
                if ui.add(primary_button(ui,"Open protein file…")).clicked(){self.load_protein();}
                if ui.button("Open saved study…").clicked(){self.reopen_study();}
                if self.projects.supports_jump() && ui.button("Use a project pocket…").clicked(){self.jump(41);}
                if ui.button("Use local library…").clicked(){
                    self.inspector=true;
                    self.jobs.submit(json!({"action":"study_library"}));
                }
            });

        });
    }

    pub fn study_panel(&mut self, ui: &mut Ui) {
        #[cfg(target_os="macos")]
        if self.study.inspection.is_some(){self.inspection_panel(ui);return}
        let page = self.study.page;
        let steps = ["Protein", "Ligand", "Site", "Review", "Results"];
        let busy = self.jobs.busy();
        let panes = steps.iter().enumerate().map(|(i, name)| {
            let blocked = if i == page {None} else if busy {Some("Wait for the active task")}
                else if page == 4 {Some("Start a new study to change inputs")}
                else if i > page {Some("Complete the current step first")} else {None};
            appearance::Pane::new(i,name,"Return to this step and clear previous review").unavailable(blocked)
        }).collect::<Vec<_>>();
        let caption = format!("Step {} of 5",page+1);
        if let Some(i) = appearance::views(ui, "setup-step", &caption, page, &panes) {
            if i < page && page < 4 && !busy {
                self.leave_chain_preview();
                #[cfg(target_os="macos")]
                self.study.clear_site_marker();
                self.study.page = i;
                self.study.invalidate();
                self.study.box_visible = i == 2;
            }
        }
        if self.jobs.busy() {
            ui.horizontal_wrapped(|ui| {
                ui.spinner();
                let elapsed = self
                    .jobs
                    .started
                    .map(|t| t.elapsed().as_secs())
                    .unwrap_or(0);
                ui.label(format!(
                    "{}   ·   {elapsed} s",
                    match self.jobs.action.as_str() {
                        "study_cavities" => "Searching protein geometry",
                        "study_starts" => "Comparing ligand starts",
                        "study_prepare_receptor" => "Preparing rigid receptor",
                        "study_dock" => "Running Vina",
                        "study_review" => "Checking inputs",
                        _ => "Loading",
                    }
                ));
            });
            if matches!(self.jobs.action.as_str(),"study_prepare_receptor"|"study_starts"|"study_cavities") && ui.button("Cancel preparation").clicked(){
                self.jobs.cancel.store(true,std::sync::atomic::Ordering::Relaxed);
            }
            if self.jobs.action == "study_dock" && ui.button("Cancel run").clicked() {
                self.ensemble.cancel();
                self.jobs.cancel_dock();
            }
            return;
        }
        self.ensemble_ui(ui);
        if self.jobs.busy(){return}
        if !self.study.error.is_empty() {
            ui.colored_label(appearance::error(ui.visuals().dark_mode), &self.study.error);
        }
        ui.separator();
        match self.study.page {
            0 => self.protein_page(ui),
            1 => self.ligand_page(ui),
            2 => self.box_page(ui),
            3 => self.review_page(ui),
            _ => self.results_page(ui),
        }
    }

    fn protein_page(&mut self, ui: &mut Ui) {
        if self.study.coordinates.is_empty() && self.study.entries.is_null() {
            ui.strong("Start with a protein");
            ui.label("Use a local file or choose a structure from your library.");
            if ui.button("Open Structure Library…").clicked() {
                self.jobs.status = self.library.open(&self.jobs);
            }
            return;
        }
        ui.strong("Protein model");
        #[cfg(target_os="macos")]
        if !self.study.coordinates.is_empty(){
            inspection::provenance(ui,&self.study.coordinates);
            if ui.button("Inspect original…").clicked(){self.inspect_original(self.study.model_index);return}
        }
        if !self.study.coordinates.is_empty() && ui.button("Replace protein…").clicked() {
            self.load_protein();
            return;
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Open library").clicked() {
                self.jobs.status = self.library.open(&self.jobs);
            }
            if ui.button("Refresh local files").clicked() {
                self.jobs.submit(json!({"action":"study_library"}));
            }
        });
        if !list(&self.study.entries["entries"]).is_empty() {
            egui::ScrollArea::vertical()
                .id_salt("local models")
                .max_height(164.)
                .show(ui, |ui| {
                    for f in list(&self.study.entries["entries"]) {
                        if ui
                            .button(f["name"].as_str().unwrap())
                            .on_hover_text(f["sha"].as_str().unwrap())
                            .clicked()
                        {
                            self.jobs.submit(
                                json!({"action":"study_select","name":f["name"],"sha":f["sha"]}),
                            );
                        }
                    }
                });
        }
        if self.study.model_count > 1 {
            ui.label(format!("Protein conformation   ·   {} models", self.study.model_count));
            let mut chosen=self.study.model_index+1;
            ui.horizontal_wrapped(|ui|{
                if ui.add_enabled(chosen>1,egui::Button::new("Previous")).clicked(){chosen-=1;}
                ui.add(egui::DragValue::new(&mut chosen).range(1..=self.study.model_count));
                if ui.add_enabled(chosen<self.study.model_count,egui::Button::new("Next")).clicked(){chosen+=1;}
            });
            small(ui,"In file order. Changing models clears the receptor, box and review.");
            if chosen!=self.study.model_index+1 {
                #[cfg(target_os="macos")]
                self.inspect_original(chosen-1);
                #[cfg(not(target_os="macos"))]
                {
                self.study.model_index=chosen-1;
                self.study.scope=Default::default();
                self.study.protocol=Default::default();
                self.study.invalidate();
                self.study.prepared.clear();
                self.study.receptor.clear();
                self.study.catalog=None;
                self.custom=None;
                self.jobs.custom=J::Null;
                self.v.revision+=1;
                self.jobs.submit(self.study.payload(&self.jobs,"study_structure"));
                }
                return;
            }
        }
        if self.custom.is_none() {
            if list(&self.study.entries["entries"]).is_empty() { small(ui,"No local models. Save a protein in Structure Library, then refresh."); }
            return;
        }
        ui.strong(&self.study.filename);
        ui.label(format!(
            "{} {}   ·   {} residues",
            self.jobs.custom["chains"], if self.jobs.custom["chains"] == 1 {"chain"} else {"chains"}, self.jobs.custom["residues"]
        ));
        small(
            ui,
            &format!("Excluded hetero records   {}", self.jobs.custom["excluded"]),
        );
        if !self.chain_scope(ui) {
            #[cfg(target_os="macos")]
            self.study.clear_site_marker();
            return;
        }
        ui.separator();
        #[cfg(target_os="macos")]
        {
            eligibility::show(ui,&self.jobs.custom,None);
            self.void_panel(ui);
            if self.jobs.busy() || self.study.inspection.is_some(){return;}
            self.study.preparation_ui(ui, &mut self.jobs);
            if self.study.local.has_draft() || self.jobs.busy() {
                return;
            }
        }
        ui.strong("Current receptor");
        small(ui,"Check components, hydrogens, charges and protonation independently. The app checks heavy-atom correspondence.");
        if ui.button("Open reviewed PDBQT…").clicked() {
            pick(&["pdbqt"], 12_000_000, |app, choice| match choice {
                Ok((name, text)) => {
                    app.study.prepared = name;
                    app.study.receptor = text;
                    app.study.invalidate();
                }
                Err(e) => app.study.error = e,
            });
        }
        if self.study.receptor.is_empty() {
            ui.label("Prepare a rigid receptor or open a reviewed PDBQT to continue.");
        } else {
            ui.label(&self.study.prepared);
        }
        if ui
            .add_enabled(
                !self.study.receptor.is_empty() && self.study.error.is_empty(),
                primary_button(ui, "Continue with current receptor"),
            )
            .clicked()
        {
            #[cfg(target_os="macos")]
            self.study.clear_site_marker();
            self.study.page = 1;
        }
    }

    fn ligand_page(&mut self, ui: &mut Ui) {
        let ready = self.workspace_ready_for_docking();
        if self.editor.active() {
            small(ui, "Finish the Workspace edit with Apply as copy or Discard before using the record.");
        }
        let w = &mut self.study;
        ui.strong("One ligand");
        let record = format!("{}   ·   Record {}", self.file, self.record + 1);
        small(ui, &record);
        if ui
            .add_enabled(
                ready,
                egui::Button::new("Use Workspace record"),
            )
            .clicked()
        {
            w.origin = self.projects.origin.clone();
            w.reset_starts();
            w.ligand = self.source.clone();
            w.ligand_file = self.file.clone();
            w.record = self.record;
            w.invalidate();
        }
        if ui.button("Import MOL, SDF or SMI…").clicked() {
            pick(&["mol", "sdf", "smi"], 300000, |app, choice| match choice {
                Ok((name, text)) => {
                    if text.lines().filter(|s| s.trim() == "$$$$").count() > 1 {
                        app.study.error = "Select a single record in Molecular Workspace first.".into();
                    } else {
                        app.study.origin = J::Null;
                        app.study.reset_starts();
                        app.study.ligand = text;
                        app.study.ligand_file = name;
                        app.study.record = 0;
                        app.study.invalidate();
                    }
                }
                Err(e) => app.study.error = e,
            });
        }
        if ui.button("Enter isomeric SMILES").clicked() {
            w.origin = J::Null;
            w.reset_starts();
            w.ligand.clear();
            w.ligand_file = "Input.smi".into();
            w.record = 0;
            w.invalidate();
        }
        if suffix(&w.ligand_file) == ".smi"
            && appearance::entry(
                ui,
                ui.available_width(),
                egui::TextEdit::multiline(&mut w.ligand), "Isomeric SMILES",
                true,
            )
            .changed()
        {
            w.reset_starts();
            w.invalidate();
        }
        if !w.ligand.is_empty() {
            ui.strong(format!(
                "Selected   ·   {}   #{}",
                w.ligand_file,
                w.record + 1
            ));
            #[cfg(target_os="macos")]
            w.start_controls(ui, &mut self.jobs);
        }
        if w.ligand.trim().is_empty() { ui.label("Select a ligand record to continue."); }
        else { small(ui,"Docking uses a fresh conformer of this record."); }
        if ui
            .add_enabled(
                !w.ligand.trim().is_empty() && w.error.is_empty(),
                primary_button(ui, "Choose binding site"),
            )
            .clicked()
        {
            w.page = 2;
            w.box_visible = true;
        }
    }

    fn box_page(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.strong("Find region");
            let help=ui.button("Site guide");
            if help.clicked() {self.task_help(Some(help.id));}
        });
        if self.study.box_tools.ready(&self.study.protocol,&self.jobs.custom,self.jobs.center){
            self.current_site(ui);
        }
        let was_pending=self.study.protocol.has_proposal();
        self.site_controls(ui);
        if !self.study.protocol.has_proposal() && self.study.chain_preview().is_none(){
            #[cfg(target_os="macos")]
            self.remembered_site(ui);
            if !self.study.protocol.has_proposal() && !list(&self.jobs.custom["components"]).is_empty(){
                ui.collapsing("Rank component sites",|ui|self.suggest_sites(ui));
            }
        }
        if self.study.protocol.has_proposal(){
            if !was_pending {
                #[cfg(target_os="macos")]
                self.study.clear_site_marker();
                self.v.reset();
                ui.ctx().request_repaint();
            } else {
                self.current_site(ui);
            }
            return;
        }
        if self.study.chain_preview().is_some() {
            small(ui, "Select a residue or return to the full receptor to edit and review the box.");
            return;
        }
        #[cfg(target_os="macos")]
        self.void_panel(ui);
        ui.separator();
        let valid_box = self.box_controls(ui);
        let mut changed = false;
        ui.collapsing("Manual coordinates",|ui|{
            if ui.button("Use whole-model center").clicked(){
                if let Some(model)=self.custom.as_ref(){
                    self.apply_center("model",None,model.center.to_array());
                }
            }
            for (i,label) in ["X","Y","Z"].iter().enumerate(){
                ui.horizontal(|ui|{
                    ui.strong(*label);
                    changed|=ui.add(egui::DragValue::new(&mut self.jobs.center[i])
                        .speed(0.1).range(-100000.0..=100000.0).suffix(" Å")).changed();
                });
            }
        });
        if changed{
            self.study.protocol.anchor=None;
            self.study.protocol.site="manual";
            self.select_box_source("manual", None, None);
        }
        if !self.study.box_tools.ready(&self.study.protocol,&self.jobs.custom,self.jobs.center){
            small(ui,"Choose a site, load a box or set a manual center to continue.");
            return;
        }
        let resized = ui
            .add(
                egui::Slider::new(&mut self.jobs.size, 8.0..=32.0)
                    .suffix(" Å")
                    .text("Side"),
            )
            .changed();
        if resized { self.resize_box(self.jobs.size); }
        if changed { self.study.invalidate(); }
        ui.checkbox(&mut self.study.box_visible, "Show box");
        ui.horizontal_wrapped(|ui| {
            if ui.button("Focus box").clicked() {
                self.study.box_visible=true;
                self.v.reset();
            }
            if ui.button("Fit model").clicked() {
                self.v.reset();
                self.v.full = true;
            }
        });
        self.search_controls(ui);
        self.study.storage_controls(ui);
        let adduct=list(&self.jobs.custom["components"]).iter().any(|c|c["name"]=="X5C");
        if adduct {ui.label("X5C adduct present · Inspect the deposited structure. A verified free receptor is required.");}
        #[cfg(target_os="macos")]
        let valid_box=self.applied_void(ui) && valid_box;
        let allowed = !adduct && (self.study.protocol.reference.is_empty()||self.study.protocol.same_frame);
        if !self.study.protocol.reference.is_empty() && !self.study.protocol.same_frame {
            ui.label("Verify the reference uses the receptor coordinate frame.");
        } else if !valid_box {
            ui.label("Resolve the box or site hold before review.");
        }
        if ui
            .add_enabled(allowed && valid_box && !changed && !resized,primary_button(ui, "Check inputs and review"))
            .clicked()
        {
            self.study.invalidate();
            self.jobs
                .submit(self.study.payload(&self.jobs, "study_review"));
        }
    }

    fn review_page(&mut self, ui: &mut Ui) {
        let w = &mut self.study;
        let r = &w.review;
        ui.strong("Review inputs");
        ui.label(format!("{}   ·   {}", w.filename, w.prepared));
        ui.label(format!(
            "{}   #{}   ·   {}   ·   charge {}",
            w.ligand_file,
            w.record + 1,
            r["formula"].as_str().unwrap_or_default(),
            r["charge"]
        ));
        ui.label(r["smiles"].as_str().unwrap_or_default());
        ui.label(format!(
            "{} matched heavy atoms\nCenter {} Å   ·   Side {} Å",
            r["retained"], r["center"], r["size"]
        ));
        eligibility::show(ui,&self.jobs.custom,Some(r));
        protocol::review(ui,r,&self.jobs.custom,&mut self.jobs.status);
        #[cfg(target_os="macos")]
        inspection::provenance(ui,&w.coordinates);
        ui.checkbox(&mut w.site_confirmed, "I verified the binding site, chain, coordinate frame and box limits.");
        ui.checkbox(
            &mut w.approved,
            "I reviewed the preparation and settings and authorize all listed searches.",
        );
        if ui.add_enabled(!self.ensemble.locked && w.approved&&w.site_confirmed&&r["review"].is_string(),
            egui::Button::new("Add reviewed state to ensemble")).clicked(){
            self.ensemble.note=self.ensemble.add(w.filename.clone(),w.payload(&self.jobs,"study_dock"),r)
                .err().unwrap_or_else(||"Use Protein to load another state with its own reviewed PDBQT.".to_string());
            w.approved=false;w.site_confirmed=false;
        }
        if !r["review"].is_string() { ui.label("Review inputs again before running."); }
        else if !w.site_confirmed { ui.label("Verify the site and box to continue."); }
        else if !w.approved { ui.label("Authorize the listed searches to enable docking."); }
        if ui
            .add_enabled(
                w.approved && w.site_confirmed && r["review"].is_string(),
                primary_button(ui, "Run docking"),
            )
            .clicked()
        {
            self.jobs.submit(w.payload(&self.jobs, "study_dock"));
            w.approved = false;
            w.site_confirmed = false;
        }
    }

    pub(super) fn submit_pose_edit(&mut self) {
        if self.jobs.busy() || self.study.preview.active() || self.study.page != 4 {return;}
        let r=&self.jobs.custom;
        if self.study.edit_atom >= list(&r["poses"][self.pose]["atoms"]).len() { return; }
        let Some((file,src,record))=self.pose_edit_source() else {return;};
        let mut job=self.study.edit_binding(r,self.pose,file,record);
        job["action"]=json!("study_pose_edit");
        job["ligand"]=json!(src);
        job["pdbqt"]=r["pdbqt"].clone();
        job["atoms"]=r["poses"][self.pose]["atoms"].clone();
        job["bonds"]=r["bonds"].clone();
        job["smiles"]=r["smiles"].clone();
        job["topology"]=r["review"]["topology"].clone();
        job["sourceMap"]=r["review"]["sourceMap"].clone();
        self.study.pending_edit=Some(src.to_owned());
        self.jobs.submit(job);
    }

    pub(super) fn check_tutorial_edit(&mut self) {
        self.study.edit_atom=1;
        self.study.edit_element=1;
        self.submit_pose_edit();
    }

    fn results_page(&mut self, ui: &mut Ui) {
        let r = &self.jobs.custom;
        #[cfg(target_os="macos")]
        if r["review"]["coordinateReview"].is_object(){
            inspection::show_recipe(ui,&r["review"]["coordinateReview"]);
        }else{inspection::provenance(ui,&self.study.coordinates);}
        if r["review"]["build"].is_string() {
            small(ui,&format!("Ligand starting geometry · ETKDGv3 seed {}", r["review"]["embeddingSeed"].as_u64().unwrap_or(1700)));
        }
        protocol::recovery_summary(ui,r,self.pose);
        if self.study.preview.active() {
            let p=&self.study.preview.preview;
            ui.heading("Ligand preview");
            ui.label(format!("Atom {}   ·   {} → {}",self.study.edit_atom+1,p["before"].as_str().unwrap(),p["element"].as_str().unwrap()));
            ui.label(format!("{} → {}",p["sourceFormula"].as_str().unwrap(),p["formula"].as_str().unwrap()));
            small(ui,"Isolated MMFF94 relaxation · fixed receptor display. Contact distances follow the edit. No protein forces or physical time.");
            pocket_review::display(ui,&self.study.edit_trace,self.study.preview.frame);
            if ui.button("Save variant MOL…").clicked(){
                self.jobs.status=save("ligand-variant.mol",p["block"].as_str().unwrap().as_bytes());
            }
            if let Some(index) = p["sourceAtom"].as_u64() {
                small(ui, &format!("Matching record atom {} · pose atom {}", index+1, self.study.edit_atom+1));
            } else {
                small(ui,"Equivalent atom maps exist. The selection identifies a pose site only.");
            }
            if ui.button("Save edit record…").on_hover_text("Parent identifiers, atom mapping, variant MOL hash and minimization details").clicked() {
                let record = json!({"schema":"oxiranyl-pose-edit/1", "parent":p["binding"],
                    "parentRun":r["poses"][self.pose]["run"], "parentRank":r["poses"][self.pose]["rank"],
                    "editedAtomTrace":self.study.edit_trace,"parentSmiles":r["smiles"],"variantSmiles":p["smiles"],"variantMOLSHA256":p["blockSHA256"],
                    "matchingRecordAtom":p["sourceAtom"],"preparedAtom":p["preparedAtom"],
                    "indexing":"Pose, record and atom indices start at zero. Equivalent matches have no unique record atom.",
                    "before":p["before"],"after":p["element"],"rdkit":p["rdkit"],"method":p["method"],
                    "converged":p["converged"],"frames":list(&p["frames"]).len(),
                    "scope":"Isolated ligand minimization. No receptor forces, time, docking score or inherited parameters."});
                self.jobs.status=save_archive("ligand-variant-edit.json",&record);
            }
            if ui.button("Save parent study…").clicked() {
                self.jobs.status=save_archive("parent-study.json", r);
            }
            small(ui, "For solvent MD, review the new ligand, dock it, then send a new pose to Dynamics for chemistry review and preparation.");
            let mut proceed=false;
            if self.study.receptor.is_empty() {
                small(ui,"Save the variant MOL and import it into a new study with the reviewed receptor.");
            } else if self.study.confirm_variant {
                small(ui,"Replace these results in this window? Save the parent first to keep it. Scores, parameters and trajectories stay with the parent.");
                ui.horizontal_wrapped(|ui| {
                    proceed=ui.button("Start new review").clicked();
                    if ui.button("Cancel").clicked() { self.study.confirm_variant=false; }
                });
            } else if ui.button("Review variant as new ligand").clicked() {
                self.study.confirm_variant=true;
            }
            if proceed {
                self.study.confirm_variant=false;
                let block=p["block"].as_str().unwrap_or_default().to_string();
                self.reference=Reference::capture(r,self.pose);
                self.study.preview.clear();
                self.study.origin=J::Null;
                self.study.reset_starts();
                self.study.ligand=block;
                self.study.ligand_file="ligand-variant.mol".into();
                self.study.record=0;
                self.study.protocol.reference.clear();
                self.study.protocol.name.clear();
                self.study.protocol.same_frame=false;
                self.study.invalidate();
                self.study.page=1;
                self.study.cloud=false;
                self.study.labels=false;
                self.pocket.active=false;
                self.pose=0;
                self.v.overlay=false;
                self.v.revision+=1;
                self.jobs.custom=r["model"].clone();
                self.jobs.custom["action"]=json!("structure");
                self.check_reused_model();
                return;
            }
            if ui.button("Return to saved pose").clicked(){
                self.study.confirm_variant=false;
                self.study.preview.clear();
                self.v.revision+=1;
                return;
            }
            if let Some(c)=&self.study.catalog { self.pocket.controls(ui,c,&mut self.v,4); }
            return;
        }
        ui.heading("Exploratory poses");
        if let Some(n)=r["model"]["modelCount"].as_u64().filter(|n|*n>1) {
            ui.label(format!("Conformation {} of {n}",r["model"]["modelIndex"].as_u64().unwrap_or(0)+1));
        }
        let multi=r["analysis"].is_object();
        if multi{
            if let Some(task)=protocol::record_controls(ui,r,&mut self.study.protocol,&mut self.jobs.status) {
                self.jobs.submit(task);
                return;
            }
            protocol::results(ui,r,&mut self.study.protocol,&mut self.pose,&mut self.jobs.status);
            if list(&r["poses"]).is_empty(){
                small(ui,"No completed poses. Save the history before clearing this study.");
                if ui.button("Clear and start over").clicked(){
                    self.study=Wizard::default();self.custom=None;
                    self.jobs.custom=J::Null;self.v.reset();self.v.revision+=1;
                }
                return;
            }
        }else{
            small(ui, "Legacy study · Vina scores in kcal/mol · repeatability unrecorded");
            pose_rows(ui, list(&r["poses"]), &mut self.pose, None);
        }
        if r["schema"]=="oxiranyl-mac-study/3" && r["archiveSHA256"].is_string() {
            let key=format!("{}/{}",r["archiveSHA256"].as_str().unwrap(),self.pose);
            if let Some(mut job)=self.strain.controls(ui,&key,self.pose,&mut self.jobs,&mut self.v.revision){
                job["saved"]=self.jobs.custom.clone();self.jobs.submit(job);return;
            }
        }
        let r=&self.jobs.custom;
        let can_edit=self.pose_edit_source().is_some();
        let mut request=false;
        let edit=ui.collapsing("Preview an atom change",|ui|{
            small(ui,"Select a pose atom by number or click it in Ligand only. Preview a neutral single-bond substitution.");
            if self.v.style!=2 && ui.button("Pick in ligand view").clicked() {
                self.v.style=2;
                self.v.overlay=false;
                self.study.cloud=false;
            }
            let atoms=list(&r["poses"][self.pose]["atoms"]);
            if atoms.is_empty() { small(ui,"No mapped atoms in this pose."); return; }
            let mut atom=(self.study.edit_atom+1).min(atoms.len());
            ui.horizontal_wrapped(|ui|{
                ui.label("Pose atom");
                ui.add(egui::DragValue::new(&mut atom).range(1..=atoms.len()));
                ui.label(atoms[atom-1][0].as_str().unwrap());
            });
            self.study.edit_atom=atom-1;
            let before=match atoms[atom-1][0].as_str().unwrap(){
                "NA"|"NS"=>"N","OA"|"OS"=>"O","A"=>"C",s=>s,
            };
            if variant::ELEMENTS[self.study.edit_element]==before{
                self.study.edit_element=usize::from(before=="C");
            }
            ui.horizontal_wrapped(|ui|{
                for (i,s) in variant::ELEMENTS.iter().enumerate(){
                    ui.add_enabled_ui(*s!=before,|ui| {ui.selectable_value(&mut self.study.edit_element,i,*s);});
                }
            });
            if can_edit {
                request=ui.button("Preview in pocket").clicked();
            } else {
                small(ui,"Pose editing requires a portable v3 study with its verified ligand. Earlier studies are view-only.");
            }
        });
        self.study.edit_visible=edit.body_returned.is_some();
        if request {
            self.submit_pose_edit();
            return;
        }
        ui.push_id(r["outputSHA256"].as_str(), |ui| {
            ui.collapsing("Run details and comparison", |ui| {
                run_details(ui, r, &mut self.study.comparison);
            });
        });
        ui.horizontal_wrapped(|ui| {
            if ui.button("Set reference pose").clicked() {
                self.reference = Reference::capture(r, self.pose);
                self.v.overlay = self.reference.is_some();
                if self.reference.is_none() {
                    self.study.error = "Reference needs model and receptor hashes.".into();
                }
                self.v.revision += 1;
            }
            if self.reference.is_some() && ui.button("Clear reference").clicked() {
                self.reference = None;
                self.v.overlay = false;
                self.v.revision += 1;
            }
        });
        if let Some(reference) = &self.reference {
            if reference.overlay(r).is_some() {
                ui.checkbox(
                    &mut self.v.overlay,
                    format!("Overlay reference   ·   Pose {}", reference.pose + 1),
                );
                small(ui,"The thin reference stays in its original position. Compare another pose or study. A visual overlap does not prove convergence.");
            } else {
                small(ui, "Reference hidden. Model or prepared receptor differs.");
            }
        }
        if let Some((name, source, record)) = self.study.input_molecule() {
            if ui.button("Edit ligand in Workspace").clicked() {
                self.tab = 1;
                self.request_file(name.into(), source.into(), record);
                return;
            }
        }
        if !self.study.receptor.is_empty() && ui.button("Use this pocket again…").on_hover_text("Compare another ligand with the same receptor and search box.").clicked() {
            self.study.reuse = true;
        }
        if self.study.reuse {
            ui.label("Save this study first. Keep the model, receptor and box, then review another ligand. A pinned reference stays available.");
            if ui.button("Replace results and choose ligand").clicked() {
                self.study.reuse = false;
                self.study.reset = false;
                self.study.invalidate();
                self.study.origin=J::Null;
                self.study.reset_starts();
                self.study.ligand.clear();
                self.study.ligand_file.clear();
                self.study.record = 0;
                self.study.page = 1;
                self.study.protocol.reference.clear();
                self.study.protocol.name.clear();
                self.study.protocol.same_frame=false;
                self.study.cloud = false;
                self.study.labels = false;
                self.pocket.active = false;
                self.pose = 0;
                self.v.overlay = false;
                self.v.reset();
                self.v.revision += 1;
                self.jobs.custom = r["model"].clone();
                self.jobs.custom["action"] = json!("structure");
                self.check_reused_model();
                return;
            }
            if ui.button("Cancel comparison").clicked() {
                self.study.reuse = false;
            }
        }
        if self.pose < list(&r["poses"]).len() {
            small(ui,"Bond orders describe the original docked pose. Edits stay separate.");
            Molecule::pose(r,self.pose).inspect_topology(ui);
        }
        ui.checkbox(&mut self.study.cloud, "Docking pose cloud");
        if self.study.cloud {
            ui.checkbox(&mut self.show_selected, "Selected pose");
            self.v.camera.cloud_controls(ui, &mut self.cloud_opacity);
            ui.label(format!(
                "Current archive · {} poses",
                list(&r["poses"]).len()
            ));
            small(ui,"Color · local mean Vina score, kcal/mol. Opacity · pose overlap and display settings. No equilibrium or affinity estimate.");
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button(if multi {"Save all raw poses…"}else{"Save poses"}).clicked() {
                self.jobs.status = save("poses.pdbqt", r["pdbqt"].as_str().unwrap().as_bytes());
            }
        });
        if ui
            .checkbox(&mut self.study.labels, "Show pocket labels")
            .changed()
        {
            if self.study.labels && self.v.style == 2 {
                self.v.style = 0;
            }
            self.pocket.active = self.study.labels;
        }
        if self.study.labels {
            if let Some(c) = &self.study.catalog {
                self.pocket.controls(ui, c, &mut self.v, 4);
            }
        }
        if ui.button("Start another study…").clicked() {
            self.study.reset = true;
        }
        if self.study.reset {
            ui.label("Replacing this session clears its results. Save a copy first.");
            if ui.button("Clear and start over").clicked() {
                self.study = Wizard::default();
                self.pocket.active = false;
                self.jobs.custom = J::Null;
                self.custom = None;
                self.pose = 0;
                self.v.reset();
                self.v.revision += 1;
            }
            if ui.button("Keep results").clicked() {
                self.study.reset = false;
            }
        }
    }
}

pub fn paint_box(
    ui: &Ui,
    rect: egui::Rect,
    camera: &render::Camera,
    origin: Vec3,
    extent: f32,
    center: Vec3,
    side: f32,
    editable: bool,
) -> Option<f32> {
    let painter = ui.painter().with_clip_rect(rect);
    let project = |i: usize| {
        let offset = Vec3::from_array(std::array::from_fn(|k| {
            if i & (1 << k) == 0 {
                -0.5
            } else {
                0.5
            }
        }));
        let p = camera.rot * (center + offset * side - origin);
        rect.center()
            + camera.pan
            + egui::vec2(p.x, -p.y) * camera.zoom * rect.width().min(rect.height())
                / (2. * extent.max(0.01))
    };
    for i in 0..8 {
        for mask in [1, 2, 4] {
            if i & mask == 0 {
                let line = [project(i), project(i | mask)];
                painter.line_segment(
                    line,
                    egui::Stroke::new(3_f32, Color32::from_black_alpha(110)),
                );
                painter.line_segment(
                    line,
                    egui::Stroke::new(1.6_f32, Color32::from_rgb(245, 177, 67)),
                );
            }
        }
    }
    if !editable {return None;}
    let middle = project(0).lerp(project(7), 0.5);
    let mut points = Vec::new();
    for i in 0..8 {
        let point = project(i);
        let axis = point - middle;
        if !rect.contains(point) || axis.length() < 12. || points.iter().any(|&p|point.distance(p)<12.) {continue;}
        points.push(point);
        let hit = egui::Rect::from_center_size(point, egui::Vec2::splat(18.)).intersect(rect);
        let handle = ui.interact(hit, ui.id().with(("resize-box",i)), egui::Sense::drag())
            .on_hover_cursor(egui::CursorIcon::Grab)
            .on_hover_text("Drag to resize the cube about its center");
        painter.circle(point, if handle.hovered() {6.} else {4.}, Color32::from_rgb(245,177,67), egui::Stroke::new(1_f32,Color32::BLACK));
        if handle.dragged() {
            return Some(box_tools::resize(side, axis, handle.drag_delta()));
        }
    }
    None
}
/// Coordinates are comparable only in the same model and prepared receptor frame.
pub struct Reference {
    model: String,
    receptor: String,
    pose: usize,
    ligand: Molecule,
}

impl Reference {
    pub fn capture(result: &J, pose: usize) -> Option<Self> {
        let model = result["model"]["sha256"].as_str()?;
        let receptor = result["review"]["receptorSHA256"].as_str()?;
        if ![model, receptor]
            .iter()
            .all(|h| h.len() == 64 && h.bytes().all(|b| b.is_ascii_hexdigit()))
            || pose >= list(&result["poses"]).len()
        {
            return None;
        }
        Some(Self {
            model: model.into(),
            receptor: receptor.into(),
            pose,
            ligand: Molecule::pose(result, pose),
        })
    }
    pub fn overlay(&self, result: &J) -> Option<&Molecule> {
        (result["model"]["sha256"] == self.model
            && result["review"]["receptorSHA256"] == self.receptor)
            .then_some(&self.ligand)
    }
}

#[test]
fn reference_rejects_a_different_protein_or_receptor() {
    let mut r: J =
        serde_json::from_str(include_str!("../../examples/tutorial/04-saved-study.json")).unwrap();
    let saved = Reference::capture(&r, 0).unwrap();
    assert_eq!(saved.overlay(&r).unwrap().xyz.len(), 2);
    assert!(Reference::capture(&r, 5).is_none());
    let original = r["review"]["receptorSHA256"].take();
    assert!(saved.overlay(&r).is_none());
    r["review"]["receptorSHA256"] = original;
    r["model"]["sha256"] = json!("different");
    assert!(saved.overlay(&r).is_none());
}

/// Compare the files as recorded without executing saved arguments or fitting poses.
fn compare_output(saved: &str, other: &str) -> String {
    if saved.trim().is_empty() || other.trim().is_empty() {
        return "Cannot compare an empty file.".into();
    }
    if saved == other {
        return "Exact match. Both PDBQT files contain the same bytes.".into();
    }
    if saved.lines().eq(other.lines()) {
        return "Same PDBQT lines. Line endings differ.".into();
    }
    let line = saved
        .lines()
        .zip(other.lines())
        .take_while(|(a, b)| a == b)
        .count()
        + 1;
    format!("Files differ starting at line {line}. Check inputs, settings and file formatting.")
}

fn run_details(ui: &mut Ui, r: &J, comparison: &mut String) {
    ui.label(r["engine"].as_str().unwrap_or("Engine unrecorded"));
    ui.label(format!(
        "Center {} Å   ·   Side {} Å",
        r["center"], r["size"]
    ));
    if r["analysis"].is_object(){
        small(ui,"Settings below describe the first search. Seed list and run details are stored with the study. Raw output concatenates successful searches in plan order.");
    }
    let args = r["command"]
        .as_array()
        .map(Vec::as_slice)
        .unwrap_or_default();
    for (label, flag) in [
        ("Seed", "--seed"),
        ("Exhaustiveness", "--exhaustiveness"),
        ("Threads", "--cpu"),
        ("Pose limit", "--num_modes"),
    ] {
        let value = args
            .windows(2)
            .find(|a| a[0] == flag)
            .and_then(|a| a[1].as_str());
        ui.label(format!("{}   {}", label, value.unwrap_or("Unrecorded")));
    }
    ui.collapsing("Recorded SHA-256 hashes", |ui| {
        for (label, key) in [
            ("Vina", "vinaSHA256"),
            ("Rigid receptor", "receptorSHA256"),
            ("Prepared ligand", "ligandPDBQTSHA256"),
            ("Pose output", "outputSHA256"),
        ] {
            small(ui, label);
            ui.add(
                egui::Label::new(
                    RichText::new(r[key].as_str().unwrap_or("Unrecorded"))
                        .monospace()
                        .size(11.),
                )
                .wrap(),
            );
        }
    });
    small(
        ui,
        "Select raw output from a separate run. Identical files alone cannot verify binding.",
    );
    if ui.button("Compare Vina output…").clicked() {
        pick(&["pdbqt"], 12_000_000, |app, choice| match choice {
            Ok((name, text)) => {
                app.study.comparison = format!(
                    "{name}  ·  {}",
                    compare_output(app.jobs.custom["pdbqt"].as_str().unwrap_or_default(), &text)
                );
            }
            Err(error) => app.study.comparison = error,
        });
    }
    if !comparison.is_empty() {
        ui.label(comparison.as_str());
        if ui.small_button("Clear comparison").clicked() {
            comparison.clear();
        }
    }
}

#[test]
fn file_comparison_distinguishes_content_from_line_endings() {
    let canonical = include_str!("../../examples/tutorial/05-poses.pdbqt").replace("\r\n", "\n");
    let saved = canonical.as_str();
    assert!(compare_output(saved, saved).starts_with("Exact match"));
    assert!(compare_output(saved, &saved.replace('\n', "\r\n")).starts_with("Same PDBQT lines"));
    assert!(compare_output(saved, &saved.replacen("VINA", "TEST", 1)).contains("line 2."));
    assert!(compare_output(saved, "MODEL 1\n").contains("line 2."));
    assert!(compare_output("", "").starts_with("Cannot compare"));
}

#[test]
fn run_details_read_the_record_and_clear_comparison() {
    let mut result: J = serde_json::from_str(include_str!("../../examples/tutorial/04-saved-study.json")).unwrap();
    result["command"][9] = json!("42");
    let mut comparison = "Exact match".to_string();
    let mut panel = crate::ui_test::Panel::new(245.);
    let mut draw = |ui: &mut Ui| run_details(ui, &result, &mut comparison);
    panel.show(&mut draw);
    panel.label("Seed   42");
    panel.label("Compare Vina output…");
    panel.click("Recorded SHA-256 hashes", &mut draw);
    panel.show(&mut draw);
    panel.label(result["vinaSHA256"].as_str().unwrap());
    panel.click("Clear comparison", &mut draw);
    assert!(comparison.is_empty());
}

#[test]
fn recovered_drafts_cannot_resume_review_or_submit_a_search(){
    let mut w=Wizard{coordinates:"synthetic".into(),protein:"pdb".into(),receptor:"synthetic".into(),
        ligand:"synthetic".into(),page:3,approved:true,review:json!({"mock":1}),..Default::default()};
    w.protocol.same_frame=true;
    w.protocol.site="residue";w.protocol.anchor=Some(7);
    let mut data=serde_json::to_value(&w).unwrap();
    assert!(data.get("approved").is_none() && data.get("review").is_none());
    assert!(data.get("site_confirmed").is_none());
    data["site_confirmed"]=json!(true);
    data["approved"]=json!(true);data["action"]=json!("study_dock");
    let mut resumed:Wizard=serde_json::from_value(data).unwrap();
    assert_eq!(resumed.restore_request().unwrap()["action"],"study_structure");
    resumed.resume_draft(&json!({"rows":[]}));
    assert!(!resumed.approved && !resumed.site_confirmed && !resumed.protocol.same_frame && resumed.review.is_null());
    assert_eq!(resumed.page,0);
    assert!(resumed.receptor.is_empty());
    assert_eq!(resumed.ligand,"synthetic");
    let mut bound=Wizard{page:3,receptor:"keep".into(),..Default::default()};
    bound.scope.applied=json!({"roles":{"A":"retain"},"modelSHA256":"demo"});
    bound.resume_draft(&json!({"receptorScope":{"selection":bound.scope.applied}}));
    assert_eq!(bound.page,2);
    assert_eq!(bound.receptor,"keep");
    bound.resume_draft(&json!({"receptorScope":{"selection":{"modelSHA256":"wrong"}}}));
    assert_eq!(bound.page,0);
    assert!(bound.receptor.is_empty());
    assert_eq!(resumed.protocol.anchor,None);
    resumed.protocol.runs=u32::MAX;
    assert!(resumed.restore_request().is_none());
}

#[test]
fn portable_inputs_never_restore_authorization_or_archived_commands() {
    let mut result:J=serde_json::from_str(include_str!("../../examples/tutorial/07-repeated-study.json")).unwrap();
    result["inputs"]=json!({"protein":"pdb","coordinates":"source","ligand":"ligand","receptor":"receptor","reference":"","prepared":"prepared","confirmed":true,"args":["unexpected"]});
    let mut state=Wizard::default();
    state.load_verified_inputs(&result);
    assert!(state.ligand.is_empty() && state.receptor.is_empty());
    result["schema"]="oxiranyl-mac-study/3".into();
    result["review"]["portable"]=true.into();
    state.load_verified_inputs(&result);
    let mut jobs=Jobs::default();
    jobs.center=vec3(&result["center"]).to_array();
    jobs.size=num(&result["size"]) as f32;
    let payload=state.payload(&jobs,"study_dock");
    assert_eq!(payload["confirmed"],false);
    assert_eq!(payload["portable"],true);
    assert_eq!(payload["ligand"],"ligand");
    assert_eq!(payload["receptor"],"receptor");
    assert_eq!(payload["settings"],result["review"]["settings"]);
    assert!(payload.get("args").is_none() && payload.get("prepared").is_none());
    assert!(payload["review"].is_null());
}

#[test]
fn compact_archive_enforces_exact_utf8_limit_before_replacement() {
    let path = std::env::temp_dir().join(format!("oxiranyl-archive-{}", std::process::id()));
    std::fs::create_dir(&path).unwrap();
    let dest = path.join("test.json");
    let mut value = json!({"pose":{"rank":7},"archiveSHA256":"unchanged","text":"µ\n\""});
    let n = ARCHIVE_BYTES - encode_archive(&value).unwrap().len();
    value["text"] = json!(format!("µ\n\"{}", "x".repeat(n - 1)));
    assert_eq!(encode_archive(&value).unwrap().len(), ARCHIVE_BYTES - 1);
    for size in [ARCHIVE_BYTES, ARCHIVE_BYTES + 1] {
        value["text"] = json!(format!("{}x", value["text"].as_str().unwrap()));
        let encoded = encode_archive(&value);
        if size == ARCHIVE_BYTES {
            assert_eq!(encoded.as_ref().unwrap().len(), size);
            super::recovery::atomic(&dest, &encoded.unwrap()).unwrap();
        } else {
            assert!(encoded.is_err());
        }
    }
    let (_, raw) = jobs::read_text_file(&dest, ARCHIVE_BYTES as u64).unwrap();
    let parsed: J = serde_json::from_str(&raw).unwrap();
    assert_eq!(parsed["pose"]["rank"], 7);
    assert_eq!(parsed["archiveSHA256"], "unchanged");
    assert_eq!(raw.len(), ARCHIVE_BYTES);
    assert!(jobs::read_text_file(&dest, (ARCHIVE_BYTES - 1) as u64).is_err());
    assert!(super::recovery::atomic(&path, b"collision").is_err());
    std::fs::remove_file(dest).unwrap();
    std::fs::remove_dir(path).unwrap();
}

#[test]
fn edit_replies_require_the_same_pose_record_site_and_complete_frames() {
    let w=Wizard { edit_element:3, ..Default::default() };
    let r=json!({"archiveSHA256":"archive","outputSHA256":"output","ligandSHA256":"ligand",
        "poses":[{"atoms":[["OA",[0.,1.,2.]],["C",[0.,0.,1.]]]}]});
    let binding=w.edit_binding(&r,0,"example.sdf",1);
    let frame=json!({"xyz":[[0.,1.,2.],[0.,0.,1.]],"energy":1.});
    let data=json!({"binding":binding,"converged":true,"atom":0,"pose":0,"element":"F",
        "outputSHA256":"output","before":"O","sourceFormula":"CH4O","formula":"CH3F",
        "block":"variant","frames":[frame,frame]});
    assert!(valid_pose_edit(&data,&binding,&r));
    for key in ["archiveSHA256","outputSHA256","ligandSHA256","record","pose","suffix","atom","element"] {
        let mut stale=binding.clone();
        stale[key]=J::Null;
        assert!(!valid_pose_edit(&data,&stale,&r));
    }
    for frames in [json!([]),json!([frame]),json!([frame,{}]),json!([{"xyz":[[3.,1.,2.],[0.,0.,1.]],"energy":0.},frame])] {
        let mut bad=data.clone();
        bad["frames"]=frames;
        assert!(!valid_pose_edit(&bad,&binding,&r));
    }
}
