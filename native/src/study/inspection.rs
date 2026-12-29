//! A proposal lives outside the saved wizard until the user accepts it.
use super::*;
use crate::document::source_hash;
use std::sync::atomic::{AtomicU64, Ordering};

pub(super) mod choices;
const TAG: &str = "OXIRANYL_STATE_1 ";
static NEXT: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(super) struct Inspection {
    file: String,
    raw: String,
    format: String,
    source: String,
    original: String,
    index: usize,
    pending: Option<(String, u64)>,
    report: J,
    states: J,
    undo: Option<J>,
    tail: String,
    fragment: bool,
    draft: J,
    confirming: Option<J>,
    error: String,
    filter: String,
    site_filter: String,
    site: J,
}

pub(super) fn original(data: &str) -> &str {
    data.rsplit_once("\n# OXIRANYL_STATE_1 ")
        .or_else(|| data.rsplit_once("\nREMARK 999 OXIRANYL_STATE_1 "))
        .map_or(data, |(s, _)| s)
}
fn string(v: &J) -> &str {
    v.as_str().unwrap_or_default()
}

impl Inspection {
    pub(super) fn job(&mut self, action: &str) -> J {
        let request = NEXT.fetch_add(1, Ordering::Relaxed);
        self.pending = Some((action.into(), request));
        self.draft = J::Null;
        self.confirming = None;
        self.error.clear();
        if action == "study_inspect" {
            self.report = J::Null;
            self.site = J::Null;
            self.states = json!({});
            self.undo = None;
            self.tail.clear();
            self.fragment = false;
        }
        json!({"action":action,"request":request,"coordinates":self.raw,"source":self.source,
          "modelIndex":self.index,"protein":self.format,"states":self.states,"tail":self.tail,
          "fragmentEnds":if self.fragment {self.report["fragmentEnds"].clone()} else {json!([])}})
    }
    fn valid(&self, d: &J) -> bool {
        let m = &d["model"];
        let data = string(&d["coordinates"]);
        let modified = self.fragment || !self.tail.is_empty() || self.states != json!({});
        let raw_ok = if modified {
            let rec = data
                .split_once(TAG)
                .and_then(|(_, s)| serde_json::from_str::<J>(s).ok())
                .unwrap_or_default();
            original(data) == self.raw
                && rec["source"] == self.source
                && rec["model"] == self.index
                && rec["states"] == self.states
                && rec["tail"] == self.tail
                && if self.fragment {
                    !list(&self.report["fragmentEnds"]).is_empty()
                    && rec["fragmentEnds"] == self.report["fragmentEnds"]
                    && d["fragmentEnds"] == rec["fragmentEnds"]
                } else { rec["fragmentEnds"].is_null() }
                && rec["format"] == self.format
                && string(&rec["view"]).len() == 64
        } else {
            data == self.raw
        };
        let file = source_hash(data);
        let sha = if m["modelCount"] == 1 {
            file.clone()
        } else {
            source_hash(&format!("oxiranyl-model/1:{file}:{}", self.index))
        };
        let modeled = &d["modeled"];
        let tail_ok = if self.tail.is_empty() {
            modeled.is_null()
        } else {
            modeled["residue"] == self.tail
                && list(&modeled["added"]).len() == 3
                && list(&modeled["chi"]).len() == 3
                && modeled["clearance"].as_f64().is_some_and(|x| x >= 3.1)
                && modeled["passing"]
                    .as_u64()
                    .is_some_and(|n| (1..=27).contains(&n))
        };
        raw_ok
            && tail_ok
            && data.len() <= 24_000_000
            && d["source"] == self.source
            && d["states"] == self.states
            && d["tail"] == self.tail
            && m["source"] == self.format
            && m["modelIndex"] == self.index
            && m["modelCount"] == self.report["modelCount"]
            && m["action"] == "structure"
            && m["fileSHA256"] == file
            && m["sha256"] == sha
            && m["residues"] == self.report["residues"]
            && (2..=15000).contains(&list(&m["rows"]).len())
            && m["residues"] == list(&m["rows"]).len()
            && list(&m["labels"]).len() == list(&m["rows"]).len()
            && list(&m["rows"])
                .iter()
                .all(|r| list(&r[2]).len() >= 4 && list(r).len() == 3 + 3 * list(&r[2]).len())
    }
    fn confirmation(&mut self) -> J {
        let mut prior = self.draft.take();
        let job = self.job("study_resolve");
        prior["request"] = job["request"].clone();
        self.confirming = Some(prior);
        job
    }

    fn receive(&mut self, action: &str, data: J, status: &str) -> bool {
        let Some((expected, id)) = self.pending.take() else {
            return false;
        };
        let prior = self.confirming.take();
        if data.is_null() {
            self.error = status.into();
            return false;
        }
        if expected != action
            || data["source"] != self.source
            || data["request"] != id
            || data["modelIndex"] != self.index
        {
            self.error = "Stale inspection discarded. Reopen the original.".into();
        } else if action == "study_inspect"
            && data["issues"].is_array()
            && data["groups"].is_array()
        {
            self.report = data;
        } else if action == "study_resolve" && self.valid(&data) {
            if prior.as_ref().is_some_and(|p| p != &data) {
                self.error = "Rebuilt candidate differs. Active study unchanged.".into();
                return false;
            }
            self.draft = data;
            return prior.is_some();
        } else {
            self.error = "Candidate failed verification. Active study unchanged.".into();
        }
        false
    }

    fn receipt(&self) -> J {
        let r = &self.report;
        json!({"schema":"oxiranyl-inspection/1","application":env!("CARGO_PKG_VERSION"),
            "fileSHA256":self.original,"decodedSHA256":self.source,"format":self.format,
            "modelIndex":self.index,"residues":r["residues"],"issues":r["issues"],
            "notes":r["notes"],"boundComponents":r["sites"],"alternateSets":r["groups"],
            "isolatedFragment":self.fragment,"fragmentProposal":r["fragmentEnds"],"fragmentReason":r["fragmentReason"],
            "linked":r["linked"],"linkHold":r["linkHold"],"partialSites":r["partialSites"],
            "linkRule":"File neighbors or alternate heavy atoms within 4 Å. Shared letters are hypotheses. Ties sort alphabetically.",
            "proposedStates":self.states,"proposedTail":self.tail,"rememberedSite":self.site,
            "candidateSHA256":self.draft["model"]["fileSHA256"],
            "status":"Inspection only. No preparation, docking or scientific approval.",
            "siteRule":"Measured protein heavy atoms within 5 Å of component heavy atoms, including alternatives."})
    }
    fn panel(&mut self, ui: &mut Ui, jobs: &mut Jobs) -> bool {
        ui.heading("Inspect protein");
        ui.label(&self.file);
        small(
            ui,
            "Draft only · the current study stays active until you apply this model.",
        );
        if !self.error.is_empty() {
            ui.colored_label(appearance::error(ui.visuals().dark_mode), &self.error);
        }
        let r = &self.report;
        if r.is_null() {
            return false;
        }
        let count = r["modelCount"].as_u64().unwrap_or(1) as usize;
        if count > 1 {
            let mut n = self.index + 1;
            ui.horizontal_wrapped(|ui| {
                ui.label(format!("Model of {count}"));
                ui.add(egui::DragValue::new(&mut n).range(1..=count));
            });
            if n != self.index + 1 {
                self.index = n - 1;
                jobs.submit(self.job("study_inspect"));
                return false;
            }
        }
        if ui
            .button("Save inspection…")
            .on_hover_text(
                "JSON with issues, site contacts and proposed choices. Excludes coordinate files.",
            )
            .clicked()
        {
            if let Ok(bytes) = serde_json::to_vec_pretty(&self.receipt()) {
                jobs.status = save("structure-inspection.json", &bytes);
            }
        }
        let issues = list(&r["issues"]);
        ui.label(format!(
            "{} residues  ·  {} flagged",
            r["residues"],
            issues.len()
        ));
        ui.separator();
        choices::partial(ui,list(&r["partialSites"]),false);
        ui.strong("Bound components");
        small(ui,"Measured heavy atoms within 5 Å, including alternate positions. Chain IDs refer to this file. Confirm chain roles and the final box after import.");
        ui.add(egui::TextEdit::singleline(&mut self.site_filter)
            .hint_text("Component, chain or residue").desired_width(f32::INFINITY));
        let mut found=0;
        for s in list(&r["sites"]) {
            if !site_matches(s,&self.site_filter) { continue; }
            found+=1;
            let chains = list(&s["chains"])
                .iter()
                .map(string)
                .collect::<Vec<_>>()
                .join(", ");
            ui.collapsing(
                format!("{}  ·  chains {chains}", string(&s["component"])),
                |ui| {
                    if ui
                        .selectable_label(self.site == *s, "Remember for Site")
                        .clicked()
                    {
                        self.site = if self.site == *s { J::Null } else { s.clone() };
                    }
                    for v in list(&s["subunits"]) { ui.label(string(v)); }
                    for (key,title) in [("localIssues","Nearby preparation flags"),("histidines","Histidine nitrogens"),("environment","Nearby nonprotein records")] {
                        let rows=list(&s[key]);
                        if !rows.is_empty(){
                            ui.collapsing(format!("{title} · {}",rows.len()),|ui|{
                                for row in rows { ui.label(string(row)); }
                            });
                        }
                    }
                    small(ui,"File annotations and minimum distances only. Check alternate positions, excluded species and global flags. Histidine protonation is unresolved by proximity.");
                    ui.strong("Protein neighbors");
                    for v in list(&s["residues"]) {
                        ui.label(string(v));
                    }
                },
            );
        }
        if self.site.is_object() {
            ui.label(format!("For Site · {}", string(&self.site["component"])));
        }
        if found==0 && !list(&r["sites"]).is_empty(){ small(ui,"No matching site. Try a residue number or chain."); }
        if list(&r["sites"]).is_empty() {
            small(ui,"No unambiguous component with six heavy atoms and a neighbor. You can still select a residue after import.");
        }
        if !list(&r["notes"]).is_empty() {
            ui.collapsing(
                format!("Connections and cautions  ·  {}", list(&r["notes"]).len()),
                |ui| {
                    for v in list(&r["notes"]) {
                        ui.label(string(v));
                    }
                },
            );
        }
        ui.separator();
        if !issues.is_empty() {
            ui.strong("Review residues");
            ui.add(
                egui::TextEdit::singleline(&mut self.filter)
                    .hint_text("Chain, number, atom or issue")
                    .desired_width(ui.available_width()),
            );
            let key = self.filter.trim().to_lowercase();
            let rows = issues
                .iter()
                .filter(|x| {
                    ["detail", "residue", "location"]
                        .iter()
                        .any(|k| string(&x[*k]).to_lowercase().contains(&key))
                })
                .collect::<Vec<_>>();
            small(ui, &format!("{} of {} shown", rows.len(), issues.len()));
            egui::ScrollArea::vertical()
                .id_salt("residue issues")
                .max_height(170.)
                .show(ui, |ui| {
                    for item in rows {
                        ui.strong(string(&item["residue"]));
                        ui.label(string(&item["detail"]));
                        small(ui, string(&item["location"]));
                        ui.separator();
                    }
                });
        } else {
            small(
                ui,
                "No inventory flags. Preparation and chemistry review still apply.",
            );
        }
        let groups = list(&r["groups"]);
        let mut changed = false;
        if !groups.is_empty() {
            if groups
                .iter()
                .any(|g| !list(&g["options"]).iter().any(|o| o["usable"] == true))
            {
                ui.label("An alternate set is incomplete. Save the inspection and resolve it externally before importing.");
            }
            ui.strong("Alternate positions");
            small(ui,"Choose one complete set per residue. Percentages are mean deposited occupancies. The copy models selected sites as fully occupied. Check neighboring choices together.");
            changed |= choices::controls(ui,r,&mut self.states,&mut self.undo);
            for row in groups {
                let k = string(&row["residue"]);
                ui.strong(k);
                small(ui, string(&row["location"]));
                ui.horizontal_wrapped(|ui| {
                    for opt in list(&row["options"]) {
                        let label = format!(
                            "{}  {:.1}%",
                            string(&opt["state"]),
                            100. * num(&opt["occupancy"])
                        );
                        if ui
                            .add_enabled(
                                opt["usable"] == true,
                                egui::Button::new(label).selected(self.states[k] == opt["state"]),
                            )
                            .clicked()
                        {
                            self.undo=Some(self.states.clone());
                            self.states[k] = opt["state"].clone();
                            changed = true;
                        }
                    }
                });
            }
        }
        if !list(&r["tails"]).is_empty() {
            ui.separator();
            ui.strong("Exploratory lysine model");
            small(ui,"Adds CD, CE and NZ beyond CG on one side chain using a steric screen. Assumes protonated lysine during preparation. No density or energy fit.");
            changed |= ui
                .radio_value(
                    &mut self.tail,
                    String::new(),
                    "Keep measured positions only",
                )
                .changed();
            for t in list(&r["tails"]) {
                changed |= ui
                    .radio_value(
                        &mut self.tail,
                        string(t).to_owned(),
                        format!("Model {}", string(t)),
                    )
                    .changed();
            }
        }
        if !list(&r["fragmentEnds"]).is_empty() {
            ui.separator();
            fragment_summary(ui,r);
            changed |= ui.checkbox(&mut self.fragment, "Model isolated chains with charged ends").changed();
        } else if let Some(reason)=r["fragmentReason"].as_str() {
            small(ui,&format!("Isolated fragments unavailable · {reason}"));
        }
        if changed {
            self.confirming = None;
            self.draft = J::Null;
            self.error.clear();
        }
        ui.separator();
        let complete = choices::summary(ui,r,&self.states);
        if self.draft.is_null() {
            if ui
                .add_enabled(complete, primary_button(ui, "Check candidate"))
                .clicked()
            {
                jobs.submit(self.job("study_resolve"));
            }
            return false;
        }
        let m = &self.draft["model"];
        ui.strong(format!(
            "{} chains  ·  {} heavy atoms",
            m["chains"], m["heavyAtoms"]
        ));
        choices::partial(ui,list(&m["partialOccupancy"]),true);
        let t = &self.draft["modeled"];
        if t.is_object() {
            ui.label(format!("{} modeled  ·  χ2–χ4 {}°", self.tail, t["chi"]));
            small(
                ui,
                &format!(
                    "{} of 27 trials passed · nearest other residue or solvent {} Å",
                    t["passing"], t["clearance"]
                ),
            );
        }
        small(ui,"Applying starts a new study and clears the previous setup. Flagged chemistry can still block preparation.");
        ui.add(primary_button(ui, "Use checked model")).clicked()
    }
}

fn site_matches(s:&J,query:&str)->bool {
    if query.trim().is_empty() {return true;}
    let normalize=|v:&str|v.to_lowercase().replace('β',"beta").replace("beta type","beta").replace("beta subunit","beta")
        .chars().filter(|c|c.is_alphanumeric()).collect::<String>();
    let needle=normalize(query);
    std::iter::once(&s["component"]).chain(["subunits","residues","chains"].iter()
        .flat_map(|k|list(&s[*k]))).any(|v|normalize(string(v)).contains(&needle))
}

fn remembered(site: &J, model: &J) -> Option<(usize, f32)> {
    let roles = &model["receptorScope"]["selection"]["roles"];
    if list(&site["chains"]).is_empty()
        || list(&site["chains"])
            .iter()
            .any(|id| roles[string(id)] != "retain")
    {
        return None;
    }
    let mut ids = list(&model["components"])
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            site["identity"]
                == json!([
                    c["chain"],
                    c["number"],
                    c["insertion"],
                    c["name"],
                    c["heavy"]
                ])
        });
    let (idx, c) = ids.next()?;
    if ids.next().is_some()
        || c["name"] == "X5C"
        || c["heavy"].as_u64()? < 6
        || !c["alt"].as_array()?.is_empty()
        || list(&c["occupancy"]).len() != 1
        || c["occupancy"][0].as_f64() != Some(1.)
        || list(&c["center"]).len() != 3
    {
        return None;
    }
    let size = box_tools::fit(c["extent"].as_f64()? as f32, 6.).ok()?;
    Some((idx, size))
}

impl App {
    pub(super) fn inspect_file(&mut self, file: String, raw: String, sha: String, index: usize) {
        if self.jobs.busy() {
            return;
        }
        let source = source_hash(&raw);
        let format = if suffix(file.to_lowercase().trim_end_matches(".gz")) == ".pdb" {
            "pdb"
        } else {
            "cif"
        };
        let mut i = Inspection {
            file,
            raw,
            format: format.into(),
            original: if sha.is_empty() { source.clone() } else { sha },
            source,
            index,
            ..Default::default()
        };
        self.inspector = true;
        self.jobs.submit(i.job("study_inspect"));
        self.study.inspection = Some(i);
    }
    pub(super) fn remembered_site(&mut self, ui: &mut Ui) {
        let site = &self.study.inspected_site;
        if !site.is_object() {
            return;
        }
        let m = &self.jobs.custom;
        let label = format!("Remembered component · {}", string(&site["component"]));
        ui.strong(label);
        match remembered(site,m){
            Some((index,size))=>{
                if ui.button(format!("Center {size:.1} Å box here")).clicked(){
                    self.study.box_tools=Default::default();
                    self.anchor_site("component",index);
                }
            }
            None=>small(ui,"Check the retained contacting chains, component identity, occupancy and box size before using this site.")
        }
    }
    pub(super) fn inspect_original(&mut self, index: usize) {
        self.inspect_file(
            self.study.filename.clone(),
            original(&self.study.coordinates).into(),
            self.study.original_sha.clone(),
            index,
        );
    }
    pub(super) fn inspection_reply(&mut self, action: &str, data: J) {
        if self.system != 4 || self.tab != 0 || self.jobs.cancel.load(Ordering::Relaxed) {
            self.study.inspection = None;
            self.jobs.status = "Inspection discarded. Active study unchanged.".into();
        } else if let Some(i) = self.study.inspection.as_mut() {
            if i.receive(action, data, &self.jobs.status) {
                self.commit_inspection();
            }
        }
    }
    pub(super) fn activate_inspection(&mut self) {
        if !self.jobs.busy() {
            if let Some(i) = self.study.inspection.as_mut() {
                if i.pending.is_none() && i.valid(&i.draft) {
                    self.jobs.submit(i.confirmation());
                }
            }
        }
    }
    fn commit_inspection(&mut self) {
        let Some(mut i) = self.study.inspection.take() else {
            return;
        };
        if i.pending.is_some() || !i.valid(&i.draft) {
            self.jobs.status = "Candidate changed. Reopen the original.".into();
            return;
        }
        self.study = Wizard {
            filename: i.file,
            coordinates: string(&i.draft["coordinates"]).into(),
            protein: i.format,
            inspected_site: i.site,
            original_sha: i.original,
            model_index: i.index,
            ..Default::default()
        };
        self.v.revision += 1;
        self.study_reply("study_structure", i.draft["model"].take());
    }
    pub(super) fn inspection_panel(&mut self, ui: &mut Ui) {
        if ui.button("Discard inspection").clicked() {
            if matches!(self.jobs.action.as_str(), "study_inspect" | "study_resolve") {
                self.jobs.cancel.store(true, Ordering::Relaxed);
            }
            self.study.inspection = None;
            return;
        }
        if self.jobs.busy() {
            ui.spinner();
            small(ui, "Checking coordinates…");
            return;
        }
        if self
            .study
            .inspection
            .as_mut()
            .is_some_and(|i| i.panel(ui, &mut self.jobs))
        {
            self.activate_inspection();
        }
    }
}

pub(super) fn provenance(ui: &mut Ui, text: &str) {
    if let Some((_, body)) = text.rsplit_once(TAG) {
        if let Ok(r) = serde_json::from_str::<J>(body) {
            show_recipe(ui, &r);
        }
    }
}
fn fragment_summary(ui: &mut Ui, r: &J) {
    if list(&r["fragmentEnds"]).is_empty() { return; }
    ui.strong("Exploratory fragment model");
    small(ui,"The deposited sequence continues. A positive N end and negative C end with one new OXT per chain can change electrostatics. Missing residues stay absent.");
    for end in list(&r["fragmentEnds"]) {
        ui.label(format!("{} – {}",string(&end["first"]),string(&end["last"])));
        small(ui,&format!("{} before · {} after · nearest component {:.1} Å", end["before"],end["after"],end["distance"].as_f64().unwrap_or_default()));
        small(ui,&format!("Proposed OXT (Å)  {}",end["oxygen"]));
    }
    small(ui,"Keep every protein chain. Choose a measured component with at least six heavy atoms for the box.");
}
pub(super) fn show_recipe(ui: &mut Ui, r: &J) {
    if r.is_object() {
        {
            ui.strong("Exploratory coordinate copy");
            fragment_summary(ui,r);
            ui.label(format!(
                "{} residue alternate choices",
                r["states"].as_object().map_or(0, |m| m.len())
            ));
            if !string(&r["tail"]).is_empty() {
                ui.label(format!("Modeled {} · CD, CE, NZ", string(&r["tail"])));
                small(ui,"Trial selection used the source environment, including bound components. Check the retained chains.");
            }
            ui.collapsing("Source and alternate positions", |ui| {
                small(ui, string(&r["source"]));
                if let Some(map) = r["states"].as_object() {
                    for (name, value) in map {
                        ui.label(format!("{name}  ·  {}", string(value)));
                    }
                }
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> (Inspection, J) {
        let raw = "original text".to_owned();
        let source = source_hash(&raw);
        let report = json!({"residues":2,"modelCount":1,"sites":[{"chains":["A","B"],"component":"L:1 LIG"}],
          "issues":[{"residue":"A:123 LYS","detail":"missing side chain CD, CE, NZ","location":"L:1 LIG · 4.5 Å"}],
          "groups":[{"residue":"A:2 ALA","location":"No measured site contact ≤5 Å","options":[
             {"state":"A","occupancy":0.5,"usable":true},{"state":"B","occupancy":0.5,"usable":true}]}],
          "tails":["A:123 LYS"]});
        let mut i = Inspection {
            raw,
            source,
            report,
            format: "pdb".into(),
            states: json!({}),
            ..Default::default()
        };
        let mut reply = i.job("study_resolve");
        reply["model"] = json!({"source":"pdb","action":"structure","sha256":i.source,
           "modelIndex":0,"modelCount":1,"fileSHA256":i.source,"residues":2,
           "labels":[["GLY"],["GLY"]],"ranges":[],"rows":[
           ["A",1,["N","C","C","O"],0,0,0,1,1,1,2,2,2,3,3,3],
           ["A",2,["N","C","C","O"],0,0,0,1,1,1,2,2,2,3,3,3]]});
        (i, reply)
    }

    #[test]
    fn rebuilt_candidate_must_match_entire_preview() {
        for path in [
            "/model/rows/0/3",
            "/model/labels/0/0",
            "/model/ranges",
            "/request",
            "/source",
            "/model/fileSHA256",
            "/tail",
        ] {
            let (mut i, reply) = setup();
            assert!(!i.receive("study_resolve", reply.clone(), ""));
            assert!(!i.draft.is_null());
            let mut checked = reply.clone();
            checked["request"] = i.confirmation()["request"].clone();
            *checked.pointer_mut(path).unwrap() = json!(-77);
            assert!(!i.receive("study_resolve", checked, ""));
            assert!(i.draft.is_null());
            assert!(!i.receive("study_resolve", reply, ""));
        }
        let (mut i, mut r) = setup();
        assert!(!i.receive("study_resolve", r.clone(), ""));
        r["request"] = i.confirmation()["request"].clone();
        assert!(i.receive("study_resolve", r.clone(), ""));
        assert!(!i.receive("study_resolve", r, ""));
    }

    #[test]
    fn checked_site_requires_unique_identity_and_all_contacting_chains() {
        let site = json!({"chains":["A","B"],"identity":["L",1,"","LIG",10]});
        let mut model = json!({"receptorScope":{"selection":{"roles":{"A":"retain","B":"retain"}}},
          "components":[{"chain":"L","number":1,"name":"LIG","insertion":"","heavy":10,"alt":[],
          "occupancy":[1.0],"center":[0,0,0],"extent":3.5}]});
        assert_eq!(remembered(&site, &model), Some((0, 19.)));
        model["receptorScope"]["selection"]["roles"]["B"] = json!("exclude");
        assert!(remembered(&site, &model).is_none());
        model["receptorScope"]["selection"]["roles"]["B"] = json!("retain");
        let duplicate = model["components"][0].clone();
        model["components"].as_array_mut().unwrap().push(duplicate);
        assert!(remembered(&site, &model).is_none());
    }

    #[test]
    fn site_search_accepts_annotated_subunits_and_exact_residue_labels() {
        let s=json!({"subunits":["L · proteasome beta type 5"],"chains":["L"],"residues":["L:43 TYR 3.45 Å"]});
        assert!(site_matches(&s,"β5"));
        assert!(site_matches(&s,"L:43 TYR"));
        assert!(!site_matches(&s,"L:44"));
    }

    #[test]
    fn inspection_wraps_and_drafts_stay_out_of_storage() {
        let (mut i, _) = setup();
        assert!(!i.receipt().to_string().contains(&i.raw));
        assert!(i.receipt()["candidateSHA256"].is_null());
        for width in [280., 310., 415.] {
            let mut panel = crate::ui_test::Panel::new(width);
            let mut jobs = Jobs::default();
            panel.show(|ui| {
                i.report["fragmentEnds"]=json!([{"first":"A:225 MET","last":"A:498 GLN","distance":17.4,"oxygen":[-10.553,52.53,26.34],"before":2,"after":17}]);
                i.panel(ui, &mut jobs);
                show_recipe(ui, &json!({"tail":"A:123 LYS","states":{"A:2 ALA":"A"}}));
            });
            for (name, r, clip) in &panel.labels {
                assert!(
                    r.right() <= clip.right() + 1. && r.left() >= clip.left() - 1.,
                    "clip {name} at {width}"
                );
            }
        }
        let w = Wizard {
            inspection: Some(i),
            receptor: "active".into(),
            ..Default::default()
        };
        let copy: Wizard = serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
        assert!(copy.inspection.is_none());
        assert_eq!(copy.receptor, "active");
    }
}
