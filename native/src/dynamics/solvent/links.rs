//! A locator never grants consent to prepare a system or start a batch.
use super::*;

#[derive(Clone, PartialEq, Debug)]
enum Pose {
    Example(usize, usize),
    Custom {
        archive: String,
        id: String,
        run: u64,
        rank: u64,
        index: usize,
        formula: String,
    },
}
// Recheck the locator at the transition. The report has already compared the
// chemistry, mapped graph, protocol and input digests against this same archive.
impl Study {
    pub(crate) fn pose_matches(a:&J,index:usize,archive:&J,id:&J)->bool{
        let point=|v:&J|list(v).len()==3 && list(v).iter().all(|x|x.as_f64().is_some_and(|n|n.abs()<100000.));
        let atoms=list(&a["poses"][index]["atoms"]);
        a["archiveSHA256"]==*archive && a["poses"][index]["id"]==*id
            && Pose::custom(a,index).is_some() && point(&a["center"])
            && a["size"].as_f64().is_some_and(|size|(8.0..=32.).contains(&size))
            && !atoms.is_empty() && atoms.iter().all(|atom|
                atom[0].as_str().is_some_and(|s|!s.trim().is_empty()) && point(&atom[1]))
    }
}
impl Pose {
    fn custom(a: &J, index: usize) -> Option<Self> {
        let p = &a["poses"][index];
        if a["schema"] != "oxiranyl-mac-study/3"
            || a["action"] != "dock"
            || !digest(&a["archiveSHA256"])
            || !unique_pose(a, p)
        {
            return None;
        }
        Some(Self::Custom {
            archive: raw(&a["archiveSHA256"]).into(),
            id: raw(&p["id"]).into(),
            run: p["run"].as_u64()?,
            rank: p["rank"].as_u64()?,
            index,
            formula: raw(&a["review"]["formula"]).into(),
        })
    }
    fn caption(&self) -> String {
        match self {
            Self::Custom {
                archive,
                run,
                rank,
                formula,
                ..
            } => format!(
                "{formula}  ·  Run {run}  ·  Pose {rank}  ·  Archive {}",
                &archive[..10]
            ),
            Self::Example(r, i) => format!("1IEP  ·  Run {}  ·  Pose {}", r + 1, i + 1),
        }
    }
    fn locates(&self, row: &J) -> bool {
        let Self::Custom {
            archive,
            id,
            run,
            rank,
            formula,
            ..
        } = self
        else {
            return false;
        };
        let plan = &row["plan"];
        row["damaged"] != true
            && plan["model"] == "docking"
            && row["source"]["archive"] == archive.as_str()
            && row["source"]["pose"] == id.as_str()
            && plan["run"] == *run
            && plan["rank"] == *rank
            && plan["formula"] == formula.as_str()
    }
}
pub(super) fn digest(v: &J) -> bool {
    raw(v).len() == 64 && raw(v).bytes().all(|b| b.is_ascii_hexdigit())
}
pub(super) fn unique_pose(a: &J, p: &J) -> bool {
    let poses = list(&a["poses"]);
    !raw(&p["id"]).is_empty()
        && count(&p["rank"]) > 0
        && count(&p["run"]) > 0
        && p["score"].is_number()
        && poses.iter().filter(|q| q["id"] == p["id"]).count() == 1
        && poses
            .iter()
            .filter(|q| q["run"] == p["run"] && q["rank"] == p["rank"])
            .count()
            == 1
}

#[derive(Default)]
pub(super) struct Link {
    selected: Option<Pose>,
    pending: Option<Pose>,
    filter: Option<Pose>,
    go_history: bool,
    go_saved: bool,
    has_study: bool,
    pub(super) return_blocked: bool,
}
impl Link {
    fn request(&mut self, ui: &mut Ui, selection: Option<Pose>, ready: bool, button: &str) {
        if ui
            .add_enabled(ready && selection.is_some(), egui::Button::new(button))
            .on_hover_text("Review a copy of the original pose before any preparation.")
            .on_disabled_hover_text(
                "Finish the active task or preview and select a current, mapped docking pose.",
            )
            .clicked()
        {
            self.pending = selection.clone();
            ui.ctx().request_repaint();
        }
        if matches!(selection, Some(Pose::Custom { .. }))
            && ui
                .add_enabled(ready, egui::Button::new("Linked batches"))
                .clicked()
        {
            self.filter = selection;
            self.go_history = true;
            ui.ctx().request_repaint();
        }
    }

    fn current(&self, request: &Pose) -> bool {
        !self.return_blocked && self.selected.as_ref() == Some(request)
    }
}
impl Study {
    pub(crate) fn can_filter(&self,archive:&J,pose:usize)->bool {
        self.available() && Pose::custom(archive,pose).is_some()
    }
    pub(crate) fn filter_pose(&mut self,archive:&J,pose:usize) {
        self.link.filter=Pose::custom(archive,pose);
        self.link.go_history=self.link.filter.is_some();
    }
    pub(crate) fn open_local(&mut self) {
        self.link.filter = None;
        self.send(json!({"op":"catalog"}));
    }

    pub(crate) fn dock_buttons(
        &mut self,
        ui: &mut Ui,
        ready: bool,
        system: usize,
        trial: usize,
        pose: usize,
        archive: &J,
    ) {
        let selection = if system == 2 {
            Some(Pose::Example(trial, pose))
        } else {
            Pose::custom(archive, pose)
        };
        self.link.request(ui, selection, ready, "Send to Dynamics");
    }
    pub(super) fn source_picker(&mut self, ui: &mut Ui) {
        if !crate::jobs::extended_reader() {
            return;
        }
        self.source_actions(ui);
    }
    fn source_actions(&mut self, ui: &mut Ui) {
        ui.group(|ui| {
            heading(ui, "From Docking");
            let ready = !self.link.return_blocked;
            if let Some(p @ Pose::Custom { .. }) = self.link.selected.clone() {
                ui.label(p.caption());
                ui.horizontal_wrapped(|ui| {
                    self.link.request(ui, Some(p), ready, "Use selected pose")
                });
            } else if self.link.has_study {
                muted(
                    ui,
                    "Select an original pose in your open Mac study, then choose Send to Dynamics.",
                );
            } else {
                muted(
                    ui,
                    "Open a mapped Mac docking study and select an original pose.",
                );
            }
            let action = if self.link.has_study {
                "Return to open study"
            } else {
                "Choose saved study…"
            };
            if ui
                .add_enabled(ready || self.link.has_study, egui::Button::new(action))
                .clicked()
            {
                self.link.go_saved = true;
                ui.ctx().request_repaint();
            }
            if !ready {
                muted(
                    ui,
                    "Finish the current task or close the edit preview first.",
                );
            }
        });
        ui.add_space(6.);
    }
    pub(super) fn filtered_catalog(&mut self, ui: &mut Ui) -> Vec<usize> {
        if let Some(p) = &self.link.filter {
            let caption = p.caption();
            ui.horizontal_wrapped(|ui| {
                ui.label(caption);
                if ui.button("Show all batches").clicked() {
                    self.link.filter = None;
                }
            });
        }
        let rows = list(&self.catalog["studies"])
            .iter()
            .enumerate()
            .filter_map(|(i, row)| {
                self.link
                    .filter
                    .as_ref()
                    .is_none_or(|p| p.locates(row))
                    .then_some(i)
            })
            .collect::<Vec<_>>();
        if rows.is_empty() {
            ui.label(if self.link.filter.is_some() {
                "No saved batches match this archive and pose."
            } else {
                "No saved batches yet."
            });
        }
        rows
    }
}
impl crate::App {
    pub(crate) fn study_links(&mut self, ctx: &egui::Context) {
        let busy =
            self.jobs.busy() || self.motion.refine.in_progress() || self.study.preview.active();
        let s = &mut self.motion.solvent;
        let l = &mut s.link;
        l.return_blocked = busy || s.session.is_some();
        l.has_study = self.custom.is_some();
        l.selected = match self.system {
            4 if self.study.page == 4 => Pose::custom(&self.jobs.custom, self.pose),
            2 => Some(Pose::Example(self.trial, self.pose)),
            _ => None,
        };
        if std::mem::take(&mut l.go_saved) {
            if l.has_study {
                self.return_to_custom_study();
            } else if !l.return_blocked {
                self.studies_open = true;
            }
            ctx.request_repaint();
            return;
        }
        if std::mem::take(&mut l.go_history) {
            if l.filter.as_ref().is_some_and(|p| l.current(p)) {
                s.send(json!({"op":"catalog"}));
                self.tab = 8;
                self.motion.page = 5;
            } else {
                l.filter = None;
                self.jobs.status = "Selection changed. Choose the original pose again.".into();
            }
            return;
        }
        let Some(request) = l.pending.take() else {
            return;
        };
        if !l.current(&request) {
            self.jobs.status = "The pose or worker changed. Select the pose again.".into();
            return;
        }
        if s.transfer.is_some() || s.form != Plan::default() || s.approved || s.result.is_object() {
            let mut replace = false;
            let mut cancel = false;
            let dialog=egui::Modal::new(egui::Id::new("replace-solvent-setup")).show(ctx,|ui|{
                ui.set_width(360f32.min(ctx.screen_rect().width()-52.));
                ui.heading("Replace solvent setup?");
                ui.label(request.caption());
                ui.label("Unsaved preparation and batch settings will be cleared. Saved batches stay in Local studies.");
                ui.horizontal_wrapped(|ui|{
                    cancel=ui.button("Cancel").clicked();
                    replace=ui.button("Replace setup").clicked();
                });
            });
            if !replace {
                if !cancel && !dialog.should_close() {
                    l.pending = Some(request);
                }
                return;
            }
        }
        match request {
            Pose::Example(r, i) => s.from_docking(None, r, i),
            Pose::Custom { index, .. } => s.from_docking(Some(&self.jobs.custom), 0, index),
        }
        self.jobs.status.clear();
        self.motion.page = 5;
        self.tab = 8;
    }
}

#[test]
fn linked_batches_never_match_by_formula_or_rank_alone() {
    let d = "a".repeat(64);
    let a = json!({"schema":"oxiranyl-mac-study/3","action":"dock","archiveSHA256":d,"review":{"formula":"CH4O"},
        "poses":[{"id":"p","run":3,"rank":1,"score":-0.5}]});
    let pose = Pose::custom(&a, 0).unwrap();
    let row = json!({"source":{"pose":"p","archive":d},"plan":{"run":3,"rank":1,"model":"docking","formula":"CH4O"}});
    assert!(pose.locates(&row));
    for (section, key) in [
        ("source", "archive"),
        ("source", "pose"),
        ("plan", "run"),
        ("plan", "rank"),
        ("plan", "formula"),
    ] {
        let mut other = row.clone();
        other[section][key] = J::Null;
        assert!(!pose.locates(&other));
    }
    let mut s = Study::default();
    s.link.selected = Some(pose.clone());
    let mut panel = crate::ui_test::Panel::new(320.);
    let buttons = |s: &mut Study, ui: &mut Ui| {
        ui.horizontal_wrapped(|ui| s.dock_buttons(ui, true, 4, 0, 0, &a));
    };
    panel.show(|ui| buttons(&mut s, ui));
    panel.click("Send to Dynamics", |ui| buttons(&mut s, ui));
    let pending = s.link.pending.take().unwrap();
    assert!(s.link.current(&pending));
    s.link.return_blocked = true;
    assert!(!s.link.current(&pending));
    s.link.return_blocked = false;
    s.link.selected = None;
    assert!(!s.link.current(&pending));
    panel.click("Linked batches", |ui| buttons(&mut s, ui));
    assert_eq!(s.link.filter, Some(pose));
    assert!(s.link.go_history && s.link.pending.is_none() && s.session.is_none());
    s.catalog = json!({"studies":[row,{"damaged":true}]});
    let mut panel = crate::ui_test::Panel::new(360.);
    panel.show(|ui| {
        assert_eq!(s.filtered_catalog(ui), vec![0]);
    });
    panel.click("Show all batches", |ui| {
        s.filtered_catalog(ui);
    });
    assert!(s.link.filter.is_none());
}

#[test]
fn picker_routes_an_open_study_without_promising_a_hidden_file_action() {
    let mut s = Study::default();
    let mut panel = crate::ui_test::Panel::new(340.);
    for (open, expected, absent) in [
        (false, "Choose saved study…", "Return to open study"),
        (true, "Return to open study", "Choose saved study…"),
    ] {
        s.link.has_study = open;
        s.link.return_blocked = open;
        panel.show(|ui| s.source_actions(ui));
        assert!(!panel.labels.iter().any(|(text, _, _)| text == absent));
        panel.click(expected, |ui| s.source_actions(ui));
        assert!(std::mem::take(&mut s.link.go_saved));
        assert!(s.session.is_none() && s.link.pending.is_none() && !s.approved);
    }
}

#[test]
fn handoff_requires_same_archive_index_and_unique_identity(){
    let sha=json!("d".repeat(64));
    let id=json!("p2");
    let mut a=json!({"action":"dock","schema":"oxiranyl-mac-study/3","archiveSHA256":sha,
        "center":[0,0,0],"size":20,
        "poses":[{"id":"p1","rank":1,"run":1,"score":0.},{"id":id,"rank":2,"run":1,"score":1.,"atoms":[["C",[0,1,2]]]}]});
    assert!(Study::pose_matches(&a,1,&sha,&id));
    for key in ["center","size","poses"] {
        let mut broken=a.clone();
        if key=="poses" {broken["poses"][1]["atoms"][0][1]=json!([1,2]);}
        else {broken[key]=J::Null;}
        assert!(!Study::pose_matches(&broken,1,&sha,&id));
    }
    assert!(!Study::pose_matches(&a,0,&sha,&id));
    assert!(!Study::pose_matches(&a,1,&json!("a".repeat(64)),&id));
    assert!(!Study::pose_matches(&a,3,&sha,&J::Null));
    a["poses"][0]["id"]=id.clone();
    assert!(!Study::pose_matches(&a,1,&sha,&id));
    a["poses"][1]["id"]=J::Null;
    assert!(!Study::pose_matches(&a,1,&sha,&J::Null));
}
