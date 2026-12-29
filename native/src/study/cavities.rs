//! A void is a proposal. Looking at it cannot change the current search box.
use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(super) struct Search {
    pending: Option<u64>,
    result: J,
    notice: String,
}

fn matches(binding: &J, model: &J, selection: &J) -> bool {
    binding["method"] == "opposing-rays/1"
        && binding["file"].is_string()
        && binding["file"] == model["fileSHA256"]
        && binding["index"] == model["modelIndex"]
        && binding["model"] == model["sha256"]
        && selection.is_object()
        && binding["selection"] == *selection
        && model["receptorScope"]["selection"] == *selection
}

fn details(ui: &mut Ui, p: &J) {
    let chains = list(&p["chains"])
        .iter()
        .filter_map(J::as_str)
        .collect::<Vec<_>>()
        .join(", ");
    ui.label(format!(
        "Chains {chains} · {} grid points · {} of 13 opposing rays",
        p["sites"], p["pairs"]
    ));
    ui.label(format!(
        "Center {} Å · half-spans {} Å · proposed side {} Å",
        p["center"], p["extent"], p["side"]
    ));
    if p["modeledTail"] == true {
        small(ui, "Includes a modeled side chain in the search input.");
    }
    for v in list(&p["issues"]) {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            v.as_str().unwrap_or("Review source"),
        );
    }
    ui.collapsing("Lining residues within 8 Å", |ui| {
        for v in list(&p["lining"]) {
            ui.label(v.as_str().unwrap_or("?"));
        }
    });
}

impl App {
    pub(super) fn void_reply(&mut self, data: J) {
        let w = &mut self.study;
        let result = &mut w.voids;
        let Some(id) = result.pending.take() else {
            return;
        };
        result.result = J::Null;
        if self.system == 4
            && self.tab == 0
            && w.page == 2
            && data["request"] == id
            && !self.jobs.cancel.load(Ordering::Relaxed)
            && matches(&data["binding"], &self.jobs.custom, &w.scope.applied)
        {
            result.result = data;
        } else {
            result.notice = if data.is_null() {
                self.jobs.status.clone()
            } else {
                "Discarded outdated search. Current box unchanged.".into()
            };
        }
    }
    pub(super) fn void_panel(&mut self, ui: &mut Ui) {
        let m = &self.jobs.custom;
        let w = &mut self.study;
        if w.chain_preview().is_some() {
            return;
        }
        let result = &mut w.voids;
        if !matches(&result.result["binding"], m, &w.scope.applied) {
            result.result = J::Null;
        }
        let mut selected = None;
        let mut inspect = false;
        ui.collapsing("Explore voids without a bound ligand", |ui|{
            small(ui,"Exploratory geometric search · 2 Å grid. Rotation, missing atoms and chain selection can change the ranking. Confirm the biological site separately.");
            if ui.add_enabled(!self.jobs.busy() && w.scope.applied.is_object(),egui::Button::new("Find voids")).clicked() {
                let id=NEXT.fetch_add(1,Ordering::Relaxed);
                *result=Search{pending:Some(id),..Default::default()};
                self.jobs.submit(json!({"action":"study_cavities","request":id,"protein":w.protein,
                    "coordinates":w.coordinates,"modelIndex":w.model_index,"receptorSelection":w.scope.applied}));
            }
            if !result.notice.is_empty(){ ui.label(&result.notice); }
            if !result.result.is_object(){return;}
            let candidates=list(&result.result["candidates"]);
            ui.label(format!("{} clusters · {} displayed",result.result["clusters"],candidates.len()));
            small(ui,"Clearance is distance to the nearest retained heavy atom center. A source atom within 3.25 Å blocks the proposal. Inspect excluded components and the entire box.");
            if candidates.iter().any(|p|!list(&p["issues"]).is_empty()){
                small(ui,"A blocked center may already contain a ligand or solvent. Inspect the original component before choosing a site.");
                inspect=ui.button("Inspect source components…").clicked();
            }
            if candidates.is_empty(){ small(ui,"No qualifying voids. Select a residue or component instead."); }
            for (i,p) in candidates.iter().enumerate(){
                let radius=p["radiusMilli"].as_f64().unwrap_or_default()/1000.;
                ui.push_id(i, |ui|{
                    ui.collapsing(format!("Void {}  ·  {:.2} Å clearance",i+1,radius), |ui|{
                        details(ui,p);
                        if ui.add_enabled(p["issues"]==json!([]),egui::Button::new("Use this center and side")).clicked(){
                            selected=Some((i,p.clone(),result.result["binding"].clone()));
                        }
                    });
                });
            }
        });
        if inspect {
            self.inspect_original(self.study.model_index);
            return;
        }
        if let Some((i, p, binding)) = selected {
            if let (Ok(center), Some(side)) = (
                serde_json::from_value::<[f32; 3]>(p["center"].clone()),
                p["side"].as_u64(),
            ) {
                self.study.void_site = json!({"binding":binding,"candidate":p});
                self.apply_center("cavity", Some(i), center);
                self.resize_box(side as f32);
            }
        }
    }

    pub(super) fn applied_void(&self, ui: &mut Ui) -> bool {
        let w = &self.study;
        if w.protocol.site != "cavity" {
            return true;
        }
        let p = &w.void_site["candidate"];
        let valid = matches(&w.void_site["binding"], &self.jobs.custom, &w.scope.applied)
            && w.protocol.anchor.is_some()
            && w.protocol.anchor == p["rank"].as_u64().map(|v| v as usize)
            && p["identity"].is_string()
            && p["issues"] == json!([])
            && serde_json::from_value::<[f32; 3]>(p["center"].clone()).ok()
                == Some(self.jobs.center);
        if !valid {
            ui.label("Void selection changed. Find and select a center again.");
            return false;
        }
        ui.strong(format!("Applied void · {:.1} Å side", self.jobs.size));
        details(ui, p);
        if self.jobs.size < p["side"].as_f64().unwrap_or_default() as f32 {
            small(
                ui,
                "Side reduced below the proposal. Verify pocket and ligand coverage.",
            );
        }
        small(ui,"Reconstructed from the retained chains during review. Include exact inputs to keep the source evidence.");
        w.protocol.portable
    }
}

#[test]
fn changes_break_void_binding() {
    let roles = json!({"A":"retain","B":"exclude"});
    let m =
        json!({"fileSHA256":"f","sha256":"m","modelIndex":0,"receptorScope":{"selection":roles}});
    let b = json!({"file":"f","model":"m","index":0,"selection":roles,"method":"opposing-rays/1"});
    assert!(matches(&b, &m, &roles));
    assert!(!matches(&b, &m, &json!({"A":"retain","B":"retain"})));
    for k in ["file", "index", "model", "method", "selection"] {
        let mut bad = b.clone();
        bad[k] = J::Null;
        assert!(!matches(&bad, &m, &roles));
    }
}

#[test]
fn void_draft_requires_review_and_details_fit_the_inspector() {
    let mut w = Wizard::default();
    let binding = json!({"model":"m","file":"f","method":"opposing-rays/1","index":0,
        "selection":{"modelSHA256":"m","roles":{"A":"retain"}}});
    let p = json!({"identity":"abc","center":[10,15,20],"rank":2,"extent":[4,4,6],"chains":["A","B"],
            "sites":14,"pairs":9,"side":22,"issues":[],"lining":["A:116 SER · 4.00 Å"]});
    w.protocol.site = "cavity";
    w.protocol.anchor = Some(2);
    w.protocol.portable = true;
    w.scope.applied = binding["selection"].clone();
    w.void_site = json!({"binding":binding,"candidate":p});
    w.approved = true;
    w.site_confirmed = true;
    let mut restored: Wizard = serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
    restored.resume_draft(&json!({"receptorScope":{"selection":w.scope.applied}}));
    assert_eq!(restored.protocol.site, "cavity");
    assert_eq!(restored.protocol.anchor, Some(2));
    assert!(restored.voids.result.is_null());
    let job = restored.payload(&Jobs::default(), "study_dock");
    assert_eq!(job["cavityID"], "abc");
    assert_eq!(job["confirmed"], false);
    let mut form=crate::ui_test::Panel::new(280.);
    restored.protocol.portable=false;
    form.show(|ui|restored.storage_controls(ui));
    assert!(form.labels.iter().any(|(name,_,_)|name.contains("Review paused")));
    form.click("Include exact inputs in study",|ui|restored.storage_controls(ui));
    assert!(restored.protocol.portable);
    restored.protocol.site="manual";
    form.show(|ui|restored.storage_controls(ui));
    assert!(form.labels.iter().any(|(name,_,_)|name.contains("Optional storage")));
    for width in [280., 320., 410.] {
        let mut panel = crate::ui_test::Panel::new(width);
        panel.show(|ui| details(ui, &p));
        for (name, r, clip) in &panel.labels {
            assert!(
                r.right() <= clip.right() + 1. && r.left() >= clip.left() - 1.,
                "clipped {name}"
            );
        }
    }
}
