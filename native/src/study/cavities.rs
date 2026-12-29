//! A void is a proposal. Looking at it cannot change the current search box.
use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

mod evidence;

static NEXT: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(super) struct Search {
    pending: Option<(u64, usize)>,
    result: J,
    notice: String,
    filter: usize,
    preview: Option<usize>,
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

impl Wizard {
    pub(super) fn clear_site_marker(&mut self) {
        self.voids.preview = None;
    }
    pub(crate) fn site_marker(&self, model: &J) -> Option<SiteMarker> {
        let data = &self.voids.result;
        if !matches!(self.page, 0 | 2)
            || self.chain_preview().is_some()
            || self.inspection.is_some()
            || !matches(&data["binding"], model, &self.scope.applied)
            || !list(&model["partialOccupancy"]).is_empty()
        {
            return None;
        }
        evidence::marker(data, self.voids.preview)
    }
}

pub(crate) struct SiteMarker {
    center: Vec3,
    rank: usize,
    points: Vec<(Vec3, bool)>,
}

impl SiteMarker {
    pub(crate) fn allow_site_edits(marker: Option<&Self>, enabled: bool) -> bool {
        enabled && marker.is_none()
    }

    pub(crate) fn paint(
        &self,
        ui: &Ui,
        rect: egui::Rect,
        camera: &render::Camera,
        origin: Vec3,
        extent: f32,
    ) {
        let painter = ui.painter().with_clip_rect(rect);
        let project = |point: Vec3| {
            let p = camera.rot * (point - origin);
            rect.center()
                + camera.pan
                + egui::vec2(p.x, -p.y) * camera.zoom * rect.width().min(rect.height())
                    / (2. * extent.max(0.01))
        };
        for &(p, water) in &self.points {
            let at = project(p);
            let fill = if water {
                Color32::from_rgb(63, 202, 218)
            } else {
                Color32::from_rgb(237, 127, 114)
            };
            let border = egui::Stroke::new(1.5_f32, Color32::BLACK);
            if water {
                painter.circle(at, 5., fill, border);
            } else {
                painter.rect(
                    egui::Rect::from_center_size(at, egui::Vec2::splat(9.)),
                    1.,
                    fill,
                    border,
                    egui::StrokeKind::Outside,
                );
            }
        }
        let at = project(self.center);
        for (width, color) in [(4_f32, Color32::BLACK), (2_f32, Color32::WHITE)] {
            for offset in [egui::vec2(9., 0.), egui::vec2(0., 9.)] {
                painter.line_segment([at - offset, at + offset], egui::Stroke::new(width, color));
            }
        }
        let text = format!("Void {} · preview", self.rank);
        let font = egui::FontId::proportional(13.);
        let where_ = at + egui::vec2(0., -15.);
        let layout = painter.layout_no_wrap(text, font, Color32::WHITE);
        let bounds = egui::Align2::CENTER_BOTTOM.anchor_size(where_, layout.size());
        painter.rect_filled(bounds.expand(4.), 4., Color32::from_black_alpha(205));
        painter.galley(bounds.min, layout, Color32::WHITE);
    }
}

impl App {
    pub(super) fn void_reply(&mut self, data: J) {
        let w = &mut self.study;
        let result = &mut w.voids;
        let Some((id, page)) = result.pending.take() else {
            return;
        };
        result.result = J::Null;
        if self.system == 4
            && self.tab == 0
            && w.page == page
            && matches!(page, 0 | 2)
            && data["request"] == id
            && !self.jobs.cancel.load(Ordering::Relaxed)
            && matches(&data["binding"], &self.jobs.custom, &w.scope.applied)
            && evidence::valid(&data, &w.coordinates)
        {
            result.result = data;
        } else {
            result.notice = if data.is_null() {
                self.jobs.status.clone()
            } else {
                "Search outdated or incomplete. Box unchanged. Find voids again.".into()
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
            result.preview = None;
        }
        let mut selected = None;
        let mut inspect = false;
        let partial = list(&m["partialOccupancy"]);
        if !partial.is_empty() {
            result.preview = None;
            ui.strong("Void search on hold");
            inspection::choices::partial(ui, partial, true);
            if w.page == 2
                && ui
                    .add_enabled(!self.jobs.busy(), egui::Button::new("Inspect original…"))
                    .clicked()
            {
                self.inspect_original(self.study.model_index);
            }
            return;
        }
        let response=ui.collapsing("Explore voids without a bound ligand", |ui|{
            small(ui,"Exploratory geometry · 2 Å grid. Rotation, missing atoms and chain selection can affect rank. Confirm the biological site separately.");
            if ui.add_enabled(!self.jobs.busy() && w.scope.applied.is_object(),egui::Button::new("Find voids")).clicked() {
                let id=NEXT.fetch_add(1,Ordering::Relaxed);
                *result=Search{pending:Some((id,w.page)),..Default::default()};
                self.jobs.submit(json!({"action":"study_cavities","request":id,"protein":w.protein,
                    "coordinates":w.coordinates,"modelIndex":w.model_index,"receptorSelection":w.scope.applied}));
            }
            if !result.notice.is_empty(){ ui.label(&result.notice); }
            if !result.result.is_object(){return;}
            let data=&result.result;
            let candidates=list(&data["candidates"]);
            ui.label(format!("{} clusters · {} displayed",data["clusters"],candidates.len()));
            small(ui,"Clearance uses retained heavy atoms. Any original heavy atom closer than 3.25 Å blocks use, including excluded chains. Check the entire box.");
            ui.horizontal_wrapped(|ui|{
                inspect=ui.add_enabled(!self.jobs.busy(),egui::Button::new("Inspect source…")).clicked();
                if ui.button("Save site review…").on_hover_text("Includes all displayed proposals, obstruction coordinates and source identifiers.").clicked(){
                    if let Ok(bytes)=serde_json::to_vec_pretty(&evidence::note(data)){
                        self.jobs.status=save("site-inspection.json",&bytes);
                    }
                }
            });
            if candidates.is_empty(){small(ui,"No qualifying voids. Select a residue or component instead.");return;}
            if w.page==0 {small(ui,"Preview only. These results stay available on Site for the same chains. Apply a center there after choosing the receptor and ligand.");}
            if let Some(i)=evidence::regions(ui,data,&mut result.filter,&mut result.preview,w.page==2){
                selected=Some((i,candidates[i].clone(),data["binding"].clone()));
            }
        });
        if response.body_returned.is_none() {
            result.preview = None;
        }
        if inspect {
            self.inspect_original(self.study.model_index);
            return;
        }
        if self.study.page != 2 {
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
    let mut form = crate::ui_test::Panel::new(280.);
    restored.protocol.portable = false;
    form.show(|ui| restored.storage_controls(ui));
    assert!(form
        .labels
        .iter()
        .any(|(name, _, _)| name.contains("Review paused")));
    form.click("Include exact inputs in study", |ui| {
        restored.storage_controls(ui)
    });
    assert!(restored.protocol.portable);
    restored.protocol.site = "manual";
    form.show(|ui| restored.storage_controls(ui));
    assert!(form
        .labels
        .iter()
        .any(|(name, _, _)| name.contains("Optional storage")));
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

#[test]
fn preview_is_read_only_even_on_projected_handle() {
    let mut panel = crate::ui_test::Panel::new(280.);
    let mut camera = render::Camera::default();
    camera.rot = glam::Quat::from_rotation_z(0.36);
    camera.zoom = 1.5;
    let center = Vec3::splat(1.);
    let corner = center + Vec3::splat(8.);
    let overlay = SiteMarker {
        center: corner,
        rank: 2,
        points: vec![(corner, true)],
    };
    let rect = egui::Rect::from_min_size(egui::pos2(10., 10.), egui::vec2(250., 250.));
    let p = camera.rot * corner;
    let at = rect.center() + camera.pan + egui::vec2(p.x, -p.y) * camera.zoom * 250. / 60.;
    let draw = |ui: &mut Ui| {
        let enabled = SiteMarker::allow_site_edits(Some(&overlay), true);
        assert!(!enabled);
        overlay.paint(ui, rect, &camera, Vec3::ZERO, 30.);
        assert!(
            crate::study::paint_box(ui, rect, &camera, Vec3::ZERO, 30., center, 16., enabled)
                .is_none()
        );
    };
    panel.show(draw);
    panel.click_at(at, draw);
    assert!(panel.labels.iter().any(|(s, _, _)| s == "Void 2 · preview"));
    assert!(SiteMarker::allow_site_edits(None, true));
    assert!(!SiteMarker::allow_site_edits(None, false));
}
