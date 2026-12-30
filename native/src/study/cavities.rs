//! A void is a proposal. Looking at it cannot change the current search box.
use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

mod evidence;
mod nearby;

static NEXT: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(super) struct Search {
    pending: Option<(u64, usize)>,
    receipt: Option<String>,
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
    comparison: Option<Vec3>,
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
        let at = project(self.center);
        let mut text = format!("Void {} · preview", self.rank);
        if let Some(other) = self.comparison {
            let to = project(other);
            let shift = other.distance(self.center);
            let distance = at.distance(to);
            let overlap = distance < 24.;
            text = if overlap {
                format!("Overlap · {shift:.2} Å · rotate")
            } else {
                format!("Void {} · {shift:.2} Å shift", self.rank)
            };
            let gold = Color32::from_rgb(255, 207, 88);
            let radius = if overlap { 14. } else { 9. };
            let x = egui::vec2(radius, 0.);
            let y = egui::vec2(0., radius);
            for (width, color) in [(4_f32, Color32::BLACK), (2_f32, gold)] {
                let stroke = egui::Stroke::new(width, color);
                if !overlap {
                    let dir = (to - at) / distance;
                    let steps = (distance / 10.).ceil().clamp(1., 128.) as usize;
                    let step = (distance - 22.) / steps as f32;
                    for i in 0..steps {
                        let start = at + dir * (11. + step * i as f32);
                        painter.line_segment([start, start + dir * step * 0.5], stroke);
                    }
                }
                painter.add(egui::Shape::closed_line(
                    vec![to + x, to + y, to - x, to - y],
                    stroke,
                ));
            }
        }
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
        for (width, color) in [(4_f32, Color32::BLACK), (2_f32, Color32::WHITE)] {
            for offset in [egui::vec2(9., 0.), egui::vec2(0., 9.)] {
                painter.line_segment([at - offset, at + offset], egui::Stroke::new(width, color));
            }
        }
        let font = egui::FontId::proportional(13.);
        let layout = painter.layout_no_wrap(text, font, Color32::WHITE);
        let size = layout.size();
        let safe = rect.intersect(painter.clip_rect()).shrink(5.);
        if !rect.contains(at) || safe.width() < size.x || safe.height() < size.y {
            return;
        }
        let clamp =
            |pos: egui::Pos2| egui::Rect::from_min_size(pos.clamp(safe.min, safe.max - size), size);
        // Check *after* clamping. At the edge a label may slide over a different atom.
        let open = |r: &egui::Rect| {
            !r.expand(16.).contains(at)
                && !self
                    .comparison
                    .is_some_and(|other| r.expand(21.).contains(project(other)))
                && !self
                    .points
                    .iter()
                    .any(|(p, _)| r.expand(12.).contains(project(*p)))
        };
        let top = at - egui::vec2(size.x * 0.5, size.y + 19.);
        let bottom = at + egui::vec2(-size.x * 0.5, 19.);
        let right = at + egui::vec2(19., -size.y * 0.5);
        let left = at - egui::vec2(size.x + 19., size.y * 0.5);
        let positions = [
            top,
            bottom,
            right,
            left,
            safe.left_top(),
            safe.right_top(),
            safe.left_bottom(),
            safe.right_bottom(),
        ];
        // In a crowded viewport retain the inspector's shift caption rather than cover evidence.
        let Some(bounds) = positions.into_iter().map(clamp).find(open) else {
            return;
        };
        painter.rect_filled(bounds.expand(4.), 4., Color32::from_black_alpha(205));
        painter.galley(bounds.min, layout, Color32::WHITE);
    }
}

fn start(w: &mut Wizard, jobs: &mut Jobs, receipt: Option<String>) {
    if jobs.busy() {
        return;
    }
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    w.voids = Search {
        pending: Some((id, w.page)),
        receipt,
        ..Default::default()
    };
    jobs.submit(
        json!({"action":"study_cavities","request":id,"protein":w.protein,
        "coordinates":w.coordinates,"modelIndex":w.model_index,"receptorSelection":w.scope.applied,
        "compareNearby":true}),
    );
}

impl App {
    fn choose_comparison(&mut self) {
        let page = self.study.page;
        let binding = self.study.voids.result["binding"].clone();
        self.study.voids.notice.clear();
        pick(&["json"], nearby::LIMIT, move |app, choice| {
            let w = &mut app.study;
            if app.system != 4
                || app.tab != 0
                || w.page != page
                || app.jobs.busy()
                || w.chain_preview().is_some()
                || w.inspection.is_some()
                || !matches(&binding, &app.jobs.custom, &w.scope.applied)
                || w.voids.result["binding"] != binding
                || !list(&app.jobs.custom["partialOccupancy"]).is_empty()
            {
                app.jobs.status =
                    "Comparison canceled. Return to the same file, model and chains.".into();
                return;
            }
            match choice {
                Ok((_, text)) => start(w, &mut app.jobs, Some(text)),
                Err(reason) => w.voids.notice = reason,
            }
        });
    }
    pub(super) fn void_reply(&mut self, data: J) {
        let w = &mut self.study;
        let result = &mut w.voids;
        let Some((id, page)) = result.pending else {
            return;
        };
        if data["request"]
            .as_u64()
            .is_some_and(|request| request != id)
        {
            return;
        }
        result.pending = None;
        let receipt = result.receipt.take();
        result.result = J::Null;
        if self.system == 4
            && self.tab == 0
            && w.page == page
            && matches!(page, 0 | 2)
            && data["request"] == id
            && !self.jobs.cancel.load(Ordering::Relaxed)
            && matches(&data["binding"], &self.jobs.custom, &w.scope.applied)
            && list(&self.jobs.custom["partialOccupancy"]).is_empty()
            && evidence::valid(&data, &w.coordinates)
            && nearby::valid(&data)
        {
            if let Some(text) = receipt {
                result.notice=if nearby::check(&data,&text){
                    "Exact match to a fresh search. This verifies the comparison file only."
                }else{
                    "Comparison mismatch. Check the file, model, chains and app version. Showing fresh results only."
                }.into();
            }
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
            if result.result.is_object() {
                result.notice.clear();
            }
            result.result = J::Null;
            result.preview = None;
        }
        let mut selected = None;
        let mut inspect = false;
        let mut verify = false;
        let mut search = false;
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
            small(ui,"Geometric suggestions · Biological site unconfirmed");
            if ui.link("How are holds decided?").clicked(){
                self.guide_query="Void search".into();
                self.guide=true;
            }
            if ui.add_enabled(!self.jobs.busy() && w.scope.applied.is_object(),egui::Button::new("Find voids"))
                .on_hover_text("Find empty regions in the retained chains. Review the original atoms before using a center.")
                .on_disabled_hover_text(if self.jobs.busy() {"Wait for the active job."} else {"Apply the chain selection first."})
                .clicked() {
                search=true;
                return;
            }
            if result.receipt.is_some(){small(ui,"Recomputing the comparison…");}
            if !result.notice.is_empty(){ ui.label(&result.notice); }
            if !result.result.is_object(){return;}
            let data=&result.result;
            let candidates=list(&data["candidates"]);
            ui.label(format!("{} clusters · {} displayed",data["clusters"],candidates.len()));
            ui.horizontal_wrapped(|ui|{
                inspect=ui.add_enabled(!self.jobs.busy(),egui::Button::new("Inspect source…")).clicked();
                ui.menu_button("Files",|ui|{
                ui.set_max_width(245.);
                ui.label("Reports include original coordinates and identifiers. Keep locally.");
                ui.separator();
                if ui.button("Save site review…").on_hover_text("Includes all displayed proposals, obstruction coordinates and source identifiers.").clicked(){
                    if let Ok(bytes)=serde_json::to_vec_pretty(&evidence::note(data)){
                        self.jobs.status=save("site-inspection.json",&bytes);
                    }
                }
                if ui.button("Save comparison…").on_hover_text("Includes all proposals, original obstruction coordinates and nearby points. Keep locally.").clicked(){
                    self.jobs.status=nearby::export(data);
                }
                verify=ui.add_enabled(!self.jobs.busy(),egui::Button::new("Check comparison…")).on_hover_text("Choose a comparison saved by this version. Recompute from the current structure and check for an exact match.").clicked();
            });
            });
            if candidates.is_empty(){small(ui,"No qualifying voids. Select a residue or component instead.");return;}
            if w.page==0 {small(ui,"Preview only · Apply on Site with the same chains.");}
            if let Some(i)=evidence::regions(ui,data,&mut result.filter,&mut result.preview,w.page==2){
                selected=Some((i,candidates[i].clone(),data["binding"].clone()));
            }
        });
        if response.body_returned.is_none() {
            result.preview = None;
        }
        if search {
            start(&mut self.study, &mut self.jobs, None);
            return;
        }
        if verify {
            self.choose_comparison();
            return;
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
        comparison: None,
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
