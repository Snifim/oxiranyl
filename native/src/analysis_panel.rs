//! Geometry only. Stored with layout, outside scientific records.
use crate::{appearance, egui, Ui};
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Layout {
    pub dynamics_hidden: bool,
    pub dynamics_width: f32,
    pub compact: bool,
    pub navigation: f32,
    pub expanded: bool,
    pub height: f32,
}
impl Default for Layout {
    fn default() -> Self {
        Self {
            dynamics_hidden: false,
            dynamics_width: 352.,
            compact: false,
            navigation: crate::shell::LEFT,
            expanded: false,
            height: 152.,
        }
    }
}
impl Layout {
    pub fn bounded(mut self) -> Self {
        self.dynamics_width = self.dynamics_width.clamp(318., 520.);
        self.height = self.height.clamp(128., 420.);
        self.navigation = self.navigation.clamp(210., 304.);
        self
    }
    pub fn inspector(&mut self, ui: &mut Ui, force: bool, body: impl FnOnce(&mut Ui)) {
        if !force && self.dynamics_hidden {
            return;
        }
        let width = ui.available_width();
        let limit = (width * 0.47).clamp(318., 520.);
        egui::SidePanel::right(ui.id().with("dynamics-inspector"))
            .resizable(false)
            .show_separator_line(false)
            .exact_width(self.dynamics_width.clamp(318., limit))
            .frame(appearance::side_frame(appearance::colors(ui).inspector))
            .show_inside(ui, |ui| {
                appearance::inspector_background(ui);
                appearance::resize_inspector(ui, &mut self.dynamics_width, limit);
                self.dynamics_width = self.dynamics_width.max(318.);
                body(ui);
            });
    }
    pub fn toggle(&mut self, ui: &mut Ui) {
        ui.toggle_value(&mut self.expanded, "Analysis")
            .on_hover_text("Show or hide analysis. In compact windows, select poses from Scores.");
    }
    pub fn show(&mut self, ui: &mut Ui, id: &str, body: impl FnOnce(&mut Ui)) {
        let h = ui.available_height();
        if !self.expanded {
            return;
        }
        if h < 170. {
            crate::small(ui, "Expand the window for analysis.");
            return;
        }
        // Reserve the time axis below the Solvent MD series controls in compact windows.
        let min_plot = if id=="solvent" && h>=258. {132.} else {84.};
        let mut height = self.height.min((h * 0.4).max(min_plot));
        if id == "scores" {
            if compact_scores(h, ui.available_width()) { return; }
            // Leave half the panel for the scene after tools, frame margins and spacing.
            height = height.min(h * 0.5 - tool_budget(ui.available_width()));
        }
        let fill = appearance::colors(ui);
        egui::TopBottomPanel::bottom(ui.id().with(("analysis", id)))
            .exact_height(height)
            .resizable(false)
            .show_separator_line(false)
            .frame(
                egui::Frame::new()
                    .inner_margin(egui::Margin::symmetric(12, 8))
                    .fill(fill.inspector),
            )
            .show_inside(ui, |ui| {
                let mut rect = ui.max_rect().expand2(egui::vec2(12., 8.));
                rect.max.y = rect.top() + 8.;
                let drag = ui
                    .interact(rect, ui.id().with("handle"), egui::Sense::click_and_drag())
                    .on_hover_and_drag_cursor(egui::CursorIcon::ResizeVertical);
                ui.painter()
                    .hline(rect.x_range(), rect.top(), (1., fill.rule));
                ui.painter().rect_filled(
                    egui::Rect::from_center_size(rect.center(), egui::vec2(36., 2.)),
                    1,
                    if drag.hovered() || drag.dragged() {
                        fill.secondary
                    } else {
                        fill.rule
                    },
                );
                if drag.dragged() {
                    self.height = (height - drag.drag_delta().y).clamp(128., 420.);
                    ui.ctx().request_repaint();
                }
                if drag.double_clicked() {
                    self.height = Self::default().height;
                }
                egui::ScrollArea::vertical()
                    .id_salt("plot-scroll")
                    .auto_shrink([false, false])
                    .show(ui, body);
            });
    }
}
#[test]
fn restore_layout_respects_viewer_limits() {
    let l = Layout {
        compact: true,
        navigation: 50.,
        height: 800.,
        expanded: true,
        ..Default::default()
    };
    let back: Layout = serde_json::from_str(&serde_json::to_string(&l).unwrap()).unwrap();
    assert_eq!(back, l);
    assert_eq!(back.bounded().navigation, 210.);
    assert_eq!(back.bounded().height, 420.);
}

// Score changes must precede building the molecule and contact list.
fn tool_budget(width: f32) -> f32 {
    if width < 540. { 170. } else { 120. }
}
pub(crate) fn compact_scores(height: f32, width: f32) -> bool {
    height * 0.5 - tool_budget(width) < 144.
}
pub(crate) fn pose_label(item:&crate::J, index:usize, system:usize, trial:usize) -> String {
    let rank = item["rank"].as_u64().unwrap_or((index+1) as u64);
    match system {
        0 => format!("Seed {}",item["seed"]),
        2 => format!("Run {} · Pose {rank}",trial+1),
        _ if item["run"].is_number() => format!("Run {} · Pose {rank}",item["run"]),
        _ => format!("Pose {rank}"),
    }
}
pub(crate) fn score_plot(ui: &mut Ui, poses: &[crate::J], system: usize, trial: usize,
                         pose: &mut usize, height: f32) {
    let Some(values) = poses.iter().map(|p| p["score"].as_f64()).collect::<Option<Vec<_>>>() else {
        crate::small(ui, "Scores unavailable for this view.");
        return;
    };
    let labels = poses.iter().enumerate().map(|(i, item)| pose_label(item, i, system, trial))
        .collect::<Vec<_>>();
    let mut trace = crate::chart::Trace::new("Vina · kcal/mol", &values);
    trace.labels = Some(&labels);
    trace.dots = true;
    trace.focus = Some(*pose);
    trace.interactive = true;
    trace.height = height;
    if let Some(index) = trace.show(ui) {
        *pose = index;
    }
}

pub(crate) fn score_picker(ui: &mut Ui, poses: &[crate::J], system:usize, trial:usize, pose:&mut usize) {
    let label = |(i,p):(usize,&crate::J)| {
        let value=p["score"].as_f64().map_or_else(||"Score unavailable".to_string(),
            |v|format!("{v:.3} kcal/mol"));
        format!("{}   ·   {value}",pose_label(p,i,system,trial))
    };
    let current=poses.get(*pose).map(|p|label((*pose,p))).unwrap_or_else(||"Select pose".into());
    appearance::dropdown(ui, "scores-compact", ui.available_width().min(358.), format!("Scores   ·   {current}"), |ui| {
        ui.strong("Vina score · kcal/mol");
        if poses.len() > 1 && ui.available_width() >= 210. {
            score_plot(ui, poses, system, trial, pose, 110.);
        }
        for (i,p) in poses.iter().enumerate() {
            ui.selectable_value(pose,i,label((i,p)));
        }
    });
}
#[test]
fn short_scores_preserve_identity_and_room_for_controls() {
    for width in [350., 510., 539., 540., 780., 1100.] {
        for h in [329.,330.,331.,420.,510.,527.,528.,550.,627.,628.,650.,880.] {
            assert_eq!(compact_scores(h, width), h < if width < 540. { 628. } else { 528. });
            if !compact_scores(h,width) {
                for stored in [128f32,152.,420.] {
                    let chart=stored.min(h*0.5-tool_budget(width));
                    assert!(h-chart-tool_budget(width)>=h*0.5);
                }
            }
        }
    }
    let row=serde_json::json!({"run":4,"rank":2,"seed":17});
    assert_eq!(pose_label(&row,0,0,0),"Seed 17");
    assert_eq!(pose_label(&row,0,2,2),"Run 3 · Pose 2");
    assert_eq!(pose_label(&row,0,4,0),"Run 4 · Pose 2");
}

#[test]
fn compact_pose_picker_selects_by_row_even_when_scores_tie() {
    let poses = [serde_json::json!({"rank":2, "score":-4.25}),
                 serde_json::json!({"rank":1, "score":-4.25})];
    for scale in [1., 2.] {
        let mut panel = crate::ui_test::Panel::new(410.);
        panel.scale(scale);
        let mut pose = 0;
        let mut draw = |ui: &mut Ui| score_picker(ui, &poses, 2, 1, &mut pose);
        panel.click("Scores   ·   Run 2 · Pose 2   ·   -4.250 kcal/mol", &mut draw);
        panel.click("Run 2 · Pose 1   ·   -4.250 kcal/mol", &mut draw);
        assert_eq!(pose, 1);
    }
}
