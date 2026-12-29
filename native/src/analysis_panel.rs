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
            .on_hover_text("Show or hide the lower plot. Drag its top edge to resize.");
    }
    pub fn show(&mut self, ui: &mut Ui, id: &str, body: impl FnOnce(&mut Ui)) {
        let h = ui.available_height();
        if !self.expanded {
            return;
        }
        if id=="scores" && h<330. {
            crate::small(ui,"Scores in inspector · Enlarge view for chart");
            return;
        }
        if h < 170. {
            crate::small(ui, "Expand the window for analysis.");
            return;
        }
        // Reserve the time axis below the Solvent MD series controls in compact windows.
        let min_plot = if id=="solvent" && h>=258. {132.} else {84.};
        let height = self.height.min((h * 0.4).max(min_plot));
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
