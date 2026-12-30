//! One treatment for mutually exclusive panes. Commands live outside this control.
//! Keys are destination identities, never positions in a filtered list.
use super::*;
use egui::{FontId, Key, RichText, Ui};

#[derive(Clone, Copy)]
pub(crate) struct Pane<'a> {
    pub key: usize,
    pub label: &'a str,
    hint: &'a str,
    pub blocked: Option<&'a str>,
}

impl<'a> Pane<'a> {
    pub fn new(key: usize, label: &'a str, hint: &'a str) -> Self {
        Self {
            key,
            label,
            hint,
            blocked: None,
        }
    }
    pub fn unavailable(mut self, reason: Option<&'a str>) -> Self {
        self.blocked = reason;
        self
    }
}

pub(crate) fn sections(
    ui: &mut Ui,
    id: &'static str,
    name: &str,
    index: &mut usize,
    names: &[&str],
) -> bool {
    let items: Vec<_> = names
        .iter()
        .enumerate()
        .map(|(i, label)| Pane::new(i, label, ""))
        .collect();
    if let Some(next) = views(ui, id, name, *index, &items) {
        *index = next;
        true
    } else {
        false
    }
}

fn neighbor(items: &[Pane<'_>], from: usize, forward: bool) -> Option<usize> {
    let n = items.len();
    (1..n)
        .map(|step| (from + if forward { step } else { n - step }) % n)
        .find(|&j| items[j].blocked.is_none())
}

fn arrow(ui: &Ui, response: &egui::Response) -> Option<bool> {
    if !response.has_focus() || !response.enabled() || ui.memory(|m| m.any_popup_open()) {
        return None;
    }
    ui.memory_mut(|m| {
        m.set_focus_lock_filter(
            response.id,
            egui::EventFilter {
                horizontal_arrows: true,
                ..Default::default()
            },
        )
    });
    ui.input_mut(|i| {
        if i.consume_key(egui::Modifiers::NONE, Key::ArrowRight) {
            Some(true)
        } else if i.consume_key(egui::Modifiers::NONE, Key::ArrowLeft) {
            Some(false)
        } else {
            None
        }
    })
}

fn explain(response: &egui::Response, item: Pane<'_>) {
    if let Some(reason) = item.blocked {
        response.clone().on_disabled_hover_text(reason);
    } else if !item.hint.is_empty() {
        response.clone().on_hover_text(item.hint);
    }
}

// A small rounded rail for related views. Measure at the actual font size.
// A named picker takes over as a unit before the row would wrap.
pub(crate) fn views(
    ui: &mut Ui,
    id: &'static str,
    name: &str,
    current: usize,
    items: &[Pane<'_>],
) -> Option<usize> {
    if items.is_empty() {
        return None;
    }
    let p = colors(ui);
    let width = ui.available_width();
    let active = items.iter().position(|v| v.key == current);
    let text_width = |s: &str| {
        ui.painter()
            .layout_no_wrap(s.into(), FontId::proportional(13.), p.ink)
            .size()
            .x
            .ceil()
    };
    let sizes: Vec<_> = items
        .iter()
        .map(|item| (text_width(item.label) + 22.).max(38.))
        .collect();
    let required = sizes.iter().sum::<f32>() + 3. * (items.len() - 1) as f32 + 10.;
    let mut target = None;
    if required > width {
        let label = active.map_or(name, |i| items[i].label);
        let pick = (text_width(label) + 50.).max(154.).min(width);
        let show_name = text_width(name) + pick + 24. <= width && active.is_some();
        ui.horizontal_wrapped(|ui| {
            if show_name {
                ui.label(name);
            }
            let resp = dropdown(ui, id, pick, RichText::new(label).strong(), |ui| {
                if items.len() > 11 {
                    ui.spacing_mut().interact_size.y = 24.;
                    ui.spacing_mut().item_spacing.y = 2.;
                    ui.spacing_mut().button_padding.y = 3.;
                }
                for (i, &item) in items.iter().enumerate() {
                    let r = ui.add_enabled(
                        item.blocked.is_none(),
                        egui::SelectableLabel::new(active == Some(i), item.label),
                    );
                    explain(&r, item);
                    if r.clicked() {
                        target = Some(i);
                        ui.memory_mut(|m| m.close_popup());
                    }
                }
            });
            if let Some(i) = active {
                explain(&resp, items[i]);
                if let Some(forward) = arrow(ui, &resp) {
                    target = neighbor(items, i, forward);
                }
            }
            if target.is_some() {
                resp.request_focus();
            }
        });
    } else {
        ui.push_id(id, |ui| {
            egui::Frame::new()
                .fill(p.sidebar)
                .corner_radius(10)
                .inner_margin(3)
                .stroke(if high_contrast() {
                    egui::Stroke::new(1_f32, p.rule)
                } else {
                    egui::Stroke::NONE
                })
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 3.;
                        ui.spacing_mut().button_padding = egui::vec2(8., 4.);
                        ui.spacing_mut().interact_size.y = 26.;
                        let inactive = &mut ui.style_mut().visuals.widgets.inactive;
                        inactive.weak_bg_fill = Color32::TRANSPARENT;
                        inactive.bg_fill = Color32::TRANSPARENT;
                        inactive.bg_stroke = egui::Stroke::NONE;
                        let mut responses = Vec::with_capacity(items.len());
                        for (i, &item) in items.iter().enumerate() {
                            let selected = active == Some(i);
                            let text = RichText::new(item.label).size(13.).color(if selected {
                                p.ink
                            } else {
                                p.secondary
                            });
                            let mut button =
                                egui::Button::new(if selected { text.strong() } else { text })
                                    .min_size(egui::vec2(sizes[i], 26.))
                                    .corner_radius(7)
                                    .selected(selected);
                            if selected {
                                button = button
                                    .fill(if ui.visuals().dark_mode {
                                        p.selected
                                    } else {
                                        p.raised
                                    })
                                    .stroke(if high_contrast() {
                                        egui::Stroke::new(1_f32, p.ink)
                                    } else {
                                        egui::Stroke::NONE
                                    });
                            }
                            let r = ui
                                .push_id(item.key, |ui| {
                                    ui.add_enabled(item.blocked.is_none(), button)
                                })
                                .inner;
                            explain(&r, item);
                            if r.has_focus() {
                                ui.painter().rect_stroke(
                                    r.rect,
                                    7.,
                                    egui::Stroke::new(1.5_f32, p.ink),
                                    egui::StrokeKind::Inside,
                                );
                            }
                            if r.clicked() {
                                target = Some(i);
                            }
                            if let Some(forward) = arrow(ui, &r) {
                                target = neighbor(items, i, forward);
                            }
                            responses.push(r);
                        }
                        if let Some(i) = target {
                            responses[i].request_focus();
                        }
                    });
                });
        });
    }
    target
        .filter(|&i| active != Some(i) && items[i].blocked.is_none())
        .map(|i| items[i].key)
}

#[test]
fn arrows_skip_unavailable_views_and_keep_destination_keys() {
    use crate::ui_test::Panel;
    let mut panel = Panel::new(520.);
    let current = std::cell::Cell::new(40);
    let mut draw = |ui: &mut Ui| {
        let items = [
            Pane::new(40, "Runs", ""),
            Pane::new(18, "Analyze", "").unavailable(Some("No results")),
            Pane::new(91, "Archive", ""),
        ];
        if let Some(k) = views(ui, "test", "Pages", current.get(), &items) {
            current.set(k);
        }
    };
    panel.click("Analyze", &mut draw);
    assert_eq!(current.get(), 40);
    panel.click("Runs", &mut draw);
    panel.key(Key::ArrowRight, &mut draw);
    assert_eq!(current.get(), 91);
    panel.key(Key::ArrowRight, &mut draw);
    assert_eq!(current.get(), 40);
    panel.key(Key::ArrowLeft, &mut draw);
    assert_eq!(current.get(), 91);
}

#[test]
fn compact_menu_accepts_keyboard_navigation_without_selecting_blocked_views() {
    use crate::ui_test::Panel;
    let mut panel = Panel::new(245.);
    let current = std::cell::Cell::new(10);
    let mut draw = |ui: &mut Ui| {
        let items = [
            Pane::new(10, "Measurements", ""),
            Pane::new(11, "Research overview", "").unavailable(Some("No project")),
            Pane::new(12, "Project & history", ""),
        ];
        if let Some(k) = views(ui, "test", "Project view", current.get(), &items) {
            current.set(k);
        }
    };
    panel.show(&mut draw);
    panel.key(Key::Tab, &mut draw);
    panel.key(Key::ArrowRight, &mut draw);
    assert_eq!(current.get(), 12);
    panel.key(Key::ArrowLeft, &mut draw);
    assert_eq!(current.get(), 10);
}

#[test]
fn adaptive_tabs_stay_in_both_mac_palettes() {
    for dark in [true, false] {
        for scale in [1., 2.] {
            let ctx = egui::Context::default();
            ctx.set_visuals(if dark {
                egui::Visuals::dark()
            } else {
                egui::Visuals::light()
            });
            install(&ctx, true);
            ctx.set_pixels_per_point(scale);
            for w in [340., 540., 920.] {
                let mut index = 1;
                let _ = ctx.run(
                    egui::RawInput {
                        screen_rect: Some(egui::Rect::from_min_size(
                            egui::Pos2::ZERO,
                            egui::vec2(w, 400.),
                        )),
                        ..Default::default()
                    },
                    |ctx| {
                        egui::CentralPanel::default().show(ctx, |ui| {
                            let right = ui.max_rect().right();
                            sections(
                                ui,
                                "test",
                                "View",
                                &mut index,
                                &[
                                    "Compounds",
                                    "Series study",
                                    "Project & history",
                                    "Measurements",
                                    "Assay results",
                                    "Studies",
                                ],
                            );
                            assert!(ui.min_rect().right() <= right + 1.);
                            assert_eq!(index, 1);
                        });
                    },
                );
            }
        }
    }
}
