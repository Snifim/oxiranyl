//! One compact section picker when a row of tabs would wrap or clip.
use super::*;
use egui::{FontId, RichText, Ui};

pub(crate) fn sections(
    ui: &mut Ui,
    id: &'static str,
    name: &str,
    index: &mut usize,
    names: &[&str],
) -> bool {
    let before = *index;
    let p = colors(ui);
    let width = ui.available_width();
    let spacing = 3.;
    let required = names
        .iter()
        .map(|s| {
            ui.painter()
                .layout_no_wrap((*s).into(), FontId::proportional(13.), p.ink)
                .size()
                .x
                + 24.
                + spacing
        })
        .sum::<f32>()
        + 12.;
    if required > width {
        ui.horizontal_wrapped(|ui| {
            if width > 310. {
                ui.weak(name);
            }
            dropdown(ui, id, 218., RichText::new(names[*index]).strong(), |ui| {
                if names.len() > 11 {
                    ui.spacing_mut().interact_size.y = 24.;
                    ui.spacing_mut().item_spacing.y = 2.;
                    ui.spacing_mut().button_padding.y = 3.;
                }
                for (i, label) in names.iter().enumerate() {
                    if ui.selectable_value(index, i, *label).clicked() {
                        // Keyboard activation has no outside pointer click to dismiss the popup.
                        ui.memory_mut(|memory| memory.close_popup());
                    }
                }
            });
        });
    } else {
        ui.push_id(id, |ui| {
            egui::Frame::new()
                .fill(p.sidebar)
                .corner_radius(11)
                .inner_margin(3)
                .stroke(egui::Stroke::new(1_f32, p.rule))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = spacing;
                        ui.spacing_mut().button_padding = egui::vec2(9., 4.);
                        ui.spacing_mut().interact_size.y = 26.;
                        let inactive = &mut ui.style_mut().visuals.widgets.inactive;
                        inactive.weak_bg_fill = p.sidebar;
                        inactive.bg_fill = p.sidebar;
                        inactive.bg_stroke = egui::Stroke::NONE;
                        for (i, label) in names.iter().enumerate() {
                            let selected = i == *index;
                            let text = RichText::new(*label).size(13.).color(if selected {
                                p.ink
                            } else {
                                p.secondary
                            });
                            let item_width = ui
                                .painter()
                                .layout_no_wrap((*label).into(), FontId::proportional(13.), p.ink)
                                .size()
                                .x
                                + 21.;
                            let mut b =
                                egui::Button::new(if selected { text.strong() } else { text })
                                    .min_size(egui::vec2(item_width, 26.))
                                    .corner_radius(8);
                            if selected {
                                b = b
                                    .fill(if ui.visuals().dark_mode {
                                        p.selected
                                    } else {
                                        p.raised
                                    })
                                    .stroke(egui::Stroke::new(1_f32, p.rule));
                            }
                            if ui.add(b).clicked() {
                                *index = i;
                            }
                        }
                    });
                });
        });
    }
    *index != before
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
