//! Content-sized, horizontally scrollable tables with a fixed header.
use eframe::egui::{self, Align2, FontId, Sense, Ui};

pub fn show(
    ui: &mut Ui,
    id: &str,
    headers: &[&str],
    rows: &[Vec<String>],
    mut selected: Option<&mut usize>,
) {
    let normal = FontId::proportional(13.);
    let number = FontId::monospace(13.);
    let ink = ui.visuals().text_color();
    let width = |s: &str, font: &FontId| {
        ui.painter()
            .layout_no_wrap(s.into(), font.clone(), ink)
            .size()
            .x
    };
    let mut widths: Vec<_> = headers.iter().map(|h| width(h, &normal)).collect();
    for row in rows {
        for (i, s) in row.iter().enumerate() {
            widths[i] = widths[i].max(width(s, if i == 0 { &normal } else { &number }));
        }
    }
    let extra =
        ((ui.available_width() - widths.iter().sum::<f32>() - 4.) / headers.len() as f32).max(18.);
    for w in &mut widths {
        *w += extra;
    }
    let total = widths.iter().sum::<f32>();
    if total > ui.available_width() {
        crate::small(ui, "Scroll sideways for more columns");
    }
    egui::ScrollArea::horizontal()
        .id_salt((id, "columns"))
        .auto_shrink([false, true])
        .show(ui, |ui| {
            ui.set_width(total);
            ui.spacing_mut().item_spacing.y = 0.;
            let (header, _) = ui.allocate_exact_size(egui::vec2(total, 32.), Sense::hover());
            let mut x = header.left();
            for (i, h) in headers.iter().enumerate() {
                let (ax, align) = if i == 0 {
                    (x + 9., Align2::LEFT_CENTER)
                } else {
                    (x + widths[i] * 0.5, Align2::CENTER_CENTER)
                };
                ui.painter().text(
                    egui::pos2(ax, header.center().y),
                    align,
                    h,
                    normal.clone(),
                    ui.visuals().strong_text_color(),
                );
                x += widths[i];
            }
            egui::ScrollArea::vertical()
                .id_salt((id, "rows"))
                .max_height(if selected.is_some() {
                    204.
                } else {
                    f32::INFINITY
                })
                .show(ui, |ui| {
                    for (k, row) in rows.iter().enumerate() {
                        let active = selected.as_deref() == Some(&k);
                        let sense = if selected.is_some() {
                            Sense::click()
                        } else {
                            Sense::hover()
                        };
                        let (rect, response) =
                            ui.allocate_exact_size(egui::vec2(total, 34.), sense);
                        if active || response.hovered() || k % 2 == 0 {
                            let v = ui.visuals();
                            let color = if active {
                                v.selection.bg_fill
                            } else if response.hovered() {
                                v.widgets.hovered.weak_bg_fill
                            } else {
                                v.faint_bg_color
                            };
                            ui.painter().rect_filled(
                                rect,
                                crate::appearance::CONTROL_RADIUS,
                                color,
                            );
                        }
                        if selected.is_some() {
                            response
                                .clone()
                                .on_hover_cursor(egui::CursorIcon::PointingHand);
                        }
                        if response.clicked() {
                            if let Some(current) = selected.as_deref_mut() {
                                *current = k;
                            }
                        }
                        response.on_hover_text(
                            headers
                                .iter()
                                .zip(row)
                                .map(|(h, s)| format!("{h}   {s}"))
                                .collect::<Vec<_>>()
                                .join("\n"),
                        );
                        let mut x = rect.left();
                        for (i, s) in row.iter().enumerate() {
                            let font = if i == 0 {
                                normal.clone()
                            } else {
                                number.clone()
                            };
                            let (ax, align) = if i == 0 {
                                (x + 9., Align2::LEFT_CENTER)
                            } else {
                                (x + widths[i] * 0.5, Align2::CENTER_CENTER)
                            };
                            ui.painter()
                                .text(egui::pos2(ax, rect.center().y), align, s, font, ink);
                            x += widths[i];
                        }
                    }
                });
        });
}
