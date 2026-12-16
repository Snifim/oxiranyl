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
    let assay = matches!(id, "panel" | "host" | "metrics");
    let mut widths: Vec<_> = headers.iter().map(|h| width(h, &normal)).collect();
    let mut tails = vec![0.0_f32; widths.len()];
    let mut heads = tails.clone();
    let split = |s: &str| {
        if id == "properties" {
            s.len()
        } else {
            s.find(['.', ' ', '%']).unwrap_or(s.len())
        }
    };
    for row in rows {
        widths[0] = widths[0].max(width(&row[0], &normal));
        for (i, s) in row.iter().enumerate().skip(1) {
            let (left, right) = s.split_at(split(s));
            heads[i] = heads[i].max(width(left, &number));
            tails[i] = tails[i].max(width(right, &number));
            widths[i] = widths[i].max(heads[i] + tails[i]);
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
                } else if assay {
                    (x + widths[i] * 0.5, Align2::CENTER_CENTER)
                } else {
                    (x + widths[i] - 9., Align2::RIGHT_CENTER)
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
                .max_height(if selected.is_some() { 204. } else { 374. })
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
                            ui.painter().rect_filled(rect, crate::appearance::CONTROL_RADIUS, color);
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
                            let head = ui
                                .painter()
                                .layout_no_wrap(s[..split(s)].into(), font.clone(), ink)
                                .size()
                                .x;
                            let ax = if i == 0 {
                                x + 9.
                            } else if assay {
                                if s == "—" {
                                    x + (widths[i] - head) * 0.5
                                } else {
                                    x + widths[i] * 0.5 + (heads[i] - tails[i]) * 0.5 - head
                                }
                            } else {
                                x + widths[i] - 9. - tails[i] - head
                            };
                            ui.painter().text(
                                egui::pos2(ax, rect.center().y),
                                Align2::LEFT_CENTER,
                                s,
                                font,
                                ink,
                            );
                            x += widths[i];
                        }
                    }
                });
        });
}
