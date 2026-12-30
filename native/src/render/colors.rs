//! User-selected base colors are separate from scientific marks and opacity.
use super::{egui, CameraUniform, LayerColors};
use crate::appearance;

pub(super) fn write_uniform(dst: &mut CameraUniform, colors: LayerColors) {
    for (v, rgb) in dst[10..].iter_mut().zip(colors) {
        *v = match rgb {
            Some([r, g, b]) => [
                f32::from(r) / 255.,
                f32::from(g) / 255.,
                f32::from(b) / 255.,
                1.,
            ],
            None => [0.; 4],
        };
    }
}

fn parse(text: &str) -> Option<[u8; 3]> {
    let s = text.trim();
    let s = s.strip_prefix('#').unwrap_or(s);
    if s.len() != 6 || !s.bytes().all(|ch| ch.is_ascii_hexdigit()) {
        return None;
    }
    let n = u32::from_str_radix(s, 16).ok()?;
    Some([(n >> 16) as u8, (n >> 8) as u8, n as u8])
}

fn hex([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02X}{g:02X}{b:02X}")
}

// Only a committed color belongs to the saved display. Drafts belong to the
// current widget and are discarded when its source color or preset changes.
#[derive(Clone)]
struct Draft {
    source: (Option<[u8; 3]>, u8),
    value: String,
}

pub(super) fn editor(
    ui: &mut egui::Ui,
    label: &str,
    names: &[&str],
    preset: Option<&mut u8>,
    custom: &mut Option<[u8; 3]>,
    layer: usize,
) {
    let mut tone = preset.as_deref().copied().unwrap_or(0);
    if tone as usize >= names.len() {
        tone = 0;
    }
    let id = ui.make_persistent_id("hex-draft");
    let mut draft = ui
        .data_mut(|d| d.get_temp::<Draft>(id))
        .filter(|d| d.source == (*custom, tone));
    // Starting colors for the picker only. Presets can vary across segments.
    let mut rgb = custom.unwrap_or(
        [
            [201, 214, 232],
            [161, 148, 222],
            [145, 154, 169],
            [255, 150, 24],
        ][layer],
    );
    let mut edit = false;
    let mut reset = false;
    let width = ui.available_width();
    let narrow = width < 286.;
    if narrow {
        ui.label(label);
    }
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 6.;
        let mut picked = egui::Color32::from_rgb(rgb[0],rgb[1],rgb[2]);
        if custom.is_some() {
            let (rect, _) = ui.allocate_exact_size(egui::vec2(14.,14.), egui::Sense::hover());
            ui.painter().rect_filled(rect, 3., picked);
            ui.painter().rect_stroke(rect, 3., egui::Stroke::new(1f32, ui.visuals().text_color()),
                egui::StrokeKind::Inside);
        }
        ui.menu_button("Pick", |ui| {
            ui.set_min_width(230.);
            ui.strong(label);
            if egui::color_picker::color_picker_color32(ui, &mut picked, egui::color_picker::Alpha::Opaque) {
                rgb = [picked.r(), picked.g(), picked.b()];
                *custom = Some(rgb);
                draft = None;
            }
            if ui.button("Done").clicked() { ui.close_menu(); }
        }).response.on_hover_text(format!("Choose a custom color for {}",label.to_lowercase()));
        let value = custom
            .map(hex)
            .unwrap_or_else(|| names[tone as usize].to_owned());
        let title = if narrow {
            value
        } else {
            format!("{label} · {value}")
        };
        let width = (width - if custom.is_some() { 138. } else { 118. }).max(92.);
        appearance::dropdown(ui, "color-preset", width, title, |ui| {
            if (custom.is_some() || tone != 0) && ui.button("Reset this layer").clicked() {
                tone = 0;
                reset = true;
                ui.memory_mut(|m| m.close_popup());
            }
            for (i, &name) in names.iter().enumerate() {
                if ui
                    .selectable_label(custom.is_none() && tone as usize == i, name)
                    .clicked()
                {
                    tone = i as u8;
                    reset = true;
                    ui.memory_mut(|m| m.close_popup());
                }
            }
        });
        edit = ui
            .add(egui::Button::new("Hex").selected(draft.is_some()))
            .on_hover_text("Enter an RGB color code")
            .clicked();
    });
    if reset {
        *custom = None;
        draft = None;
    }
    if let Some(p) = preset {
        *p = tone;
    }
    if edit {
        draft = if draft.is_some() {
            None
        } else {
            Some(Draft {
                source: (*custom, tone),
                value: custom.map(hex).unwrap_or_default(),
            })
        };
    }
    if let Some(d) = draft.as_mut() {
        let mut close = false;
        ui.horizontal_wrapped(|ui| {
            let r = appearance::entry(
                ui,
                100.,
                egui::TextEdit::singleline(&mut d.value)
                    .id(id.with("input"))
                    .char_limit(64),
                "#RRGGBB",
                false,
            );
            if edit {
                r.request_focus();
            }
            let color = parse(&d.value);
            let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            if ui
                .add_enabled(color.is_some(), egui::Button::new("Apply"))
                .clicked()
                || enter
            {
                if let Some(value) = color {
                    *custom = Some(value);
                    close = true;
                }
            }
            if ui.button("Cancel").clicked()
                || (r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Escape)))
            {
                close = true;
            }
            if !d.value.is_empty() && color.is_none() {
                ui.colored_label(
                    ui.visuals().error_fg_color,
                    "Use six hex digits, e.g. #398A82.",
                );
            }
        });
        if close {
            draft = None;
        }
    }
    ui.data_mut(|d| match draft {
        Some(draft) => d.insert_temp(id, draft),
        None => d.remove::<Draft>(id),
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::render::Camera;
    #[test]
    fn editor_rejects_malformed_paste_and_only_commits_valid_changes() {
        use crate::ui_test::Panel;
        let mut panel = Panel::new(310.);
        let rgb = std::cell::Cell::new(None);
        let mut draw = |ui: &mut egui::Ui| {
            let mut v = rgb.get();
            editor(ui, "Ligand carbon", &["Original"], None, &mut v, 3);
            rgb.set(v);
        };
        panel.click("Hex", &mut draw);
        panel.paste("#gg3388", &mut draw);
        panel.click("Apply", &mut draw);
        assert_eq!(rgb.get(), None);
        panel.click("Cancel", &mut draw);
        panel.click("Hex", &mut draw);
        panel.paste("#0033aa", &mut draw);
        panel.key(egui::Key::Enter, &mut draw);
        assert_eq!(rgb.get(), Some([0, 51, 170]));
        panel.click("Hex", &mut draw);
        panel.key(egui::Key::Escape, &mut draw);
        assert_eq!(rgb.get(), Some([0, 51, 170]));
        assert!(!panel.labels.iter().any(|(s, _, _)| s == "Apply"));
    }

    #[test]
    fn strict_hex_preserves_every_channel() {
        for rgb in [[0, 0, 0], [255; 3], [0, 255, 127], [238, 64, 127]] {
            assert_eq!(parse(&hex(rgb)), Some(rgb));
        }
        assert_eq!(parse(" 01abCd "), Some([1, 171, 205]));
        for text in [
            "#fff",
            "0xffcc",
            "１２３４５６",
            "##000000",
            "123456ff",
            "#zzff21",
            "+0ff12",
            "😅ab",
        ] {
            assert_eq!(parse(text), None);
        }
    }
    #[test]
    fn color_slots_are_independent_and_restore_with_old_cameras() {
        let mut camera = Camera::default();
        let mut old = serde_json::to_value(&camera).unwrap();
        old.as_object_mut().unwrap().remove("custom_colors");
        assert_eq!(
            serde_json::from_value::<Camera>(old.clone()).unwrap(),
            camera
        );
        old["custom_colors"] = serde_json::json!([[0, 0, 256], null, null, null]);
        assert!(serde_json::from_value::<Camera>(old).is_err());
        let colors = [Some([0; 3]), Some([255; 3]), None, Some([255, 0, 0])];
        camera.custom_colors = colors;
        camera.surface = 0.;
        camera.reset_view();
        assert_eq!(camera.custom_colors, colors);
        assert_eq!(camera.surface, 0.);
        let copy: Camera = serde_json::from_slice(&serde_json::to_vec(&camera).unwrap()).unwrap();
        assert_eq!(copy, camera);
        let mut u = [[2.; 4]; 14];
        write_uniform(&mut u, colors);
        assert_eq!(std::mem::size_of::<CameraUniform>(), 224);
        assert_eq!(u[..10], [[2.; 4]; 10]);
        assert_eq!(
            u[10..],
            [[0., 0., 0., 1.], [1.; 4], [0.; 4], [1., 0., 0., 1.]]
        );
    }
}
