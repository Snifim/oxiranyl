// Interface colors never feed object coordinates, material opacity or property scales.
use super::*;
use egui::{vec2, Stroke, TextStyle, Ui};
#[derive(Clone, Copy)]
pub struct Palette {
    pub canvas: Color32,
    pub viewport: Color32,
    pub sidebar: Color32,
    pub inspector: Color32,
    pub raised: Color32,
    pub control: Color32,
    pub hover: Color32,
    pub selected: Color32,
    pub rule: Color32,
    pub ink: Color32,
    pub secondary: Color32,
    pub accent: Color32,
    pub zebra: Color32,
    pub field: Color32,
    pub error: Color32,
}
const fn c(n: u32) -> Color32 {
    Color32::from_rgb((n >> 16) as u8, (n >> 8) as u8, n as u8)
}
pub fn palette(dark: bool) -> Palette {
    let mut p = if dark {
        Palette {
            canvas: c(0x19191b),
            viewport: c(0x141416),
            sidebar: c(0x1e1e20),
            inspector: c(0x222224),
            raised: c(0x29292c),
            control: c(0x343437),
            hover: c(0x3a3a3c),
            selected: c(0x404044),
            rule: c(0x343437),
            ink: c(0xf5f5f7),
            secondary: c(0xbabac0),
            accent: c(0x8cbcff),
            zebra: c(0x29292c),
            field: c(0x303033),
            error: c(0xff9894),
        }
    } else {
        Palette {
            canvas: c(0xf5f5f7),
            viewport: c(0xfafafb),
            sidebar: c(0xeeeef0),
            inspector: c(0xf7f7f8),
            raised: Color32::WHITE,
            control: c(0xe8e8ed),
            hover: c(0xe2e2e7),
            selected: c(0xd8d8de),
            rule: c(0xd9d9de),
            ink: c(0x1d1d1f),
            secondary: c(0x505055),
            accent: c(0x004d99),
            zebra: c(0xececf0),
            field: c(0xeaeaef),
            error: c(0xa32a23),
        }
    };
    if high_contrast() {
        p.ink = if dark { Color32::WHITE } else { Color32::BLACK };
        p.secondary = if dark { c(0xe1e1e6) } else { c(0x303033) };
        p.rule = if dark { c(0x909094) } else { c(0x757579) };
        p.selected = if dark { c(0x535357) } else { c(0xc9c9ce) };
    }
    p
}
pub fn colors(ui: &Ui) -> Palette {
    palette(ui.visuals().dark_mode)
}
pub fn install(ctx: &egui::Context, still: bool) {
    ctx.all_styles_mut(|s| {
        s.animation_time = if still { 0. } else { 0.15 };
        s.spacing.item_spacing = vec2(8., 8.);
        s.spacing.button_padding = vec2(8., 4.);
        s.spacing.interact_size.y = 28.;
        s.spacing.icon_spacing = 4.;
        s.spacing.window_margin = egui::Margin::same(12);
        s.spacing.menu_margin = egui::Margin::same(4);
        scrollbars(s);
        for (style, size) in [
            (TextStyle::Heading, 16.),
            (TextStyle::Body, 13.5),
            (TextStyle::Button, 13.),
            (TextStyle::Small, 12.),
            (TextStyle::Monospace, 13.),
        ] {
            if let Some(font) = s.text_styles.get_mut(&style) {
                font.size = size
            }
        }
        let v = &mut s.visuals;
        let p = palette(v.dark_mode);
        rounded_controls(v);
        v.panel_fill = p.canvas;
        v.extreme_bg_color = p.field;
        v.faint_bg_color = p.zebra;
        v.hyperlink_color = p.ink;
        v.text_cursor.stroke.color = p.ink;
        v.window_fill = p.raised;
        v.window_stroke = Stroke::new(1.0_f32, p.rule);
        v.window_shadow.color = Color32::from_black_alpha(if high_contrast() { 0 } else { 35 });
        v.popup_shadow.color = v.window_shadow.color;
        v.override_text_color = None;
        v.selection.bg_fill = p.selected;
        v.selection.stroke = Stroke::new(1.5_f32, p.ink);
        v.error_fg_color = p.error;
        v.warn_fg_color = if v.dark_mode {
            c(0xf5c281)
        } else {
            c(0x845106)
        };
        let w = &mut v.widgets;
        for (state, fill) in [
            (&mut w.noninteractive, p.canvas),
            (&mut w.inactive, p.control),
            (&mut w.hovered, p.hover),
            (&mut w.active, p.selected),
            (&mut w.open, p.selected),
        ] {
            state.bg_fill = fill;
            state.weak_bg_fill = fill;
            state.bg_stroke = if high_contrast() {
                Stroke::new(1.0_f32, p.rule)
            } else {
                Stroke::NONE
            };
            state.fg_stroke = Stroke::new(1.5_f32, p.ink);
            state.expansion = 0.;
        }
        w.noninteractive.bg_stroke = Stroke::new(1.0_f32, p.rule);
        w.noninteractive.bg_fill = p.raised;
        w.active.bg_stroke = Stroke::new(1.0_f32, p.ink);
    });
}
pub fn tool_strip(ui: &Ui) -> egui::Frame {
    let p = colors(ui);
    egui::Frame::new()
        .fill(p.raised)
        .inner_margin(4)
        .corner_radius(10)
        .stroke(if high_contrast() {
            Stroke::new(1.0_f32, p.rule)
        } else {
            Stroke::NONE
        })
        .shadow(egui::epaint::Shadow {
            offset: [0, 1],
            blur: 6,
            spread: 0,
            color: Color32::from_black_alpha(if high_contrast() { 0 } else { 20 }),
        })
}
#[test]
fn normal_text_and_annotations_have_contrast() {
    fn lum(c: Color32) -> f32 {
        let [r, g, b, _] = egui::Rgba::from(c).to_array();
        0.2126 * r + 0.7152 * g + 0.0722 * b
    }
    for dark in [false, true] {
        let p = palette(dark);
        for bg in [
            p.canvas,
            p.viewport,
            p.raised,
            p.sidebar,
            p.inspector,
            p.field,
            p.control, p.hover, p.zebra, p.selected,
        ] {
            for ink in [p.ink, p.secondary, p.accent, p.error] {
                let (a, b) = (lum(ink), lum(bg));
                assert!(
                    (a.max(b) + 0.05) / (a.min(b) + 0.05) >= 4.5,
                    "{ink:?} on {bg:?}"
                );
            }
        }
    }
}
