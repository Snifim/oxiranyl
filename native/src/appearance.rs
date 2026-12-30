// One small setting shared with the Structure Library. No project file paths.
mod design;
mod section;
pub(crate) use section::{sections, views, Pane};
pub mod icons;
pub use design::*;
use eframe::egui::{self, Color32, ThemePreference as Mode};
use std::{fs, path::PathBuf};

pub(crate) fn setting() -> Option<PathBuf> {
    let home = if cfg!(target_os = "macos") {
        PathBuf::from(std::env::var_os("HOME")?).join("Library/Application Support")
    } else {
        PathBuf::from(std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE"))?)
            .join(".local/share")
    };
    Some(home.join("Oxiranyl/Structure Library/appearance.txt"))
}

fn read() -> Mode {
    let value = setting().and_then(|p| fs::read_to_string(p).ok());
    match value.as_deref().map(str::trim) {
        Some("dark") => Mode::Dark,
        Some("light") => Mode::Light,
        _ => Mode::System,
    }
}

#[cfg(target_os = "macos")]
mod cocoa {
    use super::{egui, Mode};
    use std::sync::{Mutex, OnceLock};

    static CONTEXT: OnceLock<egui::Context> = OnceLock::new();
    static COMMANDS: Mutex<Vec<u8>> = Mutex::new(Vec::new());

    extern "C" {
        fn ox_install_commands(send: extern "C" fn(u8), mode: u8);
        fn ox_set_appearance(mode: u8);
    }
    fn index(mode: Mode) -> u8 {
        match mode {
            Mode::System => 0,
            Mode::Light => 1,
            Mode::Dark => 2,
        }
    }
    extern "C" fn enqueue(command: u8) {
        if let Ok(mut queue) = COMMANDS.lock() {
            queue.push(command);
        }
        if let Some(ctx) = CONTEXT.get() {
            ctx.request_repaint();
        }
    }
    pub fn install(ctx: &egui::Context, mode: Mode) {
        // App::new runs on the AppKit main thread. The callback is static and
        // queues actions until the next frame, outside AppKit menu tracking.
        let _ = CONTEXT.set(ctx.clone());
        unsafe { ox_install_commands(enqueue, index(mode)) }
    }
    pub fn apply(mode: Mode) {
        // Only called on the main thread by the focus handler.
        unsafe { ox_set_appearance(index(mode)) }
    }
    pub fn pending() -> Vec<u8> {
        std::mem::take(&mut *COMMANDS.lock().unwrap())
    }
}

#[cfg(target_os = "macos")]
pub use cocoa::pending;

pub struct Appearance {
    mode: Mode,
    focused: bool,
}

impl Appearance {
    pub fn new(ctx: &egui::Context) -> Self {
        let mode = read();
        ctx.set_theme(mode);
        #[cfg(target_os = "macos")]
        cocoa::install(ctx, mode);
        Self {
            mode,
            focused: false,
        }
    }

    pub fn sync(&mut self, ctx: &egui::Context) {
        let focused = ctx.input(|i| i.focused);
        if focused && !self.focused {
            let mode = read();
            if self.mode != mode {
                self.mode = mode;
                ctx.set_theme(mode);
                #[cfg(target_os = "macos")]
                cocoa::apply(mode);
            }
        }
        self.focused = focused;
    }

    pub fn choose(&mut self, ctx: &egui::Context, index: u8, status: &mut String) {
        let (mode, value) = match index {
            1 => (Mode::Light, "light"),
            2 => (Mode::Dark, "dark"),
            _ => (Mode::System, "system"),
        };
        self.mode = mode;
        ctx.set_theme(mode);
        #[cfg(target_os = "macos")]
        cocoa::apply(mode);
        if setting()
            .and_then(|p| {
                fs::create_dir_all(p.parent()?).ok()?;
                fs::write(p, value).ok()
            })
            .is_none()
        {
            *status = "Theme changed for this session only. Could not save preference.".into();
        }
    }

    pub fn menu(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.menu_button("Theme", |ui| {
            for (mode, label, index) in [
                (Mode::System, "Follow system", 0),
                (Mode::Light, "Light", 1),
                (Mode::Dark, "Dark", 2),
            ] {
                if ui.selectable_label(self.mode == mode, label).clicked() {
                    self.choose(ui.ctx(), index, status);
                    ui.close_menu();
                }
            }
        });
    }
}

static ACCESS: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(0);
#[cfg(target_os = "macos")]
pub fn accessibility(flags: u8) {
    ACCESS.store(flags, std::sync::atomic::Ordering::Relaxed);
}
pub fn high_contrast() -> bool {
    ACCESS.load(std::sync::atomic::Ordering::Relaxed) & 8 != 0
}
// Platform chrome stays opaque independently of scientific layer controls.
pub fn chrome(base: Color32) -> Color32 {
    base.to_opaque()
}
pub fn selection(ui: &egui::Ui) -> Color32 {
    colors(ui).selected
}
#[test]
fn chrome_is_opaque_in_both_appearances() {
    for dark in [true, false] {
        let base = palette(dark).raised;
        assert_eq!(chrome(base), base);
        assert_eq!(chrome(base.gamma_multiply(0.7)).a(), 255);
    }
}
pub const PANEL_RADIUS: u8 = 12;
pub const CONTROL_RADIUS: u8 = 7;
pub fn rounded_controls(visuals: &mut egui::Visuals) {
    visuals.window_corner_radius = egui::CornerRadius::same(PANEL_RADIUS);
    visuals.menu_corner_radius = egui::CornerRadius::same(12);
    let widgets = &mut visuals.widgets;
    for state in [
        &mut widgets.noninteractive,
        &mut widgets.inactive,
        &mut widgets.hovered,
        &mut widgets.active,
        &mut widgets.open,
    ] {
        state.corner_radius = egui::CornerRadius::same(CONTROL_RADIUS);
    }
}

pub fn scrollbars(style: &mut egui::Style) {
    let scroll = &mut style.spacing.scroll;
    scroll.floating = true;
    scroll.floating_width = 8.;
    scroll.bar_width = 11.;
    scroll.bar_outer_margin = 0.;
    scroll.floating_allocated_width = scroll.bar_width + 2.;
    scroll.handle_min_length = 34.;
    scroll.foreground_color = true;
    scroll.dormant_handle_opacity = 0.;
    scroll.active_handle_opacity = 0.42;
    scroll.interact_handle_opacity = 0.64;
    scroll.dormant_background_opacity = 0.;
    scroll.active_background_opacity = 0.;
    scroll.interact_background_opacity = 0.06;
}

// Opaque grays keep the contrast predictable on linear and sRGB render targets.
fn rule_color(dark: bool, contrast: u8) -> Color32 {
    if high_contrast() || contrast <= 13 {
        palette(dark).rule
    } else {
        Color32::from_gray(if dark { 23 + contrast } else { 247 - contrast })
    }
}

/// Use the existing gap so the last destination doesn't move offscreen.
pub fn group_gap(ui: &mut egui::Ui, height: f32) {
    let y = ui.cursor().top() + (height - ui.spacing().item_spacing.y) * 0.5;
    let pixel = 1. / ui.ctx().pixels_per_point();
    let y = (y / pixel).round() * pixel;
    let rect =
        egui::Rect::from_x_y_ranges(ui.available_rect_before_wrap().x_range(), y..=y + pixel);
    let gray = rule_color(
        ui.visuals().dark_mode,
        if high_contrast() { 69 } else { 13 },
    );
    ui.painter().rect_filled(rect, 0., gray);
    ui.add_space(height);
}

const SIDE_MARGIN: egui::Margin = egui::Margin::symmetric(12, 12);

pub fn side_frame(canvas: Color32) -> egui::Frame {
    egui::Frame::new().fill(canvas).inner_margin(SIDE_MARGIN)
}

pub fn sidebar_rule(ui: &egui::Ui) {
    let panel = ui.max_rect() + SIDE_MARGIN;
    let pixel = 1. / ui.ctx().pixels_per_point();
    let edge = panel.with_min_x(panel.right() - pixel);
    ui.painter().rect_filled(
        edge,
        0.,
        rule_color(ui.visuals().dark_mode, if high_contrast() { 74 } else { 9 }),
    );
}

/// SidePanel uses the foreground text stroke on hover and drag. Keep the
/// generous grab area but paint only a faint, one-device-pixel cue.
pub fn resize_inspector(ui: &mut egui::Ui, width: &mut f32, limit: f32) {
    let panel = ui.max_rect() + SIDE_MARGIN;
    let hit = panel.with_max_x(panel.left()).expand2(egui::vec2(6., 0.));
    let clip = ui.clip_rect();
    ui.set_clip_rect(hit);
    let response = ui
        .interact(hit, ui.id().with("resize inspector"), egui::Sense::drag())
        .on_hover_and_drag_cursor(egui::CursorIcon::ResizeHorizontal);
    if response.dragged() {
        *width = (panel.width() - response.drag_delta().x).clamp(270., limit);
        ui.ctx().request_repaint();
    }
    if response.hovered() || response.dragged() {
        let pixel = 1. / ui.ctx().pixels_per_point();
        let x = (panel.left() / pixel).round() * pixel;
        let edge = egui::Rect::from_x_y_ranges(x..=x + pixel, panel.y_range());
        let contrast = if response.dragged() { 40 } else { 23 };
        ui.painter()
            .rect_filled(edge, 0., rule_color(ui.visuals().dark_mode, contrast));
    }
    ui.set_clip_rect(clip);
}

#[test]
fn inspector_grab_area_works_on_both_sides_of_the_hairline() {
    use egui::{pos2, Event, PointerButton, RawInput};
    for offset in [-4., 4.] {
        let ctx = egui::Context::default();
        let mut width = 350.;
        let mut frame = |x: f32, button: Option<bool>| {
            let pos = pos2(x, 220.);
            let mut input = RawInput {
                screen_rect: Some(egui::Rect::from_min_max(pos2(0., 0.), pos2(1200., 700.))),
                ..Default::default()
            };
            input.events.push(Event::PointerMoved(pos));
            if let Some(pressed) = button {
                input.events.push(Event::PointerButton {
                    pos,
                    button: PointerButton::Primary,
                    pressed,
                    modifiers: Default::default(),
                });
            }
            let _ = ctx.run(input, |ctx| {
                egui::SidePanel::right("inspector")
                    .exact_width(width)
                    .resizable(false)
                    .frame(side_frame(Color32::BLACK))
                    .show(ctx, |ui| resize_inspector(ui, &mut width, 500.));
                egui::CentralPanel::default().show(ctx, |_| {});
            });
            width
        };
        let x = 850. + offset;
        frame(x, None);
        frame(x, Some(true));
        assert_eq!(frame(x - 30., None), 380.);
        assert_eq!(frame(x - 30., Some(false)), 380.);
        assert_eq!(frame(x, None), 380.);
    }
}

#[test]
fn scrollbars_fade_and_keep_room_for_the_grip() {
    for visuals in [egui::Visuals::light(), egui::Visuals::dark()] {
        let mut style = egui::Style {
            visuals,
            ..Default::default()
        };
        scrollbars(&mut style);
        let bar = style.spacing.scroll;
        assert!(bar.floating && bar.floating_width >= 8.);
        assert!(bar.floating_width < bar.bar_width && bar.bar_width <= bar.allocated_width());
        assert_eq!(bar.dormant_handle_opacity, 0.);
        assert!(
            bar.active_handle_opacity > 0.
                && bar.active_handle_opacity < bar.interact_handle_opacity
        );
        assert!(bar.handle_min_length >= 3. * bar.bar_width);
    }
}

pub fn inspector_background(ui: &egui::Ui) {
    let r = ui.max_rect() + SIDE_MARGIN;
    let p = colors(ui);
    ui.painter().rect_filled(r, 0, p.inspector);
    ui.painter().vline(
        r.left(),
        r.y_range(),
        (1. / ui.ctx().pixels_per_point(), p.rule),
    );
}
pub fn muted(dark: bool) -> Color32 {
    palette(dark).secondary
}
pub fn error(dark: bool) -> Color32 {
    palette(dark).error
}
#[test]
fn panels_are_opaque_in_both_modes() {
    for dark in [false, true] {
        let p = palette(dark);
        for color in [p.viewport, p.sidebar, p.inspector, p.raised] {
            assert_eq!(color.a(), 255);
            assert_ne!(color, p.canvas)
        }
    }
}
/// Give both sides of every picker room even inside a tightly spaced toolbar.
pub fn dropdown(
    ui: &mut egui::Ui,
    id: &'static str,
    width: f32,
    selected: impl Into<egui::WidgetText>,
    choices: impl FnOnce(&mut egui::Ui),
) -> egui::Response {
    ui.scope(|ui| {
        let width = width.min(ui.available_width()).max(64.);
        ui.spacing_mut().button_padding = egui::vec2(8., 4.);
        ui.spacing_mut().icon_spacing = 7.;
        egui::ComboBox::from_id_salt(id)
            .width(width)
            .height((ui.ctx().screen_rect().height()*0.65).clamp(128.,380.))
            .truncate()
            .selected_text(selected)
            .show_ui(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 3.;
                choices(ui);
            })
            .response
    })
    .inner
}
/// Common text field geometry for data entry and molecule text.
pub fn entry(
    ui: &mut egui::Ui,
    width: f32,
    edit: egui::TextEdit<'_>,
    hint: &str,
    multiline: bool,
) -> egui::Response {
    ui.scope(|ui| {
        let dark = ui.visuals().dark_mode;
        let fill = palette(dark).field;
        let edge = palette(dark).rule;
        let widgets = &mut ui.visuals_mut().widgets;
        for v in [
            &mut widgets.inactive,
            &mut widgets.hovered,
            &mut widgets.active,
        ] {
            v.corner_radius = egui::CornerRadius::same(if multiline { 10 } else { CONTROL_RADIUS });
            v.bg_stroke = egui::Stroke::new(1_f32, edge);
        }
        // Set the actual hint glyph color even when a parent overrides text color.
        widgets.active.bg_stroke = egui::Stroke::new(1.5_f32, palette(dark).ink);
        let gray = muted(dark);
        let field = edit
            .hint_text(egui::RichText::new(hint).color(gray))
            .background_color(fill)
            .margin(egui::Margin::symmetric(8, if multiline { 8 } else { 4 }))
            .desired_width((width - 16.).max(18.));
        if multiline {
            ui.add(field.desired_rows(3))
        } else {
            ui.add_sized([width, 28.], field.vertical_align(egui::Align::Center))
        }
    })
    .inner
}

pub fn resize_navigation(ui: &mut egui::Ui, width: &mut f32) {
    let panel = ui.max_rect() + SIDE_MARGIN;
    let hit = panel.with_min_x(panel.right()).expand2(egui::vec2(5., 0.));
    let clip = ui.clip_rect();
    ui.set_clip_rect(hit);
    let r = ui
        .interact(
            hit,
            ui.id().with("resize-nav"),
            egui::Sense::click_and_drag(),
        )
        .on_hover_and_drag_cursor(egui::CursorIcon::ResizeHorizontal);
    if r.dragged() {
        *width = (panel.width() + r.drag_delta().x).clamp(210., 304.);
        ui.ctx().request_repaint();
    }
    if r.double_clicked() {
        *width = crate::shell::LEFT;
    }
    if r.dragged() || r.hovered() {
        ui.painter()
            .vline(panel.right(), panel.y_range(), (1., colors(ui).secondary));
    }
    ui.set_clip_rect(clip);
}
