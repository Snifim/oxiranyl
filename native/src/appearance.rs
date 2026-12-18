// One small setting shared with the Structure Library. No project file paths.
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

    #[cfg(not(target_os = "macos"))]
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
fn use_material(mac: bool, flags: u8) -> bool {
    mac && flags & 12 == 0
}
pub fn translucent() -> bool {
    use_material(
        cfg!(target_os = "macos"),
        ACCESS.load(std::sync::atomic::Ordering::Relaxed),
    )
}
// The alpha channel is confined to window chrome. Plots and model surfaces
// are always drawn against an opaque background.
pub fn chrome(base: Color32) -> Color32 {
    if translucent() {
        Color32::from_rgba_unmultiplied(base.r(), base.g(), base.b(), 244)
    } else {
        base
    }
}
pub fn selection(ui: &egui::Ui) -> Color32 {
    if high_contrast() {
        return if ui.visuals().dark_mode {
            Color32::from_gray(96)
        } else {
            Color32::from_gray(187)
        };
    }
    Color32::from_gray(if ui.visuals().dark_mode { 52 } else { 222 })
}
#[test]
fn system_accessibility_disables_transparency() {
    assert!(!use_material(false, 0));
    assert!(use_material(true, 0));
    for mask in [4, 8, 12, 15] {
        assert!(!use_material(true, mask));
    }
}

pub fn surface(dark: bool) -> Color32 {
    if dark {
        Color32::from_gray(33)
    } else {
        Color32::WHITE
    }
}

pub const PANEL_RADIUS: u8 = 16;
pub const CONTROL_RADIUS: u8 = 8;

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
    Color32::from_gray(if dark { 23 + contrast } else { 247 - contrast })
}

/// Use the existing gap so the last destination doesn't move offscreen.
pub fn group_gap(ui: &mut egui::Ui, height: f32) {
    let y = ui.cursor().top() + (height - ui.spacing().item_spacing.y) * 0.5;
    let pixel = 1. / ui.ctx().pixels_per_point();
    let y = (y / pixel).round() * pixel;
    let rect =
        egui::Rect::from_x_y_ranges(ui.available_rect_before_wrap().x_range(), y..=y + pixel);
    let gray = rule_color(ui.visuals().dark_mode, if high_contrast(){69}else{13});
    ui.painter().rect_filled(rect, 0., gray);
    ui.add_space(height);
}

const SIDE_MARGIN: egui::Margin = egui::Margin::symmetric(20, 28);

pub fn side_frame(canvas: Color32) -> egui::Frame {
    egui::Frame::new().fill(canvas).inner_margin(SIDE_MARGIN)
}

pub fn sidebar_rule(ui: &egui::Ui) {
    let panel = ui.max_rect() + SIDE_MARGIN;
    let pixel = 1. / ui.ctx().pixels_per_point();
    let edge = panel.with_min_x(panel.right() - pixel);
    ui.painter()
        .rect_filled(edge, 0., rule_color(ui.visuals().dark_mode, if high_contrast(){74}else{9}));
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

pub const DARK_PANEL: Color32 = Color32::from_gray(24);

/// Light mode shades the rounded outline so scrolling leaves its gradient in place.
fn light_panel_mesh(rect: egui::Rect, scale: f32) -> egui::Mesh {
    let mut mesh = egui::Mesh::default();
    let shape = egui::epaint::RectShape::filled(rect, PANEL_RADIUS, Color32::WHITE);
    egui::epaint::Tessellator::new(scale, Default::default(), [1, 1], vec![])
        .tessellate_rect(&shape, &mut mesh);
    let (top, tilt, bottom) = (255., 3., 240.);
    for v in &mut mesh.vertices {
        let x = egui::remap_clamp(v.pos.x, rect.x_range(), 0.0..=1.0);
        let y = egui::remap_clamp(v.pos.y, rect.y_range(), 0.0..=1.0);
        let gray = egui::lerp((top - tilt * x)..=bottom, y).round() as u8;
        // Keep the antialiasing coverage from the rounded contour.
        v.color = Color32::from_rgba_unmultiplied(gray, gray, gray, v.color.a());
    }
    mesh
}

fn panel_shape(rect: egui::Rect, dark: bool, scale: f32) -> egui::Shape {
    if dark {
        egui::Shape::rect_filled(rect, PANEL_RADIUS, DARK_PANEL)
    } else {
        egui::Shape::mesh(light_panel_mesh(rect, scale))
    }
}

pub fn inspector_background(ui: &egui::Ui) {
    let rect = ui.max_rect().expand(12.);
    if rect.is_positive() && rect.is_finite() {
        if high_contrast(){
            ui.painter().rect_filled(rect,PANEL_RADIUS,surface(ui.visuals().dark_mode));
            ui.painter().rect_stroke(rect,PANEL_RADIUS,egui::Stroke::new(1_f32,muted(ui.visuals().dark_mode)),egui::StrokeKind::Inside);
            return;
        }
        ui.painter().add(panel_shape(
            rect,
            ui.visuals().dark_mode,
            ui.ctx().pixels_per_point(),
        ));
    }
}

#[test]
fn side_panels_keep_rounded_corners_with_flat_dark_and_shaded_light_fill() {
    let rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(183., 520.));
    for dark in [false, true] {
        for scale in [1., 2.] {
            let shape = panel_shape(rect, dark, scale);
            if dark {
                let egui::Shape::Rect(panel) = shape else {
                    panic!("Expected a solid dark panel")
                };
                assert_eq!(panel.fill, Color32::from_gray(24));
                assert_eq!(panel.corner_radius, egui::CornerRadius::same(PANEL_RADIUS));
                continue;
            }
            let egui::Shape::Mesh(mesh) = shape else {
                panic!("Expected the light gradient")
            };
            let solid: Vec<_> = mesh
                .vertices
                .iter()
                .filter(|v| v.color.a() == 255)
                .collect();
            assert!(!solid.is_empty());
            for corner in [
                rect.left_top(),
                rect.right_top(),
                rect.left_bottom(),
                rect.right_bottom(),
            ] {
                assert!(solid.iter().all(|v| v.pos.distance(corner) > 5.));
            }
            let top = solid.iter().find(|v| v.pos.y < 2.).unwrap();
            let bottom = solid.iter().find(|v| v.pos.y > rect.bottom() - 2.).unwrap();
            assert!(top.color.r() > bottom.color.r());
        }
    }
}

pub fn muted(dark: bool) -> Color32 {
    if high_contrast() {return if dark {Color32::from_gray(228)}else{Color32::from_gray(40)};}
    if dark {
        Color32::from_gray(187)
    } else {
        Color32::from_gray(85)
    }
}

pub fn error(dark: bool) -> Color32 {
    if dark {
        Color32::from_rgb(255, 148, 141)
    } else {
        Color32::from_rgb(170, 42, 32)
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
        ui.spacing_mut().button_padding = egui::vec2(10., 6.);
        ui.spacing_mut().icon_spacing = 7.;
        egui::ComboBox::from_id_salt(id)
            .width(width)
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
        let fill = Color32::from_gray(if dark { 51 } else { 243 });
        let edge = Color32::from_gray(if dark { 66 } else { 221 });
        let widgets = &mut ui.visuals_mut().widgets;
        for v in [
            &mut widgets.inactive,
            &mut widgets.hovered,
            &mut widgets.active,
        ] {
            v.corner_radius = egui::CornerRadius::same(if multiline { 16 } else { 11 });
            v.bg_stroke = egui::Stroke::new(1_f32, edge);
        }
        // Set the actual hint glyph color even when a parent overrides text color.
        let gray = Color32::from_gray(if dark { 162 } else { 105 });
        let field = edit
            .hint_text(egui::RichText::new(hint).color(gray))
            .background_color(fill)
            .margin(egui::Margin::symmetric(11, if multiline { 10 } else { 5 }))
            .desired_width((width - 22.).max(18.));
        if multiline {
            ui.add(field.desired_rows(3))
        } else {
            ui.add_sized([width, 30.], field.vertical_align(egui::Align::Center))
        }
    })
    .inner
}
