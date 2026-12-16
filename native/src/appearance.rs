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

pub fn side_frame(canvas: Color32) -> egui::Frame {
    egui::Frame::new()
        .fill(canvas)
        .inner_margin(egui::Margin::symmetric(20, 28))
}

/// Shade the rounded outline itself so scrolling leaves the gradient in place.
fn panel_mesh(rect: egui::Rect, dark: bool, scale: f32) -> egui::Mesh {
    let mut mesh = egui::Mesh::default();
    let shape = egui::epaint::RectShape::filled(rect, PANEL_RADIUS, Color32::WHITE);
    egui::epaint::Tessellator::new(scale, Default::default(), [1, 1], vec![])
        .tessellate_rect(&shape, &mut mesh);
    let (top, tilt, bottom) = if dark {
        (44., 5., 25.)
    } else {
        (255., 3., 240.)
    };
    for v in &mut mesh.vertices {
        let x = egui::remap_clamp(v.pos.x, rect.x_range(), 0.0..=1.0);
        let y = egui::remap_clamp(v.pos.y, rect.y_range(), 0.0..=1.0);
        let gray = egui::lerp((top - tilt * x)..=bottom, y).round() as u8;
        // Keep the antialiasing coverage from the rounded contour.
        v.color = Color32::from_rgba_unmultiplied(gray, gray, gray, v.color.a());
    }
    mesh
}

pub fn inspector_background(ui: &egui::Ui) {
    let rect = ui.max_rect().expand(12.);
    if rect.is_positive() && rect.is_finite() {
        let mesh = panel_mesh(rect, ui.visuals().dark_mode, ui.ctx().pixels_per_point());
        ui.painter().add(egui::Shape::mesh(mesh));
    }
}

#[test]
fn side_panels_keep_rounded_corners_and_gradient() {
    let rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(183., 520.));
    for dark in [false, true] {
        for scale in [1., 2.] {
            let mesh = panel_mesh(rect, dark, scale);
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
