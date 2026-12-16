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
        match mode { Mode::System => 0, Mode::Light => 1, Mode::Dark => 2 }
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
        Self { mode, focused: false }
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
        if setting().and_then(|p| {
            fs::create_dir_all(p.parent()?).ok()?;
            fs::write(p, value).ok()
        }).is_none() {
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
    if dark { Color32::from_gray(33) } else { Color32::WHITE }
}

/// Pin the shading to the inspector frame so the gradient stays still when scrolling.
pub fn inspector_background(ui: &egui::Ui) {
    let rect = ui.max_rect().expand(16.);
    if !rect.is_positive() || !rect.is_finite() {
        return;
    }
    let shades = if ui.visuals().dark_mode {
        [(44, 39), (34, 32), (25, 25)]
    } else {
        [(255, 252), (248, 246), (240, 240)]
    };
    let mut mesh = egui::Mesh::default();
    for (i, (left, right)) in shades.into_iter().enumerate() {
        let y = rect.top() + rect.height() * [0., 0.54, 1.][i];
        mesh.colored_vertex(egui::pos2(rect.left(), y), Color32::from_gray(left));
        mesh.colored_vertex(egui::pos2(rect.right(), y), Color32::from_gray(right));
        if i > 0 {
            let k = (2 * i - 2) as u32;
            mesh.add_triangle(k, k + 1, k + 2);
            mesh.add_triangle(k + 2, k + 1, k + 3);
        }
    }
    ui.painter().add(egui::Shape::mesh(mesh));
}

pub fn muted(dark: bool) -> Color32 {
    if dark { Color32::from_gray(187) } else { Color32::from_gray(85) }
}

pub fn error(dark: bool) -> Color32 {
    if dark { Color32::from_rgb(255, 148, 141) } else { Color32::from_rgb(170, 42, 32) }
}
