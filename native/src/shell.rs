//! Window chrome. Peeking panels never participate in the viewer layout.
use super::*;
use egui::{vec2, Context, Id, Key, Rect, Sense};
use std::time::Duration;

pub const LEFT: f32 = 222.;
pub const RIGHT: f32 = 350.;
const COMPACT: f32 = 1160.;

#[derive(Default)]
pub struct Shell {
    pub(crate) history:crate::navigation::routes::History,
    pub layout: crate::analysis_panel::Layout,
    left: Edge,
    right: Edge,
    compact_pin: bool,
    pub palette: bool,
    pub query: String,
    pub row: usize,
    pub presenting: bool,
    was_full: bool,
    pub export: crate::picture::Export,
    pub workspace: render::Camera,
    pub width: f32,
    pub still: bool,
    reveal: bool,
    pub info: bool,
}
#[derive(Default)]
struct Edge {
    open: bool,
    since: Option<f64>,
    dismissed: bool,
}

impl Edge {
    fn dismiss(&mut self) {
        self.open = false;
        self.since = None;
        self.dismissed = true;
    }
    // Distance is measured in logical points from this edge, on either side.
    fn tick(&mut self, now: f64, distance: f32, width: f32, held: bool) -> bool {
        if distance > 14. {
            self.dismissed = false;
        }
        let target = if self.open {
            held || distance < width + 22.
        } else {
            distance <= 10. && !held && !self.dismissed
        };
        if self.open == target {
            self.since = None;
            return false;
        }
        if now - *self.since.get_or_insert(now) < if target { 0.16 } else { 0.32 } {
            return true;
        }
        self.open = target;
        self.since = None;
        false
    }
}

impl Shell {
    pub fn new() -> Self {
        let mut s = Self {
            width: RIGHT,
            reveal: true,
            ..Default::default()
        };
        s.reset_workspace();
        s.preferences();
        s
    }
    pub fn reset_workspace(&mut self) {
        self.workspace = render::Camera {
            rot: glam::Quat::IDENTITY,
            custom_colors: self.workspace.custom_colors,
            ..Default::default()
        };
    }
    fn preferences(&mut self) {
        #[cfg(target_os = "macos")]
        {
            extern "C" {
                fn ox_preferences() -> u8;
            }
            // AppKit flags, read by the main thread.
            let flags = unsafe { ox_preferences() };
            appearance::accessibility(flags);
            self.reveal = flags & 1 != 0;
            self.still = flags & 2 != 0;
        }
    }
    pub fn left_open(&self) -> bool {
        self.left.open
    }
    pub fn close_left(&mut self) {
        self.left.dismiss();
    }
    pub(crate) fn show_inspector(&mut self) {
        self.right = Edge {
            open: true,
            ..Default::default()
        };
    }
    pub fn right_open(&self) -> bool {
        self.right.open
    }
}

pub fn symbol(ui: &Ui, name: &str, rect: Rect, color: Color32) {
    #[cfg(target_os = "macos")]
    {
        let id = Id::new(("symbol", name));
        let handle = ui
            .ctx()
            .data(|d| d.get_temp::<egui::TextureHandle>(id))
            .or_else(|| {
                let mut a = [0u8; 48 * 48];
                let key = std::ffi::CString::new(name).ok()?;
                extern "C" {
                    fn ox_symbol(name: *const std::ffi::c_char, alpha: *mut u8);
                }
                // The main-thread bridge writes a fixed 48 by 48 alpha mask.
                unsafe { ox_symbol(key.as_ptr(), a.as_mut_ptr()) }
                if !a.iter().any(|&v| v != 0) {
                    return None;
                }
                let image = egui::ColorImage {
                    size: [48, 48],
                    pixels: a.into_iter().map(Color32::from_white_alpha).collect(),
                };
                let h = ui
                    .ctx()
                    .load_texture(name, image, egui::TextureOptions::LINEAR);
                ui.ctx().data_mut(|d| d.insert_temp(id, h.clone()));
                Some(h)
            });
        if let Some(h) = handle {
            ui.painter().image(
                h.id(),
                rect,
                Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1., 1.)),
                color,
            );
            return;
        }
    }
    appearance::icons::vector(ui, name, rect, color);
}
fn tool(ui: &mut Ui, name: &str, tip: &str) -> bool {
    let (rect, r) = ui.allocate_exact_size(vec2(32., 30.), Sense::click());
    if r.hovered() || r.has_focus() {
        ui.painter()
            .rect_filled(rect, 8, ui.visuals().widgets.hovered.weak_bg_fill);
    }
    symbol(
        ui,
        name,
        Rect::from_center_size(rect.center(), vec2(17., 17.)),
        ui.visuals().text_color(),
    );
    r.widget_info(|| egui::WidgetInfo::labeled(egui::WidgetType::Button, true, tip));
    r.on_hover_text(tip)
        .on_hover_cursor(egui::CursorIcon::PointingHand)
        .clicked()
}
fn task_shortcut(ctx: &Context, blocked: bool) -> Option<Key> {
    if blocked || ctx.memory(|m| m.any_popup_open()) { return None; }
    let typing = ctx.wants_keyboard_input();
    ctx.input_mut(|i| {
        if i.consume_key(egui::Modifiers::NONE, Key::F1) {
            Some(Key::F1)
        } else if !typing && !i.modifiers.shift && i.consume_key(egui::Modifiers::COMMAND, Key::E) {
            Some(Key::E)
        } else {
            None
        }
    })
}

#[test]
fn modals_keep_their_focus_and_shift_export_stays_distinct() {
    use egui::{Event, Modifiers, RawInput};
    for (key, modifiers) in [(Key::E, Modifiers::COMMAND), (Key::F1, Modifiers::NONE),
        (Key::E, Modifiers::COMMAND | Modifiers::SHIFT)] {
        for blocked in [true, false] {
            let raw = RawInput {
                modifiers,
                events: vec![Event::Key {key, physical_key:None, pressed:true, repeat:false, modifiers}],
                ..Default::default()
            };
            let mut pressed = None;
            let _ = Context::default().run(raw, |ctx| {
                pressed = task_shortcut(ctx, blocked);
            });
            assert_eq!(pressed, (!blocked && !modifiers.shift).then_some(key));
        }
    }
}

impl App {
    pub(crate) fn binding_page(&self) -> bool {
        self.tab == 0 && if self.system == 4 { self.study.labels } else { self.pocket.active }
    }
    pub(crate) fn inspector_page(&self) -> bool {
        matches!(self.tab, 0 | 1 | 5)
    }
    fn sidebar_visible(&self, ctx: &Context) -> bool {
        self.sidebar
            && (ctx.screen_rect().width() >= COMPACT
                || self.shell.compact_pin
                || self.shell.layout.compact)
    }
    pub fn has_model(&self) -> bool {
        self.tab == 0
            && (self.system != 4 || self.custom.is_some())
            && !(self.system == 2 && !self.heatmap && self.show_field && !self.iso)
            && !(self.system == 4 && self.study.preview.active())
    }
    pub fn command(&mut self, ctx: &Context, cmd: u8) {
        if self.shell.presenting && cmd != 10 && cmd != 11 {
            self.command(ctx, 10);
        }
        match cmd {
            7 => {
                self.shell.palette = !self.shell.palette;
                self.shell.query.clear();
                self.shell.row = 0;
            }
            8 => {
                self.sidebar = !self.sidebar_visible(ctx);
                self.shell.compact_pin = self.sidebar && ctx.screen_rect().width() < COMPACT;
                self.shell.left.dismiss();
            }
            9 if self.inspector_page() => {
                self.inspector = !self.inspector;
                self.shell.right.dismiss();
            }
            10 if self.export_preview.is_some() && !self.shell.presenting => {
                self.jobs.status = "Finish the export preview before presenting.".into();
            }
            10 if self.has_model() || self.shell.presenting => {
                if !self.shell.presenting {
                    self.shell.was_full = ctx.input(|i| i.viewport().fullscreen.unwrap_or(false));
                }
                self.shell.presenting = !self.shell.presenting;
                self.shell.info = false;
                self.studies_open = false;
                self.shell.palette = false;
                self.guide = false;
                if !self.shell.was_full {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Fullscreen(self.shell.presenting));
                }
            }
            11 if self.has_model() => self.shell.export.request(),
            10 | 11 => self.jobs.status = "Open a 3D docking view to present or export it.".into(),
            12 => {
                self.destination(navigation::SAVED.id);
                self.recovery.resume = false;
            }
            13 => {
                self.shell.preferences();
                appearance::install(ctx, self.shell.still);
            }
            14 => self.shell.info = true,
            _ => {}
        }
        ctx.request_repaint();
    }
    pub fn shortcuts(&mut self, ctx: &Context) {
        let blocked = self.shell.presenting || self.shell.palette || self.studies_open
            || self.guide || self.shell.info || self.export_preview.is_some() || dialogs::pending();
        if let Some(key) = task_shortcut(ctx, blocked) {
            match key {
                Key::F1 => self.task_help(ctx.memory(|m| m.focused())),
                Key::E => self.destination(navigation::EXPORT.id),
                _ => unreachable!(),
            }
        }
        #[cfg(not(target_os = "macos"))]
        for (i, k) in [Key::K, Key::Num1, Key::Num2, Key::P, Key::E, Key::J]
            .into_iter()
            .enumerate()
        {
            let mut m = egui::Modifiers::COMMAND;
            m.shift = matches!(k, Key::P | Key::E);
            if ctx.input_mut(|input| input.consume_key(m, k)) {
                self.command(ctx, 7 + i as u8);
            }
        }
        if !self.shell.palette
            && !ctx.memory(|m| m.any_popup_open())
            && ctx.input(|i| i.key_pressed(Key::Escape))
        {
            if self.guide {
                self.guide = false;
                self.guide_query.clear();
                return;
            }
            if self.shell.presenting {
                self.command(ctx, 10);
            }
            self.shell.left.dismiss();
            self.shell.right.dismiss();
            self.shell.info = false;
        }
        if self.shell.presenting && !self.has_model() {
            self.command(ctx, 10);
        }
        self.v.still = self.shell.still;
    }
    pub fn chrome(&mut self, ctx: &Context) {
        self.record_view();
        if !ctx.wants_keyboard_input() && !self.shell.palette && !self.shell.presenting && !self.studies_open && !self.guide && !dialogs::pending() {
            for (key,fwd) in [(Key::OpenBracket,false),(Key::CloseBracket,true)] {
                if ctx.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND,key)) {
                    self.navigate_history(fwd);
                }
            }
        }
        if ctx.screen_rect().width() >= COMPACT {
            self.shell.compact_pin = false;
        }
        let visible = self.sidebar_visible(ctx);
        let palette = appearance::palette(ctx.style().visuals.dark_mode);
        let canvas = ctx.style().visuals.panel_fill;
        let title_inset = if cfg!(target_os = "macos")
            && !ctx.input(|i| i.viewport().fullscreen.unwrap_or(false))
        {
            (92. / ctx.zoom_factor()).ceil() as i8
        } else {
            13
        };
        egui::TopBottomPanel::top("navigation")
            .frame(
                egui::Frame::new()
                    .fill(appearance::chrome(canvas))
                    .inner_margin(egui::Margin {
                        left: title_inset,
                        right: 13,
                        top: 6,
                        bottom: 6,
                    }),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 4.;
                    if tool(
                        ui,
                        "sidebar.left",
                        if visible {
                            "Hide sidebar  ⌘1"
                        } else {
                            "Pin sidebar  ⌘1"
                        },
                    ) {
                        self.command(ctx, 8);
                    }
                    if tool(ui, "rectangle.split.3x1", "Layout and appearance") {
                        ui.memory_mut(|m| m.toggle_popup(Id::new("layout-menu")));
                    }
                    let anchor =
                        ui.interact(ui.min_rect(), ui.id().with("layout-anchor"), Sense::hover());
                    egui::popup_below_widget(
                        ui,
                        Id::new("layout-menu"),
                        &anchor,
                        egui::PopupCloseBehavior::CloseOnClickOutside,
                        |ui| {
                            ui.set_min_width(184.);
                            ui.strong("Sidebar");
                            for (mode, label) in
                                ["Expanded", "Compact", "Hidden"].iter().enumerate()
                            {
                                if ui
                                    .selectable_label(
                                        if mode == 2 {
                                            !visible
                                        } else {
                                            visible && self.shell.layout.compact == (mode == 1)
                                        },
                                        *label,
                                    )
                                    .clicked()
                                {
                                    self.sidebar = mode != 2;
                                    self.shell.layout.compact = mode == 1;
                                    self.shell.compact_pin =
                                        self.sidebar && ctx.screen_rect().width() < COMPACT;
                                    self.shell.close_left();
                                    ui.close_menu();
                                }
                            }
                            ui.separator();
                            self.appearance.menu(ui, &mut self.jobs.status);
                            if ui.button("Restore layout").clicked() {
                                self.shell.layout = Default::default();
                                self.sidebar = true;
                                self.inspector = true;
                                self.shell.width = RIGHT;
                                self.shell.compact_pin = false;
                                ui.close_menu();
                            }
                        },
                    );
                    ui.add_space(4.);
                    if ui.available_width()>450. {
                        for (forward,symbol_name,hint) in [(false,"chevron.left","Back to previous page  ⌘["),(true,"chevron.right","Forward  ⌘]")] {
                            let enabled=self.shell.history.peek(forward).is_some();
                            if ui.add_enabled_ui(enabled,|ui|tool(ui,symbol_name,hint)).inner && enabled {
                                self.navigate_history(forward);
                            }
                        }
                    }
                    let compact = ui.available_width()<510.;
                    let page = if self.binding_page() {
                        "Docking · Contacts"
                    } else {
                        TABS[self.tab]
                    };
                    let space = (ui.available_width()-205.).clamp(48.,180.);
                    ui.add_sized([space,28.], egui::Label::new(egui::RichText::new(page).strong()).truncate()).on_hover_text(page);
                    if self.recovery.resume && (if compact {
                        tool(ui,"clock","Recent studies")
                    } else { ui.small_button("Recent studies…").clicked() }) {
                        self.command(ctx, 12);
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if self.inspector_page()
                            && tool(
                                ui,
                                "sidebar.right",
                                if self.inspector {
                                    "Hide inspector  ⌘2"
                                } else {
                                    "Pin inspector  ⌘2"
                                },
                            )
                        {
                            self.command(ctx, 9);
                        }
                        if ui.available_width() > 160. {
                            let help = ui.button("Help").on_hover_text("Guide for this task · F1");
                            if help.clicked() { self.task_help(Some(help.id)); }
                        }
                        if tool(ui, "info.circle", "View controls and renderer details") {
                            self.command(ctx, 14);
                        }
                        if self.has_model() {
                            if tool(
                                ui,
                                "arrow.up.left.and.arrow.down.right",
                                "Present model  ⇧⌘P",
                            ) {
                                self.command(ctx, 10);
                            }
                            if tool(ui, "square.and.arrow.up", "Export view as PNG  ⇧⌘E") {
                                self.command(ctx, 11);
                            }
                        }
                        if if ui.available_width()>230. {
                            ui.button("Find  ⌘K").on_hover_text("Jump to a task, page or command").clicked()
                        } else {tool(ui, "magnifyingglass", "Find command  ⌘K")} {
                            self.command(ctx, 7);
                        }
                        #[cfg(target_os = "macos")]
                        {
                            let drag = ui.allocate_response(
                                vec2(ui.available_width(), 29.),
                                Sense::click_and_drag(),
                            );
                            if drag.drag_started() {
                                ctx.send_viewport_cmd(egui::ViewportCommand::StartDrag);
                            }
                        }
                    });
                })
            });
        if self.sidebar_visible(ctx) {
            egui::SidePanel::left("sections")
                .exact_width(if self.shell.layout.compact {
                    68.
                } else {
                    self.shell.layout.navigation
                })
                .resizable(false)
                .show_separator_line(false)
                .frame(appearance::side_frame(palette.sidebar))
                .show(ctx, |ui| {
                    appearance::sidebar_rule(ui);
                    if !self.shell.layout.compact {
                        appearance::resize_navigation(ui, &mut self.shell.layout.navigation);
                    }
                    egui::ScrollArea::vertical().show(ui, |ui| self.destinations(ui));
                });
        }
        egui::Window::new("View information").fade_in(false).fade_out(false).open(&mut self.shell.info).resizable(false)
            .default_width(345.).show(ctx, |ui| {
                ui.label(self.v.camera.gesture_hint(self.tab==0 && !matches!(self.v.style,2|4) && !self.pocket.isolate));
                small(ui,"Hover at either window edge to reveal a hidden panel. Use Esc to leave presentation mode.");
                ui.separator();
                ui.label(&self.adapter);
                if self.tab==0 {small(ui,&self.v.status);}
                small(ui,crate::RELEASE);
                crate::provenance::show(ui);
            });
    }
    pub fn drawers(&mut self, ctx: &Context) {
        if self.shell.palette {
            self.palette(ctx);
            return;
        }
        let palette = appearance::palette(ctx.style().visuals.dark_mode);
        let rect = ctx.screen_rect();
        let (now, mouse, down, focused) = ctx.input(|i| {
            (
                i.time,
                i.pointer.hover_pos(),
                i.pointer.any_down(),
                i.focused,
            )
        });
        let held = down || ctx.memory(|m| m.any_popup_open()) || ctx.wants_keyboard_input();
        let enabled = self.shell.reveal && !self.guide && !self.studies_open && focused;
        for left in [true, false] {
            let available = enabled
                && if left {
                    !self.sidebar_visible(ctx)
                } else {
                    self.inspector_page() && !self.inspector
                };
            let edge = if left {
                &mut self.shell.left
            } else {
                &mut self.shell.right
            };
            let width = if left {
                LEFT
            } else {
                self.shell.width.clamp(310., 410.)
            };
            let dist =
                mouse
                    .filter(|p| rect.contains(*p) && p.y > 38.)
                    .map_or(f32::INFINITY, |p| {
                        if left {
                            p.x - rect.left()
                        } else {
                            rect.right() - p.x
                        }
                    });
            if !available {
                *edge = Edge::default();
            } else if edge.tick(now, dist, width, held) {
                ctx.request_repaint_after(Duration::from_millis(24));
            }
            let id = Id::new(("peek", left));
            let anim = ctx.animate_bool_with_time_and_easing(
                id,
                edge.open,
                if self.shell.still { 0. } else { 0.16 },
                egui::emath::easing::cubic_out,
            );
            if !available || anim <= 0. {
                continue;
            }
            let pos = egui::pos2(
                if left {
                    rect.left() - (1. - anim) * width
                } else {
                    rect.right() - anim * width
                },
                42.,
            );
            let size = vec2(width, rect.height() - 52.);
            egui::Area::new(id)
                .fixed_pos(pos)
                .order(egui::Order::Middle)
                .movable(false)
                .fade_in(false)
                .constrain(false)
                .default_size(size)
                .show(ctx, |ui| {
                    let mut frame = egui::Frame::popup(ui.style());
                    frame = frame.fill(if left {
                        palette.sidebar
                    } else {
                        palette.inspector
                    });
                    frame.stroke = if appearance::high_contrast() {
                        egui::Stroke::new(1_f32, ui.visuals().text_color())
                    } else {
                        egui::Stroke::NONE
                    };
                    frame.shadow.color =
                        egui::Color32::from_black_alpha(if appearance::high_contrast() {
                            0
                        } else {
                            36
                        });
                    frame.inner_margin(16).corner_radius(12).show(ui, |ui| {
                        let size = size - vec2(34., 34.);
                        ui.set_min_size(size);
                        ui.set_max_size(size);
                        ui.horizontal(|ui| {
                            ui.strong(if left { "Navigation" } else { "Inspector" });
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    if ui.button("Pin").clicked() {
                                        self.command(ctx, if left { 8 } else { 9 });
                                    }
                                },
                            );
                        });
                        appearance::group_gap(ui, 9.);
                        if left {
                            egui::ScrollArea::vertical().show(ui, |ui| self.destinations(ui));
                        } else {
                            self.inspector_contents(ui);
                        }
                    });
                });
        }
    }
}

#[test]
fn edges_wait_ignore_drags_and_hold_while_editing() {
    let mut e = Edge::default();
    for t in [0., 0.2, 0.4] {
        e.tick(t, 2., 222., true);
        assert!(!e.open);
    }
    assert!(e.tick(0.5, 4., 222., false));
    e.tick(0.69, 4., 222., false);
    assert!(e.open);
    e.tick(1., 500., 222., true);
    e.tick(2., 500., 222., true);
    assert!(e.open);
    e.tick(2.1, 500., 222., false);
    e.tick(2.46, 500., 222., false);
    assert!(!e.open);
    e.dismiss();
    e.tick(3., 1., 222., false);
    e.tick(4., 1., 222., false);
    assert!(!e.open);
    e.tick(5., 40., 222., false);
    e.tick(6., 3., 222., false);
    e.tick(6.25, 4., 222., false);
    assert!(e.open);
}
