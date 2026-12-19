use super::*;

pub fn initial_scale() -> f32 {
    appearance::setting()
        .and_then(|p| std::fs::read_to_string(p.with_file_name("scale.txt")).ok())
        .and_then(|s| s.trim().parse::<f32>().ok())
        .filter(|s| (0.85..=1.3).contains(s))
        .unwrap_or(1.)
}

const GROUPS: &[(&str, &[(usize, &str)])] = &[
    (
        "Workspace",
        &[
            (8, "Structure Library"),
            (1, "Molecular Workspace"),
            (2, "Properties"),
            (3, "Stoichiometry"),
        ],
    ),
    (
        "Research",
        &[
            (0, "Docking"),
            (9, "Binding Analysis"),
            (13, "Dynamics"),
            (4, "SAR"),
            (5, "BBB"),
        ],
    ),
    ("Projects", &[(10, "Saved Studies"), (11, "Export Results")]),
    ("Tools", &[(7, "Compute"), (6, "Validation"), (12, "Guide")]),
];
const ICONS: [&str; 14] = [
    "cube",
    "point.3.connected.trianglepath.dotted",
    "list.bullet.rectangle",
    "scalemass",
    "chart.bar",
    "brain.head.profile",
    "checkmark.seal",
    "cpu",
    "books.vertical",
    "scope",
    "folder",
    "square.and.arrow.up",
    "book",
    "waveform.path.ecg",
];
const ACTIONS: &[(usize, &str)] = &[
    (27, "Toggle sidebar"),
    (28, "Toggle inspector"),
    (29, "Present model"),
    (30, "Export view as PNG"),
    (33, "View information"),
];
impl App {
    fn open_tab(&mut self, tab: usize) {
        self.tab = tab;
        self.jobs.confirmed = false;
        if !self.jobs.busy() {
            self.jobs.status.clear()
        }
        // Navigation never changes a camera, a selection or an inspector preference.
    }
    pub fn destinations(&mut self, ui: &mut Ui) {
        let width = ui.available_width();
        let compact = width < 96.;
        let short = ui.ctx().screen_rect().height() < 750.;
        ui.spacing_mut().item_spacing.y = if short { 2. } else { 4. };
        for (index, (group, items)) in GROUPS.iter().enumerate() {
            let gap = if short { 8. } else { 16. };
            if index == 0 {
                ui.add_space(4.);
            } else {
                appearance::group_gap(ui, gap);
            }
            if !compact {
                small(ui, group);
            }
            for &(tab, name) in *items {
                let active = if self.tab == 8 {
                    tab == 13
                } else if self.tab == 0 && self.system != 4 && self.pocket.active {
                    tab == 9
                } else {
                    self.tab == tab
                };
                let (rect, response) = ui.allocate_exact_size(
                    egui::vec2(width, if short { 26. } else { 30. }),
                    egui::Sense::click(),
                );
                let fade = ui.ctx().animate_bool_with_time(
                    response.id,
                    active || response.hovered() || response.has_focus(),
                    if self.shell.still { 0. } else { 0.14 },
                );
                if fade > 0. {
                    let color = if active {
                        appearance::selection(ui)
                    } else {
                        appearance::colors(ui).hover
                    };
                    ui.painter().rect_filled(
                        rect,
                        appearance::CONTROL_RADIUS,
                        color.gamma_multiply(fade),
                    );
                }
                response.widget_info(|| {
                    egui::WidgetInfo::labeled(egui::WidgetType::Button, true, name)
                });
                shell::symbol(
                    ui,
                    ICONS[tab],
                    egui::Rect::from_center_size(
                        if compact {
                            rect.center()
                        } else {
                            rect.left_center() + egui::vec2(16., 0.)
                        },
                        egui::vec2(16., 16.),
                    ),
                    ui.visuals().text_color(),
                );
                if compact {
                    response.clone().on_hover_text(name);
                } else {
                    let label = RichText::new(name).size(13.);
                    let text = egui::WidgetText::from(if active { label.strong() } else { label });
                    let galley = text.into_galley(
                        ui,
                        Some(egui::TextWrapMode::Extend),
                        rect.width(),
                        egui::TextStyle::Button,
                    );
                    ui.painter().galley(
                        rect.left_center() + egui::vec2(34., -galley.size().y * 0.5),
                        galley,
                        ui.visuals().text_color(),
                    );
                }
                response.context_menu(|ui| {
                    if ui.button(format!("Open {name}")).clicked() {
                        self.destination(tab);
                        ui.close_menu();
                    }
                    if ui.button("Hide sidebar").clicked() {
                        self.sidebar = false;
                        self.shell.close_left();
                        ui.close_menu();
                    }
                });
                if response
                    .on_hover_cursor(egui::CursorIcon::PointingHand)
                    .clicked()
                {
                    self.destination(tab);
                    ui.close_menu();
                }
            }
        }
        if compact {
            return;
        }
        appearance::group_gap(ui, 16.);
        #[cfg(not(target_os = "macos"))]
        self.appearance.menu(ui, &mut self.jobs.status);
        ui.horizontal(|ui| {
            let old = ui.ctx().zoom_factor();
            let mut scale = old;
            if ui
                .add_enabled(old > 0.851, egui::Button::new("−"))
                .on_hover_text("Smaller text")
                .clicked()
            {
                scale -= 0.05;
            }
            if ui
                .button(format!("{:.0}%", old * 100.))
                .on_hover_text("Reset text size")
                .clicked()
            {
                scale = 1.;
            }
            if ui
                .add_enabled(old < 1.299, egui::Button::new("+"))
                .on_hover_text("Larger text")
                .clicked()
            {
                scale += 0.05;
            }
            if old != scale {
                scale = scale.clamp(0.85, 1.3);
                ui.ctx().set_zoom_factor(scale);
                if let Some(path) = appearance::setting() {
                    let path = path.with_file_name("scale.txt");
                    if std::fs::create_dir_all(path.parent().unwrap())
                        .and_then(|_| std::fs::write(path, scale.to_string()))
                        .is_err()
                    {
                        self.jobs.status = "Could not save text size.".into();
                    }
                }
            }
        });
        ui.add_space(8.);
        small(ui, crate::RELEASE);
    }
    pub fn navigation(&mut self, ctx: &egui::Context) {
        if self.studies_open {
            let mut open = true;
            egui::Window::new("Saved Studies").fade_in(false).fade_out(false)
                .open(&mut open)
                .resizable(false)
                .default_width(410.)
                .vscroll(true)
                .show(ctx, |ui| {
                    self.recovery_panel(ui);
                    if jobs::extended_reader()
                        && self.custom.is_none()
                        && !self.jobs.busy()
                        && ui.button("Open local study JSON…").clicked()
                    {
                        self.open_tab(0);
                        self.system = 4;
                        self.pocket.active = false;
                        self.heatmap = false;
                        self.studies_open = false;
                        self.reopen_study();
                    }
                    for (i, s) in SYSTEMS[..4].iter().enumerate() {
                        if ui.button(*s).clicked() {
                            self.open_tab(0);
                            self.system = i;
                            self.cp_check = false;
                            self.pose = 0;
                            self.trial = 0;
                            self.v.overlay = false;
                            self.show_field = false;
                            self.heatmap = false;
                            self.sterics.clear_selection();
                            self.scope = orientations::Scope::All;
                            self.v.reset();
                            self.studies_open = false;
                        }
                    }
                });
            self.studies_open &= open;
        }
        self.chrome(ctx);
    }

    fn destination(&mut self, tab: usize) {
        self.shell.close_left();
        match tab {
            8 => self.jobs.status = self.library.open(&self.jobs),
            10 => self.studies_open = true,
            9 | 0 => {
                if tab == 0 && self.tab != 0 {
                    self.open_tab(0);
                    return;
                }
                if self.system == 4 && self.study.page == 4 {
                    self.study.labels = tab == 9;
                } else if tab != 0 && self.system == 4 {
                    self.system = 0;
                    self.pose = 0;
                    self.trial = 0;
                }
                self.pocket.active = tab == 9;
                self.open_tab(0);
                if tab == 9 {
                    self.inspector = true;
                    if self.v.style == 2 {
                        self.v.style = 0;
                    }
                    self.heatmap = false;
                    self.show_field = false;
                    self.iso = false;
                }
            }
            11 => {
                let data = match self.system {
                    0 => &self.d.cp,
                    1 => &self.d.cf,
                    2 => &self.d.abl,
                    3 => &self.d.tv,
                    _ => &self.jobs.custom,
                };
                self.jobs.status = if self.system == 4 && data["action"] != "dock" {
                    "Complete a study before exporting results.".into()
                } else if data.is_null() {
                    "Choose a saved study first.".into()
                } else {
                    save("study.json", &serde_json::to_vec(data).unwrap())
                };
            }
            12 => self.guide = true,
            13 => self.open_tab(8),
            k => self.open_tab(k),
        }
    }
    pub fn palette(&mut self, ctx: &egui::Context) {
        let mut choice = None;
        let modal = egui::Modal::new(egui::Id::new("command-palette")).show(ctx, |ui| {
            ui.set_width(410.);
            let input = appearance::entry(
                ui,
                ui.available_width(),
                egui::TextEdit::singleline(&mut self.shell.query),
                "Find a page or command…",
                false,
            );
            input.request_focus();
            if input.changed() {
                self.shell.row = 0;
            }
            let query = self.shell.query.trim().to_lowercase();
            let rows: Vec<_> = GROUPS
                .iter()
                .flat_map(|(_, g)| g.iter())
                .chain(ACTIONS)
                .filter(|(id, name)| {
                    name.to_lowercase().contains(&query)
                        && (*id != 28 || matches!(self.tab, 0 | 1 | 4 | 5))
                        && (!matches!(*id, 29 | 30) || self.has_model())
                })
                .collect();
            if rows.is_empty() {
                ui.label("No matching commands");
                return;
            }
            let row = &mut self.shell.row;
            *row = (*row).min(rows.len() - 1);
            let moved = ctx.input(|i| {
                if i.key_pressed(egui::Key::ArrowDown) {
                    *row = (*row + 1) % rows.len();
                    true
                } else if i.key_pressed(egui::Key::ArrowUp) {
                    *row = (*row + rows.len() - 1) % rows.len();
                    true
                } else {
                    false
                }
            });
            if ctx.input(|i| i.key_pressed(egui::Key::Enter)) {
                choice = Some(rows[*row].0);
            }
            ui.separator();
            egui::ScrollArea::vertical()
                .max_height(272.)
                .show(ui, |ui| {
                    ui.spacing_mut().item_spacing.y = 3.;
                    for (i, &&(id, name)) in rows.iter().enumerate() {
                        let r = ui.add_sized(
                            [ui.available_width(), 30.],
                            egui::SelectableLabel::new(i == *row, name),
                        );
                        if i == *row && (moved || input.changed()) {
                            r.scroll_to_me(None);
                        }
                        if r.clicked() {
                            choice = Some(id);
                        }
                    }
                });
            small(ui, "↑ ↓  Navigate      Return  Open      Esc  Dismiss");
        });
        if choice.is_some()
            || modal.should_close()
            || ctx.input(|i| i.key_pressed(egui::Key::Escape))
        {
            self.shell.palette = false;
        }
        match choice {
            Some(id) if id >= 20 => self.command(ctx, (id - 19) as u8),
            Some(id) => self.destination(id),
            None => (),
        }
    }
}
