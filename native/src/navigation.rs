use super::*;
#[path="navigation_routes.rs"]
pub(crate) mod routes;

pub fn initial_scale() -> f32 {
    appearance::setting()
        .and_then(|p| std::fs::read_to_string(p.with_file_name("scale.txt")).ok())
        .and_then(|s| s.trim().parse::<f32>().ok())
        .filter(|s| (0.85..=1.3).contains(s))
        .unwrap_or(1.)
}

// Command metadata is independent of sidebar placement. Keep the existing public
// IDs for menus and shortcuts. Only actual page visits enter the history.
use routes::Visit;

#[derive(Clone, Copy)]
struct Entry {
    id: usize,
    name: &'static str,
    icon: &'static str,
}

const fn entry(id: usize, name: &'static str, icon: &'static str) -> Entry {
    Entry { id, name, icon }
}

const LIBRARY: Entry = entry(8, "Structure Library", "books.vertical");
const MOLECULES: Entry = entry(1, "Molecular Workspace", "point.3.connected.trianglepath.dotted");
const PROPERTIES: Entry = entry(2, "Properties", "list.bullet.rectangle");
const SHEET: Entry = entry(3, "Stoichiometry", "scalemass");
const DOCKING: Entry = entry(0, "Docking", "cube");
const BINDING: Entry = entry(9, "Binding Analysis", "scope");
const DYNAMICS: Entry = entry(13, "Dynamics", "waveform.path.ecg");
const SAR: Entry = entry(4, "SAR", "chart.bar");
const BBB: Entry = entry(5, "BBB", "brain.head.profile");
const PROJECTS: Entry = entry(14, "My Projects", "folder.fill");
const SAVED: Entry = entry(10, "Saved Studies", "folder");
const EXPORT: Entry = entry(11, "Export Results", "square.and.arrow.up");
const COMPUTE: Entry = entry(7, "Compute", "cpu");
const VALIDATION: Entry = entry(6, "Validation", "checkmark.seal");
const GUIDE: Entry = entry(12, "Guide", "book");

const COMMANDS: &[Entry] = &[
    LIBRARY, MOLECULES, PROPERTIES, SHEET, DOCKING, BINDING, DYNAMICS, SAR, BBB,
    PROJECTS, SAVED, EXPORT, COMPUTE, VALIDATION, GUIDE,
];
const SIDEBAR: &[(&str, &[Entry])] = &[
    ("Workspace", &[LIBRARY, MOLECULES, PROPERTIES, SHEET]),
    ("Research", &[DOCKING, BINDING, DYNAMICS, SAR, BBB]),
    ("Projects", &[PROJECTS, SAVED, EXPORT]),
    ("Tools", &[COMPUTE, VALIDATION, GUIDE]),
];

fn palette_commands() -> impl Iterator<Item = (usize, &'static str)> {
    COMMANDS.iter().map(|item| (item.id, item.name))
        .chain(routes::QUICK.iter().copied())
        .chain(ACTIONS.iter().copied())
}

const ACTIONS: &[(usize, &str)] = &[
    (27, "Toggle sidebar"),
    (28, "Toggle inspector"),
    (29, "Present model"),
    (30, "Export view as PNG"),
    (33, "View information"),
];
pub struct Export {
    title: &'static str,
    name: &'static str,
    subject: String,
    bytes: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Target {
    Study,
    Properties,
    Sheet,
    Bbb,
}

fn route(
    tab: usize,
    ready: bool,
    document: bool,
    properties: bool,
    bbb: bool,
    sheet: bool,
) -> Result<Target, &'static str> {
    match tab {
        0 if ready => Ok(Target::Study),
        0 => Err("Finish the study or close the pose preview before exporting."),
        2 if document && properties => Ok(Target::Properties),
        2 => Err("Calculate properties for the current file first."),
        3 if sheet => Ok(Target::Sheet),
        3 => Err("Check the current worksheet before exporting."),
        5 if document && bbb => Ok(Target::Bbb),
        5 => Err("Predict BBB for the current record first."),
        8 => Err("Use the report action inside the active Dynamics study."),
        _ => Err("No unambiguous results on this page. Use its local save action."),
    }
}
fn export_name(tab: usize) -> &'static str {
    match tab {
        0 => "Export study…",
        2 => "Export properties…",
        3 => "Export CSV…",
        5 => "Export BBB…",
        _ => "Export results",
    }
}

impl App {
    fn docking_ready(&self) -> bool {
        self.system != 4
            || (self.jobs.custom["action"] == "dock"
                && (!jobs::extended_reader() || self.study.page == 4)
                && !self.study.preview.active())
    }
    fn export_target(&self) -> Result<Target, &'static str> {
        if self.jobs.busy() || dialogs::pending() {
            return Err("Finish the active operation first.");
        }
        route(
            self.tab,
            self.docking_ready(),
            self.file_error.is_none() && !self.editor.active(),
            self.jobs.props["records"]
                .as_array()
                .is_some_and(|r| r.len() == self.records.len()),
            self.bbb["record"] == self.record + 1 && self.bbb["schema"] == "oxiranyl-bbb/4",
            self.tab == 3 && self.sheet.valid(),
        )
    }
    fn disabled_reason(&self, id: usize) -> Option<&'static str> {
        match id {
            11 => self.export_target().err(),
            9 if !self.docking_ready()
                || (self.system == 4 && list(&self.jobs.custom["poses"]).is_empty()) =>
            {
                Some("Finish docking or choose an existing study to analyze contacts.")
            }
            _ => None,
        }
    }
    fn prepare_export(&self) -> Result<Export, &'static str> {
        let target = self.export_target()?;
        let (name, subject, bytes) = match target {
            Target::Study => {
                let data = match self.system {
                    0 => &self.d.cp,
                    1 => &self.d.cf,
                    2 => &self.d.abl,
                    3 => &self.d.tv,
                    _ => &self.jobs.custom,
                };
                if data.is_null() {
                    return Err("Choose an available study.");
                }
                let subject = if self.system == 4 {
                    format!(
                        "{} · {} poses · output {}",
                        self.study.export_subject(data),
                        list(&data["poses"]).len(),
                        data["outputSHA256"]
                            .as_str()
                            .unwrap_or("legacy")
                            .chars()
                            .take(12)
                            .collect::<String>()
                    )
                } else {
                    format!(
                        "{} · bundled data · all stored variants",
                        SYSTEMS[self.system]
                    )
                };
                (
                    "study.json",
                    subject,
                    study::encode_archive(data)
                        .map_err(|_| "Study exceeds the 64 MB export limit.")?,
                )
            }
            Target::Sheet => (
                "stoichiometry.csv",
                "Current worksheet · all steps".into(),
                self.sheet.export_csv().into_bytes(),
            ),
            Target::Properties => (
                "properties.json",
                format!("{} · all {} records", self.file, self.records.len()),
                serde_json::to_vec(&self.jobs.props).map_err(|_| "Cannot encode properties.")?,
            ),
            Target::Bbb => (
                "bbb-result.json",
                format!(
                    "{} · record {} of {}",
                    self.file,
                    self.record + 1,
                    self.records.len()
                ),
                serde_json::to_vec_pretty(&self.bbb).map_err(|_| "Cannot encode BBB report.")?,
            ),
        };
        Ok(Export {
            title: export_name(self.tab),
            name,
            subject,
            bytes,
        })
    }
    pub fn begin_export(&mut self) {
        match self.prepare_export() {
            Ok(plan) => self.export_preview = Some(plan),
            Err(reason) => self.jobs.status = reason.into(),
        }
    }
    fn export_dialog(&mut self, ctx: &egui::Context) {
        let Some(plan) = &self.export_preview else {
            return;
        };
        let mut save = false;
        let mut cancel = false;
        let dialog = egui::Modal::new(egui::Id::new("export-confirm")).show(ctx, |ui| {
            ui.set_width(360f32.min(ctx.screen_rect().width() - 52.));
            ui.heading(plan.title.trim_end_matches('…'));
            ui.label(&plan.subject);
            small(
                ui,
                &format!("{}   ·   {} bytes", plan.name, plan.bytes.len()),
            );
            ui.add_space(8.);
            ui.horizontal(|ui| {
                cancel = ui.button("Cancel").clicked();
                save = ui.add(primary_button(ui, "Choose location…")).clicked();
            });
        });
        if save {
            if let Some(plan) = self.export_preview.take() {
                self.jobs.status = match self.prepare_export() {
                    Ok(current)
                        if current.subject == plan.subject
                            && current.name == plan.name
                            && current.bytes == plan.bytes =>
                    {
                        dialogs::save_owned(plan.name, plan.bytes)
                    }
                    _ => "The result changed. Check the active source and export again.".into(),
                };
            }
        } else if cancel || dialog.should_close() {
            self.export_preview = None;
        }
    }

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
        let current = self.current_visit().map(Visit::command);
        for (index, (group, items)) in SIDEBAR.iter().enumerate() {
            let gap = if short { 8. } else { 16. };
            if index == 0 {
                ui.add_space(4.);
            } else {
                appearance::group_gap(ui, gap);
            }
            if !compact {
                small(ui, group);
            }
            for &Entry { id: tab, name, icon } in *items {
                let name = if tab == 11 {
                    export_name(self.tab)
                } else {
                    name
                };
                let reason = self.disabled_reason(tab);
                let enabled = reason.is_none();
                let ink = if enabled {
                    ui.visuals().text_color()
                } else {
                    ui.visuals().weak_text_color()
                };
                let active = current == Some(tab);
                let (rect, response) = ui.allocate_exact_size(
                    egui::vec2(width, if short { 26. } else { 30. }),
                    if enabled {
                        egui::Sense::click()
                    } else {
                        egui::Sense::hover()
                    },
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
                    egui::WidgetInfo::labeled(egui::WidgetType::Button, enabled, name)
                });
                shell::symbol(
                    ui,
                    icon,
                    egui::Rect::from_center_size(
                        if compact {
                            rect.center()
                        } else {
                            rect.left_center() + egui::vec2(16., 0.)
                        },
                        egui::vec2(16., 16.),
                    ),
                    ink,
                );
                if let Some(reason) = reason {
                    response.clone().on_hover_text(reason);
                }
                if compact && enabled {
                    response.clone().on_hover_text(name);
                } else if !compact {
                    let label = RichText::new(name).size(13.);
                    let text = egui::WidgetText::from(if active { label.strong() } else { label });
                    let galley = text.into_galley(
                        ui,
                        Some(egui::TextWrapMode::Truncate),
                        (rect.width() - 35.).max(1.),
                        egui::TextStyle::Button,
                    );
                    ui.painter().galley(
                        rect.left_center() + egui::vec2(34., -galley.size().y * 0.5),
                        galley,
                        ink,
                    );
                }
                response.context_menu(|ui| {
                    if ui.add_enabled(enabled, egui::Button::new(name)).clicked() {
                        self.destination(tab);
                        ui.close_menu();
                    }
                    if ui.button("Hide sidebar").clicked() {
                        self.sidebar = false;
                        self.shell.close_left();
                        ui.close_menu();
                    }
                });
                if enabled
                    && response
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
            egui::Window::new("Saved Studies")
                .fade_in(false)
                .fade_out(false)
                .open(&mut open)
                .resizable(false)
                .default_width(410.)
                .vscroll(true)
                .show(ctx, |ui| {
                    self.recovery_panel(ui);
                    if jobs::extended_reader() && self.custom.is_some() {
                        if ui.button("Return to open study").clicked() {
                            self.return_to_custom_study();
                        }
                        if self.study.page == 4 {
                            small(ui,"Save your current study before replacing it. In Docking, use Start another study… to switch archives.");
                        }
                    }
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
                        if ui.button(*s).clicked() && self.allow_study_change() {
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
        self.export_dialog(ctx);
        self.recovery_progress(ctx);
    }

    pub(crate) fn destination(&mut self, tab: usize) {
        if let Some(reason) = self.disabled_reason(tab) {
            self.jobs.status = reason.into();
            return;
        }
        self.shell.close_left();
        match tab {
            8 => self.jobs.status = self.library.open(&self.jobs),
            10 => self.studies_open = true,
            9 | 0 => {
                if self.system == 4 && self.study.page == 4 {
                    self.study.labels = tab == 9;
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
            11 => self.begin_export(),
            12 => self.guide = true,
            13 => self.open_tab(8),
            14 => self.open_tab(9),
            k => self.open_tab(k),
        }
    }
    pub fn palette(&mut self, ctx: &egui::Context) {
        let mut choice = None;
        let modal = egui::Modal::new(egui::Id::new("command-palette")).show(ctx, |ui| {
            ui.set_width(410f32.min((ctx.screen_rect().width()-56.).max(150.)));
            let input = appearance::entry(
                ui,
                ui.available_width(),
                egui::TextEdit::singleline(&mut self.shell.query),
                "Find a task, page or command…",
                false,
            );
            input.request_focus();
            if input.changed() {
                self.shell.row = 0;
            }
            let query = self.shell.query.trim().to_lowercase();
            let rows: Vec<_> = palette_commands()
                .filter(|(id, name)| {
                    self.can_jump(*id)
                        && (routes::matches(*id,name,&query)
                            || (*id == 11 && export_name(self.tab).to_lowercase().contains(&query)))
                        && (*id != 28 || matches!(self.tab, 0 | 1 | 4 | 5))
                        && (!matches!(*id, 29 | 30) || self.has_model())
                })
                .collect();
            if rows.is_empty() {
                ui.label("No matching commands");
                return;
            }
            let mut selected=self.shell.row;
            let row = &mut selected;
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
                let id=rows[*row].0;
                if self.disabled_reason(id).is_none(){choice = Some(id);}
            }
            ui.separator();
            egui::ScrollArea::vertical()
                .max_height(272.)
                .show(ui, |ui| {
                    ui.spacing_mut().item_spacing.y = 3.;
                    for (i, &(id, name)) in rows.iter().enumerate() {
                        let reason=self.disabled_reason(id);
                        let r = ui.add_enabled_ui(reason.is_none(),|ui|ui.add_sized(
                            [ui.available_width(), 30.],
                            egui::SelectableLabel::new(
                                i == *row,
                                if id == 11 {
                                    export_name(self.tab)
                                } else {
                                    name
                                },
                            ),
                        )).inner;
                        if let Some(why)=reason { crate::small(ui,why); }
                        if i == *row && (moved || input.changed()) {
                            r.scroll_to_me(None);
                        }
                        if r.clicked() {
                            choice = Some(id);
                        }
                    }
                });
            self.shell.row=selected;
            small(ui, "↑ ↓  Navigate      Return  Open      Esc  Dismiss");
        });
        if choice.is_some()
            || modal.should_close()
            || ctx.input(|i| i.key_pressed(egui::Key::Escape))
        {
            self.shell.palette = false;
        }
        match choice {
            Some(id) if id >= 40 => self.jump(id),
            Some(id) if id >= 20 => self.command(ctx, (id - 19) as u8),
            Some(id) => self.destination(id),
            None => (),
        }
    }
}

#[test]
fn active_context_never_falls_back_to_a_different_study() {
    for (tab, want) in [
        (0, Target::Study),
        (2, Target::Properties),
        (3, Target::Sheet),
        (5, Target::Bbb),
    ] {
        assert_eq!(route(tab, true, true, true, true, true), Ok(want));
        assert!(route(tab, false, false, false, false, false).is_err());
    }
    for tab in [1, 4, 6, 7, 8] {
        assert!(route(tab, true, true, true, true, true).is_err());
    }
    assert!(route(5, true, false, true, true, true).is_err());
    assert!(route(0, false, true, true, true, true).is_err());
}

#[test]
fn palette_preserves_shortcuts_independently_of_sidebar_layout() {
    let entries: Vec<_> = palette_commands().collect();
    let ids: std::collections::HashSet<_> = entries.iter().map(|(id, _)| *id).collect();
    assert_eq!(ids.len(), entries.len());
    for (_, items) in SIDEBAR {
        for item in *items {
            assert!(entries.contains(&(item.id, item.name)));
        }
    }
    for (id, query) in [(2, "properties"), (9, "binding analysis"), (14, "my projects"),
                         (11, "export results"), (47, "bbb forms")] {
        assert!(entries.iter().any(|&(key, name)| key == id && routes::matches(key, name, query)));
    }
}
