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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Entry {
    pub(crate) id: usize,
    name: &'static str,
    icon: &'static str,
}

const fn entry(id: usize, name: &'static str, icon: &'static str) -> Entry {
    Entry { id, name, icon }
}

pub(crate) const LIBRARY: Entry = entry(8, "Structure Library", "books.vertical");
pub(crate) const MOLECULES: Entry = entry(1, "Molecular Workspace", "point.3.connected.trianglepath.dotted");
const PROPERTIES: Entry = entry(2, "Properties", "list.bullet.rectangle");
const SHEET: Entry = entry(3, "Stoichiometry", "scalemass");
pub(crate) const DOCKING: Entry = entry(0, "Docking", "cube");
pub(crate) const BINDING: Entry = entry(9, "Docking · Contacts", "scope");
pub(crate) const DYNAMICS: Entry = entry(13, "Dynamics", "waveform.path.ecg");
const SAR: Entry = entry(4, "SAR", "chart.bar");
const BBB: Entry = entry(5, "BBB", "brain.head.profile");
pub(crate) const PROJECTS: Entry = entry(14, "My Projects", "folder.fill");
pub(crate) const SAVED: Entry = entry(10, "Saved Studies", "folder");
pub(crate) const EXPORT: Entry = entry(11, "Export Results", "square.and.arrow.up");
pub(crate) const COMPUTE: Entry = entry(7, "Compute", "cpu");
const VALIDATION: Entry = entry(6, "Validation", "checkmark.seal");
pub(crate) const GUIDE: Entry = entry(12, "Guide", "book");

const COMMANDS: &[Entry] = &[
    LIBRARY, MOLECULES, PROPERTIES, SHEET, DOCKING, BINDING, DYNAMICS, SAR, BBB,
    PROJECTS, SAVED, EXPORT, COMPUTE, VALIDATION, GUIDE,
];
const SIDEBAR: &[(&str, &[Entry])] = &[
    ("Workspace", &[PROJECTS, MOLECULES, LIBRARY]),
    ("Research", &[DOCKING, DYNAMICS, SAR, BBB, SHEET]),
    ("Tools", &[VALIDATION, COMPUTE, GUIDE]),
];

fn short_label(entry: Entry) -> &'static str {
    match entry.id {
        14 => "Projects",
        1 => "Molecules",
        8 => "Structures",
        5 => "ADME",
        7 => "Settings",
        _ => entry.name,
    }
}

// The original native commands use 0..14. Reserve the upper half for
// registry entries and reject anything not actually present in the menu.
#[cfg(any(target_os = "macos", test))]
const MENU_DESTINATION: u8 = 0x80;

#[cfg(any(target_os = "macos", test))]
fn native_destination(tag: u8) -> Option<Entry> {
    let id = tag.checked_sub(MENU_DESTINATION)?;
    SIDEBAR.iter().flat_map(|(_, items)| items.iter()).copied()
        .find(|entry| entry.id == usize::from(id))
}

#[cfg(target_os = "macos")]
pub(crate) fn mac_menu(verify: bool) -> bool {
    use std::ffi::{c_char, CString};
    extern "C" {
        fn ox_add_destination(tag: u8, label: *const c_char, separator: bool) -> bool;
        fn ox_has_destination(tag: u8, label: *const c_char) -> bool;
    }
    let mut complete = true;
    for (group, (_, items)) in SIDEBAR.iter().enumerate() {
        for (index, &entry) in items.iter().enumerate() {
            let name = CString::new(short_label(entry)).expect("Static menu label");
            let tag = MENU_DESTINATION + u8::try_from(entry.id).expect("Menu ID");
            // AppKit main thread only. Both calls copy or compare the label synchronously.
            complete &= unsafe {
                if verify {
                    ox_has_destination(tag, name.as_ptr())
                } else {
                    ox_add_destination(tag, name.as_ptr(), group > 0 && index == 0)
                }
            };
        }
    }
    complete
}

#[cfg(target_os = "macos")]
impl App {
    pub(crate) fn menu_destination(&mut self, tag: u8) {
        let Some(entry) = native_destination(tag) else { return };
        if self.export_preview.is_some() || self.studies_open || self.guide
            || self.recovery.resume || self.shell.palette || dialogs::pending()
        {
            self.jobs.status = "Close the open panel before changing views.".into();
            return;
        }
        self.destination(entry.id);
    }
}

#[test]
fn native_menu_can_only_route_registered_sidebar_destinations() {
    let ids: Vec<_> = (0..=u8::MAX).filter_map(native_destination).map(|e| e.id).collect();
    assert_eq!(ids.len(), SIDEBAR.iter().map(|(_, rows)| rows.len()).sum::<usize>());
    assert!(native_destination(14).is_none());
    assert_eq!(native_destination(MENU_DESTINATION + 14), Some(PROJECTS));
    assert!(!ids.contains(&EXPORT.id));
    assert!(!ids.contains(&BINDING.id));
}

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
    pub(crate) fn docking_ready(&self) -> bool {
        self.system != 4
            || (self.jobs.custom["action"] == "dock"
                && (!jobs::extended_reader() || self.study.page == 4)
                && !self.study.preview.active())
    }
    pub(crate) fn properties_match(&self) -> bool {
        #[cfg(target_os = "macos")]
        if self.jobs.props.is_object()
            && self.jobs.props["sha256"] != document::source_hash(&self.source)
        {
            return false;
        }
        !self.records.is_empty()
            && self.jobs.props["records"]
                .as_array()
                .is_some_and(|rows| rows.len() == self.records.len())
    }
    fn current_bbb_source(&self) -> bool {
        #[cfg(target_os = "macos")]
        {
            self.bbb["sha256"] == document::source_hash(&self.source)
        }
        #[cfg(not(target_os = "macos"))]
        {
            self.bbb_pending.is_none()
        }
    }
    fn export_target(&self) -> Result<Target, &'static str> {
        if self.jobs.busy() || dialogs::pending() {
            return Err("Finish the active operation first.");
        }
        route(
            self.tab,
            self.docking_ready(),
            self.file_error.is_none() && !self.editor.active(),
            self.properties_match(),
            self.bbb["record"] == self.record + 1
                && self.current_bbb_source()
                && matches!(
                    self.bbb["schema"].as_str(),
                    Some("oxiranyl-bbb/4" | "oxiranyl-bbb/5")
                ),
            self.tab == 3 && self.sheet.valid(),
        )
    }
    fn disabled_reason(&self, id: usize) -> Option<&'static str> {
        match id {
            11 if self.shell.presenting => Some("Exit presentation to export results."),
            11 => self.export_target().err(),
            59..=61 if !self.can_jump(id) => Some(
                "Requires the Mac tools. Close examples and finish or pause active work first.",
            ),
            28 if !self.inspector_page() => Some("This page has no side inspector."),
            29 | 30 if !self.has_model() => Some("Open a 3D model first."),
            41 | 42 | 43 | 47 | 58 if !self.can_jump(id) => {
                Some("Open a saved project and wait for pending work.")
            }
            44..=46 | 48 if !self.can_jump(id) => {
                Some("Open a compatible study, pose or solvent result first.")
            }
            _ if !self.can_jump(id) => {
                Some("Finish the current operation or enable the required local tools.")
            }
            9 if !self.docking_ready()
                || (self.system == 4 && list(&self.jobs.custom["poses"]).is_empty()) =>
            {
                Some("Finish docking or choose an existing study to analyze contacts.")
            }
            _ => None,
        }
    }
    fn encode_document_result(&self, data: &J, scope: &str) -> Result<Vec<u8>, &'static str> {
        let mut out = data.clone();
        if !out.is_object() {
            return Err("Incomplete result.");
        }
        out["sourceContext"] = serde_json::json!({"scope":scope,
            "sourceSHA256":data["sha256"],"sourceFile":self.file,
            "projectOrigin":self.projects.origin,"record":data["record"],
            "coordinateScope":"Original file, not viewer edits or generated conformers"});
        serde_json::to_vec_pretty(&out).map_err(|_| "Cannot encode result.")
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
                let selected = if self.system == 4 {
                    data["poses"]
                        .get(self.pose)
                        .map(|p| format!(" · Active run {} pose {}", p["run"], p["rank"]))
                        .unwrap_or_default()
                } else {
                    format!(" · Active pose {}", self.pose + 1)
                };
                (
                    "study.json",
                    format!("{subject}{selected} · Whole archive, independent of display filters"),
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
                format!(
                    "{} · all {} records · original file · JSON",
                    self.file,
                    self.records.len()
                ),
                self.encode_document_result(&self.jobs.props, "All source records")?,
            ),
            Target::Bbb => (
                "bbb-result.json",
                format!(
                    "{} · record {} of {} · BBB · original structure · JSON",
                    self.file,
                    self.record + 1,
                    self.records.len()
                ),
                self.encode_document_result(&self.bbb, "One molecular state")?,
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
            for &entry in *items {
                let Entry { id: tab, icon, .. } = entry;
                let name = short_label(entry);
                let reason = self.disabled_reason(tab);
                let enabled = reason.is_none();
                let ink = if enabled {
                    ui.visuals().text_color()
                } else {
                    ui.visuals().weak_text_color()
                };
                let active = current.map(|id| match id {
                    2 => 1,
                    9 => 0,
                    _ => id,
                }) == Some(tab);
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
                if response.has_focus() {
                    ui.painter().rect_stroke(
                        rect.shrink(1.),
                        appearance::CONTROL_RADIUS,
                        egui::Stroke::new(1.5_f32, ui.visuals().text_color()),
                        egui::StrokeKind::Inside,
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
                    let related: &[usize] = match entry.id {
                        8 => &[59],
                        0 => &[60],
                        13 => &[44, 61],
                        14 => &[58, 43],
                        5 => &[40, 47],
                        _ => &[],
                    };
                    for &(id, title) in routes::QUICK.iter().filter(|(id, _)| related.contains(id))
                    {
                        let reason = self.disabled_reason(id);
                        let r = ui.add_enabled(reason.is_none(), egui::Button::new(title));
                        if let Some(why) = reason {
                            r.on_disabled_hover_text(why);
                        } else if r.clicked() {
                            self.jump(id);
                            ui.close_menu();
                        }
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
                    ui.strong("Local docking archives");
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
                    ui.separator();
                    self.recovery_panel(ui);
                    ui.separator();
                    ui.strong("Bundled examples");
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
        let Some(command) = COMMANDS.iter().copied().find(|cmd| cmd.id == tab) else {
            self.jobs.status = "Command unavailable.".into();
            return;
        };
        match command {
            LIBRARY => self.jobs.status = self.library.open(&self.jobs),
            SAR if self.projects.supports_jump() => {
                self.projects.jump(5);
                self.open_tab(9);
            }

            SAVED => self.studies_open = true,
            BINDING | DOCKING => {
                if self.system == 4 && self.study.page == 4 {
                    self.study.labels = tab == 9;
                }
                if tab == 9 && !self.inspector {
                    self.shell.show_inspector();
                }
                self.pocket.active = tab == 9;
                self.open_tab(0);
                // Changing analysis views must not rewrite camera, layers or clipping.
            }
            EXPORT => self.begin_export(),
            GUIDE => self.task_help(None),
            DYNAMICS => self.open_tab(8),
            PROJECTS => self.open_tab(9),
            MOLECULES | PROPERTIES | SHEET | SAR | BBB | VALIDATION | COMPUTE => {
                self.open_tab(command.id)
            }
            _ => unreachable!("Only registered commands can be routed"),
        }
    }
    pub(crate) fn context_actions(&mut self, ui: &mut Ui) {
        if self.shell.presenting {
            return;
        }
        use appearance::Pane;
        if !matches!(self.tab, 0 | 1 | 2 | 3 | 5 | 9) { return; }
        // Avoid a blank row before a new study or a result that does not exist yet.
        if (self.tab == 0 && !self.docking_ready())
            || (matches!(self.tab, 3 | 5) && self.disabled_reason(EXPORT.id).is_some()
                && (self.tab == 3 || self.disabled_reason(47).is_some())) { return; }
        let current = self.current_visit().map(Visit::command);
        let mut next = None;
        let mut reasons = Vec::new();
        ui.horizontal_wrapped(|ui| {
            if let Some((name, panes)) = match self.tab {
                0 if self.docking_ready() => Some(("Docking view", [
                    Pane::new(DOCKING.id, if self.docking_ready() { "Results" } else { "Setup" },
                        "Return to the current docking study"),
                    Pane::new(BINDING.id, "Contacts", "Inspect residue contacts for this pose")
                        .unavailable(self.disabled_reason(BINDING.id)),
                ])),
                1 | 2 => Some(("Molecule view", [
                    Pane::new(MOLECULES.id, "Structure", "Inspect coordinates and stereochemistry"),
                    Pane::new(PROPERTIES.id, "Properties", "Inspect descriptors for this record"),
                ])),
                _ => None,
            } {
                if let Some(why) = panes[1].blocked { reasons.push((panes[1].label, why)); }
                next = appearance::views(ui, "workspace_view", name, current.unwrap_or(panes[0].key), &panes);
                ui.add_space(4.);
            }
            if self.tab == 9 {
                if ui.button(SAVED.name).on_hover_text("Open a saved study or recovery copy").clicked() {
                    next = Some(SAVED.id);
                }
                if ui.button("Published SAR").on_hover_text("Read published assay results separately from your project").clicked() {
                    self.open_tab(4);
                }
                if ui.button("Examples").on_hover_text("Browse examples in Guide").clicked() {
                    self.guide_query.clear();
                    self.guide_examples = true;
                    self.guide = true;
                }
            } else {
                let name = export_name(self.tab);
                if self.disabled_reason(EXPORT.id).is_none()
                    && ui.button(name).on_hover_text("Preview the scope and source before saving").clicked() {
                    next = Some(EXPORT.id);
                }
                if self.tab == 5 && self.disabled_reason(47).is_none()
                    && ui.button("Project forms").on_hover_text("Compare saved chemical forms in Projects").clicked() {
                    self.jump(47);
                }
            }
            if !reasons.is_empty() {
                ui.menu_button("Requirements", |ui| {
                    ui.set_max_width(265.);
                    for (action, reason) in &reasons {
                        ui.strong(*action);
                        ui.label(*reason);
                    }
                });
            }
        });
        if let Some(cmd) = next { self.destination(cmd); }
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
                    routes::matches(*id, name, &query)
                        || (*id == 11 && export_name(self.tab).to_lowercase().contains(&query))
                        || COMMANDS
                            .iter()
                            .any(|e| e.id == *id && short_label(*e).to_lowercase().contains(&query))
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
            self.shell.row = selected;
            if let Some(reason) = self.disabled_reason(rows[selected].0) {
                ui.label(reason);
            }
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

// Exercised inside the isolated packaged --check-projects process. No worker calls.
#[cfg(target_os = "macos")]
impl App {
    pub(crate) fn verify_workspace_transitions(&mut self) {
        use serde_json::json;
        assert!(mac_menu(true), "Native menu is missing a destination");
        let acid = include_str!("../../chemflow/web/Benzoic-acid.mol");
        let file = |second: &str| format!("{}\n$$$$\n{}\n$$$$\n", SAMPLE.trim_end(), second.trim_end());
        let a = file(acid);
        let b = file(SAMPLE);
        self.destination(MOLECULES.id);
        self.load_record("pair.sdf".into(), a.clone(), 1);
        assert_eq!((self.records.len(), self.record), (2, 1));
        let reply = json!({"sha256":document::source_hash(&a), "records":[{},{}]});
        self.jobs.props = reply.clone();
        self.record_view();
        self.destination(PROPERTIES.id);
        self.record_view();
        let original = self.prepare_export().expect("matching property reply");
        let record:J = serde_json::from_slice(&original.bytes).unwrap();
        assert_eq!(record["sourceContext"]["sourceSHA256"], reply["sha256"]);
        self.navigate_history(false);
        assert_eq!((self.tab, self.record), (1, 1));
        self.load_record("pair.sdf".into(), b.clone(), 1);
        self.jobs.props = reply;
        self.destination(PROPERTIES.id);
        assert!(self.prepare_export().is_err(), "late reply for another source");
        self.jobs.props = json!({"sha256":document::source_hash(&b), "records":[{},{}]});
        assert_ne!(original.bytes, self.prepare_export().unwrap().bytes);
        self.load_record("bad.sdf".into(), "broken".into(), 1);
        assert!(self.prepare_export().is_err(), "failed load masquerading as current result");
        self.destination(DOCKING.id);
        self.system = 2;
        self.changed_docking_system();
        self.pose = 1;
        self.scope = orientations::Scope::Leaders;
        self.v.camera.zoom = 1.7;
        self.v.camera.section = 1;
        self.v.camera.clip = 0.25;
        self.v.overlay = true;
        let camera = self.v.camera.clone();
        let study = self.prepare_export().unwrap();
        self.destination(BINDING.id);
        assert!(self.binding_page());
        self.destination(DOCKING.id);
        assert!(!self.binding_page());
        assert_eq!(self.v.camera, camera);
        assert_eq!(self.scope, orientations::Scope::Leaders);
        assert!(self.v.overlay);
        assert_eq!(self.pose, 1);
        assert_eq!(study.subject, self.prepare_export().unwrap().subject);
        self.pose = 0;
        let first = self.prepare_export().unwrap();
        assert_ne!(study.subject, first.subject);
        assert_eq!(study.bytes, first.bytes, "whole archive changed with the selection");
        println!("Workspace identity and docking transitions passed");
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
    for (id, query) in [
        (2, "properties"),
        (9, "binding analysis"),
        (14, "my projects"),
        (11, "export results"),
        (47, "bbb forms"),
        (7, "settings"),
        (13, "solvent md"),
        (59, "elastic modes"),
        (60, "fragments"),
        (5, "adme"),
    ] {
        assert!(entries
            .iter()
            .any(|&(key, name)| key == id && routes::matches(key, name, query)));
    }
}
