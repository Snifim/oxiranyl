#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]
const RELEASE: &str = concat!("Oxiranyl ", env!("CARGO_PKG_VERSION"), " · Build ", env!("OXIRANYL_BUILD"));
mod provenance;
mod appearance;
mod cp17;
mod validation;
mod overlays;
mod bbb;
mod research_data;
mod bbb_panel;
mod bbb_reporting;
mod strain;
mod variant;
mod document;
mod reference_observations;
mod projects;
mod dialogs;
mod navigation;
mod shell;
mod picture;
mod recovery;
mod table;
mod pocket;
mod study;
mod compute;
mod dynamics;
mod density;
mod data;
mod chemistry;
mod jobs;
mod lab;
mod worksheet;
mod library;
mod mesh;
mod orientations;
mod render;
mod sterics;
mod smoke;
mod view;
#[cfg(test)]
mod ui_test;

use data::{read_mols, Data, Molecule};
use eframe::{
    egui::{self, Color32, RichText, Ui},
    egui_wgpu,
};
use jobs::{export, pick, report, save, Jobs};
use mesh::{list, vec3, Protein};
use serde_json::Value as J;
use std::sync::Arc;
use view::View;

const VALIDATION: &str = include_str!("../../docs/validation-summary.md");
const SYSTEMS: [&str; 5] = [
    "CP-17 · Tv20S · 8P0T",
    "Carfilzomib · Tv20S · 8P0T",
    "Imatinib · ABL · 1IEP",
    "CP-17 · Experimental",
    "Custom study",
];
const EDITS: [&str; 5] = ["parent", "minusC", "plusC", "plusO", "plusF"];
const TABS: [&str; 10] = [
    "Docking",
    "Workspace",
    "Properties",
    "Stoichiometry",
    "SAR",
    "BBB",
    "Validation",
    "Compute",
    "Dynamics",
    "My Projects",
];
const SAMPLE: &str = include_str!("../../chemflow/web/Aster-01.mol");
const INK: Color32 = Color32::from_rgb(29, 29, 31);

fn install_fonts(ctx: &egui::Context) -> bool {
    #[cfg(target_os = "macos")]
    let (text, display) = {
        use std::os::unix::ffi::OsStrExt;
        extern "C" {fn ox_system_font(out:*mut std::ffi::c_char,capacity:usize)->bool;}
        let mut path=[0u8;4096];
        // AppKit writes a bounded, null-terminated path on success.
        let found=unsafe{ox_system_font(path.as_mut_ptr().cast(),path.len())};
        let selected=std::ffi::CStr::from_bytes_until_nul(&path).ok()
            .filter(|_|found).and_then(|s|std::fs::read(std::ffi::OsStr::from_bytes(s.to_bytes())).ok());
        let Some(text) = selected.or_else(||std::fs::read("/System/Library/Fonts/SFNS.ttf").ok()) else {
            return false;
        };
        (text.clone(), text)
    };
    #[cfg(not(target_os = "macos"))]
    let (text, display) = {
        let Some(root) = std::env::var_os("SystemRoot") else {
            return false;
        };
        let dir = std::path::PathBuf::from(root).join("Fonts");
        let (Ok(text), Ok(display)) = (
            std::fs::read(dir.join("segoeui.ttf")),
            std::fs::read(dir.join("seguisb.ttf")),
        ) else {
            return false;
        };
        (text, display)
    };
    let mut fonts = egui::FontDefinitions::default();
    for (family, name, bytes) in [
        (egui::FontFamily::Proportional, "text", text),
        (egui::FontFamily::Name("display".into()), "display", display),
    ] {
        fonts
            .font_data
            .insert(name.into(), egui::FontData::from_owned(bytes).into());
        let mut fallback = fonts.families[&egui::FontFamily::Proportional].clone();
        fallback.insert(0, name.to_string());
        fonts.families.insert(family, fallback);
    }
    ctx.set_fonts(fonts);
    true
}
fn title(ui: &mut Ui, t: &str) {
    ui.add_space(8.);
    ui.label(RichText::new(t).strong().size(21.));
    ui.add_space(4.);
}
fn small(ui: &mut Ui, s: &str) {
    ui.label(
        RichText::new(s)
            .size(12.)
            .color(appearance::muted(ui.visuals().dark_mode)),
    );
}
fn num(v: &J) -> f64 {
    v.as_f64().unwrap_or_default()
}
fn primary_button(ui: &Ui, title: &'static str) -> egui::Button<'static> {
    let p=appearance::colors(ui);
    let (text,fill)=(p.canvas,p.ink);
    egui::Button::new(RichText::new(title).color(text).strong())
        .fill(fill)
        .corner_radius(appearance::CONTROL_RADIUS)
}

mod chart;
mod analysis_panel;

struct App {
    projects: projects::Projects,
    export_preview: Option<navigation::Export>,
    shell: shell::Shell,
    recovery:recovery::Recovery,
    dashboard: validation::Dashboard,
    editor: variant::Editor,
    strain: strain::Panel,
    bbb_pending: Option<(String,usize)>,
    bbb: J,
    bbb_section: usize,
    bbb_images: Vec<Option<egui::TextureHandle>>,
    bbb_error: Option<String>,
    document: document::Document,
    inspector: bool,
    sidebar: bool,
    studies_open: bool,
    pocket: pocket::Pocket,
    study: study::Wizard,
    ensemble:study::ensemble::Ensemble,
    reference: Option<study::Reference>,
    appearance: appearance::Appearance,
    display_font: bool,
    guide: bool,
    draft: usize,
    compare_parent: bool,
    cp_check: bool,
    d: Data,
    v: View,
    tab: usize,
    system: usize,
    pose: usize,
    trial: usize,
    edit: usize,
    site: usize,
    motion: dynamics::Motion,
    jobs: Jobs,
    library: library::Library,
    sterics: sterics::Inspector,
    source: String,
    file: String,
    file_error: Option<String>,
    records: Vec<Molecule>,
    record: usize,
    sheet: worksheet::Sheet,
    custom: Option<Arc<Protein>>,
    adapter: String,
    compute: String,
    verify: Option<std::sync::mpsc::Receiver<String>>,
    show_field: bool,
    iso: bool,
    cutoff: f32,
    stretch: bool,
    stretch_values: Option<((usize,usize), Vec<f32>)>,
    capture: Option<smoke::Capture>,
    heatmap: bool,
    scope: orientations::Scope,
    density: bool,
    show_selected: bool,
    cloud_opacity: f32,
    equilibrium: orientations::Equilibrium,
    grid_image: Option<(usize, usize, egui::TextureHandle)>,
    selected: Option<usize>,
}
impl App {
    fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let state = cc.wgpu_render_state.as_ref().expect("wgpu is required");
        let gpu = state.adapter.get_info();
        cc.egui_ctx.set_zoom_factor(navigation::initial_scale());
        let thermal = std::env::args_os().any(|s| s == "--show-thermal");
        let adapter = format!("{:?}  ·  {}", gpu.backend, gpu.name);
        let appearance = appearance::Appearance::new(&cc.egui_ctx);
        let capture=smoke::Capture::from_args();
        let replay=jobs::extended_reader() && std::env::args_os().any(|s|s=="--water-replay");
        let recovery=recovery::Recovery::new(capture.is_some()||replay);
        let mut shell=shell::Shell::new();
        appearance::install(&cc.egui_ctx,shell.still);
        let (sidebar,inspector)=recovery.layout(&mut shell);
        let mut v=View::new(render::Renderer::new(state));
        recovery.restore_display(&mut v);
        let mut app=Self {
            recovery,shell,
            projects: Default::default(),
            export_preview: None,
            dashboard: Default::default(),
            editor: Default::default(),
            strain: Default::default(),
            bbb_pending: None,
            bbb: J::Null,
            bbb_section: 0,
            bbb_images: Vec::new(),
            bbb_error: None,
            document: Default::default(),
            sidebar,
            studies_open: false,
            pocket: Default::default(),
            study: Default::default(),
            ensemble: Default::default(),
            reference: None,
            inspector,
            appearance,
            d: Data::new(),
            display_font: install_fonts(&cc.egui_ctx),
            guide: false,
            draft: 0,
            compare_parent: false,
            cp_check: false,
            v,
            tab: usize::from(std::env::args_os().any(|s| s == "--workspace")),
            system: if thermal { 2 } else if jobs::extended_reader() && std::env::args_os().any(|s| s == "--new-study") { 4 } else { 0 },
            pose: 0,
            trial: 0,
            edit: 0,
            site: 0,
            sterics: Default::default(),
            library: Default::default(),
            motion: Default::default(),
            jobs: Jobs {
                center: [134.782, 167.762, 171.667],
                size: 24.,
                slice: 27,
                ..Default::default()
            },
            source: SAMPLE.into(),
            file: "Aster-01.mol".into(),
            file_error: None,
            records: read_mols(SAMPLE).unwrap(),
            record: 0,
            sheet: worksheet::Sheet::default(),
            custom: None,
            adapter,
            compute: "Ready for a synthetic check".into(),
            verify: None,
            show_field: false,
            iso: false,
            cutoff: -0.5,
            stretch: false,
            stretch_values:None,
            capture,
            heatmap: thermal,
            scope: orientations::Scope::All,
            density: true,
            show_selected: true,
            cloud_opacity: 0.58,
            equilibrium: orientations::Equilibrium::default(),
            grid_image: None,
            selected: None,
        };
        if replay && app.capture.is_none(){app.tab=8; app.motion.replay_water(&mut app.jobs);}
        app
    }
    fn load(&mut self, name: String, text: String) {
        self.load_record(name,text,0)
    }
    fn load_record(&mut self,name:String,text:String,index:usize){
        match document::Prepared::parse(&name,&text,index,None,None){
            Ok(doc)=>self.install_document(name,text,index,doc),
            Err(e)=>self.open_error(e),
        }
    }
    fn open_error(&mut self, reason: String) {
        self.jobs.status = "Could not open file. The previous structure is still displayed.".into();
        self.file_error = Some(reason);
    }
    fn open_molecule(&mut self, path: Option<&std::path::Path>) {
        const LIMIT: u64 = 8 * 1024 * 1024;
        let result = match path {
            None => return pick(&["mol", "sdf", "cdxml"], LIMIT, |app, choice| match choice {
                Ok((name, text)) => app.request_file(name, text, 0),
                Err(e) => app.open_error(e),
            }),
            Some(p) => match p.extension().and_then(|s| s.to_str()) {
                Some(ext) if ext.eq_ignore_ascii_case("mol") || ext.eq_ignore_ascii_case("sdf") || ext.eq_ignore_ascii_case("cdxml") =>
                    jobs::read_text_file(p, LIMIT),
                _ => Err("Drop one MOL, SDF or CDXML file.".into()),
            },
        };
        match result {
            Ok((name, text)) => self.request_file(name, text, 0),
            Err(e) => self.open_error(e),
        }
    }
    fn files(&mut self, ui: &mut Ui) {
        ui.add_enabled_ui(!self.jobs.busy(), |ui| {
            let open = if self.tab == 1 {
                primary_button(ui, "Open structure…")
            } else {
                egui::Button::new("Open structure…")
            };
            if ui.add(open).on_hover_text("Choose a local MOL, SDF or CDXML file").clicked() {
                self.open_molecule(None);
                ui.ctx().request_repaint();
            }
            small(ui, if jobs::extended_reader() {"MOL / SDF · V2000 / V3000 · CDXML · UTF-8 · 8 MiB"} else {"MOL / SDF · V2000 · UTF-8 · 8 MiB"});
            small(ui, if cfg!(target_os = "macos") { "Drop a file here or press ⌘O." } else { "Drop a file here or press Ctrl+O." });
            if let Some(reason) = &self.file_error {
                ui.colored_label(appearance::error(ui.visuals().dark_mode),
                    format!("Could not open file. {reason}\nStill showing {}", self.file));
            }
            ui.horizontal_wrapped(|ui| {
                if ui.button("Aster-01").clicked() {
                    self.request_file("Aster-01.mol".into(), SAMPLE.into(), 0)
                }
                if ui.button("Benzoic acid").clicked() {
                    self.request_file(
                        "Benzoic-acid.mol".into(),
                        include_str!("../../chemflow/web/Benzoic-acid.mol").into(), 0,
                    )
                }
            });
            ui.strong(&self.file);
            ui.horizontal_wrapped(|ui| {
                if ui.button("My Projects…").on_hover_text("Register the active record in a local project").clicked() {
                    self.projects.compounds();
                    self.destination(14);
                }
                if self.file_error.is_none() && !self.editor.active() {
                    let next = match self.tab {
                        1 => Some(("Properties", 2)),
                        2 => Some(("View structure", 1)),
                        _ => None,
                    };
                    if let Some((label, tab)) = next {
                        if ui.button(label).on_hover_text("Keep the same file and selected record").clicked() {
                            self.destination(tab);
                        }
                    }
                }
            });
            self.document_info(ui);
            if self.records.len() > 1 {
                let old = self.record;
                ui.label("Record");
                appearance::dropdown(ui, "record", 125., (self.record + 1).to_string(), |ui| {
                        for (i, m) in self.records.iter().enumerate() {
                            ui.selectable_value(
                                &mut self.record,
                                i,
                                format!("{}   {}", i + 1, m.name),
                            );
                        }
                    });
                if self.record != old && !self.document_is_legacy() {
                    let selected = self.record;
                    self.record = old;
                    self.request_file(self.file.clone(), self.source.clone(), selected);
                } else if self.record != old {
                    self.bbb = J::Null;
                    self.bbb_images.clear();
                    self.bbb_error = None;
                    self.selected = None;
                    self.shell.reset_workspace()
                }
            }
        });
    }
    fn workspace(&mut self, ui: &mut Ui) {
        title(ui, "Structure");
        self.files(ui);
        self.edit_panel(ui);
        let m = &self.records[self.record];
        ui.label(format!(
            "{} atoms   ·   {} {}",
            m.xyz.len(),
            m.bonds.len(), if m.bonds.len()==1 {"bond"} else {"bonds"}
        ));
        small(
            ui,
            if self.editor.active() {
                "The table and inspection tools below use the source file. Apply the copy to inspect it."
            } else if self.document.generated_points().is_some() {
                "Table follows the generated conformer. Inspection and ZIP use the original file."
            } else {
                "Source coordinates only. Check stereochemistry and units against the drawing."
            },
        );
        ui.add_enabled_ui(!self.jobs.busy(), |ui| {
            if ui.button("Inspect file").clicked() {
                self.jobs.file("report", &self.file, &self.source)
            }
            if ui.button("Save inspection ZIP").clicked() {
                self.jobs.file("bundle", &self.file, &self.source)
            }
        });
        if !self.jobs.report.is_null() {
            ui.collapsing("Layout report", |ui| report(ui, &self.jobs.report));
        }
        ui.collapsing("Source", |ui| {
            egui::ScrollArea::both().max_height(230.).show(ui,|ui| {
                ui.add(egui::Label::new(RichText::new(&self.source).monospace()).extend());
            });
        });
        let generated = if self.editor.active() { None } else { self.document.generated_points() };
        let basis = if generated.is_some() { "Generated 3D · Å" } else { "Source coordinates" };
        ui.strong(format!("{basis}   ·   Record {}", self.record + 1));
        let mut reveal = false;
        egui::ScrollArea::horizontal().id_salt("coordinate columns").show(ui, |ui| {
            egui::Grid::new("coords").striped(true).show(ui, |ui| {
                for s in ["Atom", "X", "Y", "Z"] {
                    ui.strong(s);
                }
                ui.end_row();
                for (i, p) in generated.unwrap_or(&m.xyz).iter().enumerate() {
                    if ui
                        .add_enabled(!self.editor.active() && !self.jobs.busy(), egui::SelectableLabel::new(
                            self.selected == Some(i),
                            format!("{} {}", i + 1, m.symbols[i]),
                        ))
                        .clicked()
                    {
                        self.editor.select(&m.symbols[i]);
                        reveal = true;
                        self.selected = if self.selected == Some(i) {
                            None
                        } else {
                            Some(i)
                        }
                    }
                    for x in p.to_array() {
                        ui.monospace(format!("{x:.2}"));
                    }
                    ui.end_row();
                }
            });
        });
        if reveal {
            self.document.reveal_coordinates();
        }
    }
    fn header(&mut self, ctx: &egui::Context) {
        self.navigation(ctx);
        self.study_links(ctx);
        if self.tab != 0 {
            return;
        }
        egui::TopBottomPanel::top("study-heading")
            .frame(egui::Frame::new().fill(ctx.style().visuals.panel_fill)
                .inner_margin(egui::Margin { left: 16, right: 16, top: 8, bottom: 8 }))
            .show(ctx, |ui| {
                let old = self.system;
                let ready = self.study.page == 4 && self.jobs.custom["action"] == "dock";
                if study_heading(ui, &mut self.system, ready, self.display_font) {
                    if old==self.system {self.begin_export();}
                }
                if old!=self.system { self.changed_docking_system(); }
            });
    }
    fn return_to_custom_study(&mut self) {
        self.tab=0;
        self.studies_open=false;
        if self.system!=4 {
            self.system=4;
            self.changed_docking_system();
        }
        self.inspector=true;
    }
    fn changed_docking_system(&mut self) {
        self.heatmap=false;
        self.cp_check=false;
        if self.system==4 {
            self.pocket.active=false;
            self.inspector=true;
            self.study.approved=false;
        }
        self.sterics.clear_selection();
        self.scope=orientations::Scope::All;
        self.pose=0;
        self.trial=0;
        self.v.reset();
        self.v.overlay=false;
        self.show_field=false;
        self.jobs.confirmed=false;
        if !self.jobs.busy(){self.jobs.status.clear()}
    }
    fn dock_controls(&mut self, ui: &mut Ui) {
        if self.v.stack.comparison.open {
            ui.horizontal_wrapped(|ui|{
                ui.heading("Compare contacts");
                if ui.button("Done").clicked(){ self.v.stack.close_comparison(); }
            });
        }
        if self.v.stack.comparison.open && !self.jobs.busy() && !(self.system==4 && self.study.preview.active()) {
            let count=match self.system{
                0=>list(&self.d.cp["variants"][EDITS[self.edit]]["runs"]).len(),
                1=>list(&self.d.cf["poses"]).len(),
                2=>list(&self.d.abl["results"]["runs"][self.trial]["poses"]).len(),
                4 if self.study.page==4=>list(&self.jobs.custom["poses"]).len(),
                _=>0
            };
            if count>1{
                ui.horizontal_wrapped(|ui|{
                    if ui.add_enabled(self.pose>0,egui::Button::new("‹")).on_hover_text("Previous pose B").clicked(){self.pose-=1;}
                    ui.label(format!("Pose B   ·   {} of {count}",self.pose+1));
                    if ui.add_enabled(self.pose+1<count,egui::Button::new("›")).on_hover_text("Next pose B").clicked(){self.pose+=1;}
                });
            }
        }
        if self.system<4 && self.system!=2 {
            small(ui,"Saved example · ligand connectivity only. Bond orders and hybridization unavailable.");
        }
        self.v.stack.inspector(ui,&mut self.jobs.status);
        if self.system == 4 {
            if jobs::extended_reader() || (self.study.page==2 && self.capture.as_ref().is_some_and(|c| c.contacts)) {
                self.study_panel(ui);
                return;
            }
            self.jobs.form(ui, "dock");
            if self.custom.is_some() {
                let r = &self.jobs.custom;
                if r["action"] == "dock" {
                    pose_rows(ui, list(&r["poses"]), &mut self.pose, None);
                }
                small(
                    ui,
                    "Last completed custom study. Export before running another.",
                );
            }
            return;
        }
        if self.pocket.active {
            self.pocket.controls(ui, &self.d.catalogs[usize::from(self.system==2)], &mut self.v, self.system);
            ui.separator();
            ui.heading("Saved pose");
        }
        let mut reference = None;
        if self.system <= 2 {
            ui.horizontal_wrapped(|ui| {
                let parent = self.system == 0 && self.edit == 0;
                if ui.selectable_label(!self.heatmap && !(parent && self.cp_check), "Pose list").clicked() {
                    self.heatmap = false;
                    self.cp_check = false;
                }
                if ui.selectable_value(&mut self.heatmap, true, "Pose heatmap").clicked() {
                    self.pocket.active = false;
                    self.cp_check = false;
                }
                if parent && ui.selectable_label(self.cp_check, "PyMOL check").clicked() {
                    self.heatmap = false;
                    self.cp_check = true;
                    self.v.overlay = true;
                    self.compare_parent = false;
                }
            });
            if self.system == 0 && self.edit == 0 && self.cp_check && !self.heatmap {
                cp17::show(ui, &self.d.cp, &self.d.tv, &mut self.pose, &mut self.v.overlay, &mut self.jobs.status);
                return;
            }
            if self.heatmap {
                let rows = orientations::rows(&self.d, self.system, EDITS[self.edit]);
                ui.horizontal_wrapped(|ui| {
                    ui.selectable_value(&mut self.density, true, "Density cloud");
                    ui.selectable_value(&mut self.density, false, "Pose sticks");
                });
                ui.horizontal_wrapped(|ui| {
                    use orientations::Scope;
                    ui.selectable_value(&mut self.scope, Scope::All, "All poses");
                    if self.system == 2 {
                        let label = if self.density { "Run leaders" } else { "Leaders + selection" };
                        ui.selectable_value(&mut self.scope, Scope::Leaders, label);
                    }
                    ui.selectable_value(&mut self.scope, Scope::Single, "Selection only");
                });
                if self.density {
                    ui.checkbox(&mut self.show_selected, "Selected pose");
                    self.v.camera.cloud_controls(ui,&mut self.cloud_opacity);
                    small(ui, "Overlap does not measure binding probability.");
                } else {
                    small(ui, "Thick sticks show the selection. Pink marks the optional reference.");
                }
                orientations::show(ui, &rows, &mut self.trial, &mut self.pose);
                if self.density {
                    let count = match self.scope {
                        orientations::Scope::All => rows.iter().map(|r| r.len()).sum(),
                        orientations::Scope::Leaders => rows.len(),
                        orientations::Scope::Single => 1,
                    };
                    ui.label(format!("Cloud · {count} pose{}", if count == 1 { "" } else { "s" }));
                    if self.scope == orientations::Scope::Leaders && self.pose != 0 {
                        small(ui, "The selected pose is outside the run-leader cloud.");
                    }
                }
                self.equilibrium.show(ui);
                ui.separator();
            }
        }
        match self.system {
            0 => {
                ui.heading("Pose comparison");
                small(ui, "β5   ·   Chain L   ·   Top pose per search");
                let v = &self.d.cp["variants"][EDITS[self.edit]];
                ui.label(v["formula"].as_str().unwrap());
                if !self.heatmap {
                    pose_rows(ui, list(&v["runs"]), &mut self.pose, Some("RMSD"));
                }
                if self.edit == 0 {
                    self.compare_parent = false;
                    ui.checkbox(&mut self.v.overlay, "Overlay deposited X5C");
                } else {
                    ui.checkbox(&mut self.v.overlay, "Show comparison");
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Compare with");
                        let target = if self.compare_parent { "Original CP-17" } else { "8P0T · bound" };
                        appearance::dropdown(ui, "comparison", 153., target, |ui| {
                            ui.selectable_value(&mut self.compare_parent, false, "8P0T · bound");
                            ui.selectable_value(&mut self.compare_parent, true, "Original CP-17");
                        });
                    });
                }
                ui.collapsing("Edit molecule", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        for (i, text) in ["Parent", "− C", "+ C", "+ O", "+ F"].iter().enumerate()
                        {
                            ui.selectable_value(&mut self.draft, i, *text);
                        }
                    });
                    ui.label(
                        self.d.cp["variants"][EDITS[self.draft]]["formula"]
                            .as_str()
                            .unwrap(),
                    );
                    small(
                        ui,
                        "Preview a terminal edit. Accept loads its three saved searches.",
                    );
                    ui.horizontal(|ui| {
                        if ui.button("Restore CP-17").clicked() {
                            self.draft = 0;
                            self.edit = 0;
                            self.pose = 0
                        }
                        if ui
                            .add_enabled(self.draft != self.edit, egui::Button::new("Accept edit"))
                            .clicked()
                        {
                            self.edit = self.draft;
                            self.pose = 0
                        }
                    });
                });
                small(ui,"The saved noncovalent search omitted catalytic Thr1. Covalent recovery is unassessed.");
                if ui.button("Review CP-17 identity…").clicked() {
                    self.dashboard.open_cp();
                    self.tab=6;
                }
            }
            1 => {
                ui.heading("Pose geometry");
                small(ui, "8P0T   /   Tv20S β5   /   Chain L");
                let cf = &self.d.cf;
                if !self.heatmap {
                    pose_rows(ui, list(&cf["poses"]), &mut self.pose, None);
                }
                ui.strong("Prereaction distance check");
                let mol = self.d.cf_pose(self.pose);
                for ((a, b), label) in mol
                    .guides
                    .iter()
                    .zip(["Ketone C to O47", "Epoxide Cβ to N53"])
                {
                    let dist = a.distance(*b);
                    ui.label(format!("{label}    {dist:.2} Å"));
                    if dist < 1. {
                        ui.colored_label(appearance::error(ui.visuals().dark_mode), "Severe overlap with the reference");
                    }
                }
                ui.add_enabled(self.v.style != 2, egui::Checkbox::new(&mut self.v.guides, "Show distance guides"));
                ui.checkbox(&mut self.v.overlay, "Overlay CP-17 adduct");
                small(ui,"Dashes measure distances to reacted Thr1 positions from CP-17. No covalent product was predicted.");
            }
            2 => {
                ui.heading("Search results");
                small(ui, "ABL kinase   /   1IEP   /   Chain A");
                ui.collapsing("Why imatinib?",|ui|{
                    ui.label("This noncovalent example includes a crystal pose and repeated searches. Compare pose RMSD and contact recall with the Vina rank.");
                    small(ui,"A redocking demonstration cannot establish affinity or validate a proteasome workflow. The CP-17 adduct has unresolved chemistry.");
                });
                let abl = &self.d.abl["results"];
                let runs = list(&abl["runs"]);
                if !self.heatmap {
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing.x=4.;
                        ui.spacing_mut().button_padding.x=6.;
                        for (i, _) in runs.iter().enumerate() {
                            if ui
                                .selectable_value(&mut self.trial, i, format!("Run {}", i + 1))
                                .changed()
                            {
                                self.pose = 0
                            }
                        }
                    });
                    pose_rows(ui, list(&runs[self.trial]["poses"]), &mut self.pose, Some("RMSD"));
                }
                let poses = list(&runs[self.trial]["poses"]);
                ui.label(format!(
                    "Contact recall   {:.1}%",
                    num(&poses[self.pose]["recall"]) * 100.
                ));
                if !self.heatmap {
                    ui.collapsing("Ranked vs best sampled",|ui|{
                        small(ui,"Heavy-atom RMSD to crystal in Å. Best sampled uses the reference after docking. Seeds here belong to docking.");
                        let rows=runs.iter().enumerate().map(|(k,run)|vec![(k+1).to_string(),run["seed"].to_string(),format!("{:.2}",num(&run["poses"][0]["rmsd"])), format!("{:.2}",num(&run["best_rmsd"]))]).collect::<Vec<_>>();
                        table::show(ui,"recovery",&["Run","Seed","Rank 1","Best"],&rows,None);
                    });
                    let mol=Molecule::from(abl,&poses[self.pose]["xyz"]);
                    mol.inspect_topology(ui);
                    let key=format!("1iep/{}/{}",self.trial,self.pose);
                    if let Some(mut job)=self.strain.controls(ui,&key,self.pose,&mut self.jobs,&mut self.v.revision){
                        job["trial"]=self.trial.into();self.jobs.submit(job);
                    }
                }
                if self.v.style == 2 {
                    small(ui, "Switch to Surface or Ribbons to inspect steric overlaps.");
                } else if self.heatmap && self.density && !self.show_selected {
                    small(ui, "Enable Selected pose to inspect steric overlaps.");
                } else if !self.heatmap && self.show_field && !self.iso {
                    small(ui, "Turn off the probe slice to inspect steric overlaps in 3D.");
                } else {
                    self.sterics.show(ui, &self.d, (self.trial, self.pose), &mut self.jobs.status);
                }
                ui.checkbox(&mut self.v.overlay, "Overlay crystal ligand");
                if !self.heatmap {
                    ui.checkbox(&mut self.stretch, "MMFF94 bond stretch");
                }
                if self.stretch && !self.heatmap {
                    small(ui,"Active pose · MMFF94 stretch per link, in kcal/mol. Teal 0, violet 1.5, red ≥3. This overlay uses the saved geometry and parameters. It does not optimize the pose or measure affinity.");
                } else if self.stretch {
                    small(ui,"Score colors are active. Return to Pose list for MMFF94 stretch.");
                }
                if !self.heatmap {
                    let tools=jobs::worker(self.jobs.project.clone());
                    ui.add_enabled(tools.is_ok() || self.show_field, egui::Checkbox::new(&mut self.show_field,"Vina probe field"))
                        .on_disabled_hover_text(tools.err().unwrap_or_default());
                }
                if self.show_field && !self.heatmap {
                    ui.checkbox(&mut self.iso, "3D isosurface");
                    ui.horizontal_wrapped(|ui|{for (k,s) in jobs::PROBES.iter().enumerate(){
            if ui.add_enabled(!self.jobs.busy(),egui::Button::new(*s)).clicked(){
               self.jobs.probe=k;self.jobs.grid.clear();self.grid_image=None;
               self.jobs.submit(serde_json::json!({"action":"grid","run":self.d.abl["run"],"probe":s}));
            }
          }});
                    if self.iso {
                        ui.add(
                            egui::Slider::new(&mut self.cutoff, -1.2..=-0.05)
                                .step_by(0.01)
                                .text("kcal/mol"),
                        );
                        small(
                            ui,
                            "Teal encloses favorable probe samples. The ligand stays in front.",
                        );
                    } else {
                        ui.add(egui::Slider::new(&mut self.jobs.slice, 0..=54).text("X slice"));
                    }
                }
                self.jobs.pilot(ui, "docking");
            }
            _ => {
                ui.heading("Deposited adduct");
                ui.horizontal_wrapped(|ui| {
                    for (i, s) in ["L / DA · β5", "Z / FA · β5", "I / CA · β2", "W / EA · β2"].iter().enumerate()
                    {
                        if ui.selectable_value(&mut self.site, i, *s).changed() {
                            self.v.reset()
                        }
                    }
                });
                let r = self.d.reference(["L", "Z", "I", "W"][self.site]);
                small(ui, "8P0T   /   X5C   /   2.65 Å cryo-EM model");
                small(ui,"Author / label chain IDs · Inspection only. The deposited adduct is not a free receptor.");
                for (&[i, j], label) in r.highlights.iter().zip(["C45 – O47", "C54 – N53"]) {
                    ui.label(format!("{label}    {:.2} Å", r.xyz[i].distance(r.xyz[j])));
                }
                ui.add_enabled(self.v.style != 2, egui::Checkbox::new(&mut self.v.guides, "Highlight covalent bonds"));
                small(ui,"Violet bonds follow the deposited ring. X5C has an unresolved element mismatch with CP-17 plus threonine. Covalent validation is on hold.");
            }
        };
        ui.add_space(4.);
        if self.system != 2 {
            let s = self.d.site(if self.system == 3 {
                ["L", "Z", "I", "W"][self.site]
            } else {
                "L"
            });
            reference = Some(s);
        }
        if let Some(s) = reference {
            if self.system == 0 || self.system == 1 || self.system == 3 {
                let m = match self.system {
                    0 => {
                        let v = &self.d.cp["variants"][EDITS[self.edit]];
                        Molecule::from(v, &v["runs"][self.pose]["xyz"])
                    }
                    1 => self.d.cf_pose(self.pose),
                    _ => self.d.reference(s["chain"].as_str().unwrap()),
                };
                ui.collapsing("Nearby residues · PDB label numbers",|ui|{
           let mut contacts=vec![];
           let residues=if self.system==3{&s["residues"]}else{&self.d.cp["residues"]};
           for r in list(residues){
              let mut dist=f32::INFINITY;
              for a in r["atoms"].as_object().unwrap().values(){let p=vec3(a);for b in &m.xyz{dist=dist.min(p.distance(*b))}}
              if dist<=4.{contacts.push((dist,format!("{}   {} {}",r["chain"].as_str().unwrap(),r["code"].as_str().unwrap(),r["number"])))}
           }
           contacts.sort_by(|a,b|a.0.total_cmp(&b.0));
           for (dist,name) in contacts{ui.label(format!("{name}    {dist:.2} Å"));}
           small(ui,"Within 4 Å in the saved pocket subset. Proximity alone does not identify a bond.");
        });
            }
        }
    }
    fn inspector_contents(&mut self, ui:&mut Ui){
                    let layers = self.tab == 0 && self.v.layers_open && self.v.style != 2
                        && (self.system != 4 || self.custom.is_some())
                        && !(self.system == 2 && !self.heatmap && self.show_field && !self.iso);
                    let mut scroll = egui::ScrollArea::vertical()
                        .id_salt(("inspector", self.tab, self.system, self.pocket.active, self.study.page, layers,self.v.stack.comparison.open));
                    if layers && std::mem::take(&mut self.v.reveal_layers) {
                        scroll = scroll.vertical_scroll_offset(0.);
                    }
                    scroll.show(ui, |ui| {
                            egui::Frame::new().inner_margin(4).show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                if layers {
                                    let previous_display=self.v.display();
                                    ui.horizontal(|ui| {
                                        ui.heading("Protein layers");
                                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                            if ui.button("Done").clicked() { self.v.layers_open = false; }
                                        });
                                    });
                                    if self.system!=4 || self.study.page==4 && !list(&self.jobs.custom["poses"]).is_empty(){
                                        self.v.wire_controls(ui,&mut self.pocket);
                                    }
                                    if self.v.style!=4 && self.pocket.active && self.pocket.isolate {
                                        if ui.button("Show protein layers").clicked() {
                                            self.pocket.show_protein();
                                        }
                                    } else if self.v.style!=4 {
                                        let style = if self.v.backbone_fallback() {
                                            small(ui,"No continuous backbone in this view. Showing the surface instead.");
                                            0
                                        } else { self.v.style };
                                        self.v.camera.layers(ui, style, self.v.full, self.v.ligand_depths);
                                    }
                                    if previous_display!=self.v.display(){self.v.preferred=self.v.display();}
                                    ui.separator();
                                }
                                match self.tab {
                                    0 => self.dock_controls(ui),
                                    1 => self.workspace(ui),
                                    5 => self.bbb_inspector(ui),
                                    _ => {
                                        let kind = "sar";
                                        self.jobs.form(ui, kind);
                                        if self.jobs.predictions[kind]["action"] == kind {
                                            export(
                                                ui,
                                                &self.jobs.predictions[kind],
                                                "result.json",
                                                &mut self.jobs.status,
                                            );
                                            report(ui, &self.jobs.predictions[kind]);
                                        }

                                    }
                                }
                            });
                        });
    }
    fn toggle_labels(&mut self) {
        self.pocket.active=!self.pocket.active;
        if self.pocket.active {
            self.heatmap=false;self.show_field=false;
            if self.v.style==2 {self.v.style=0;}
        }
    }
    fn scene(&mut self, ui: &mut Ui) {
        if self.tab == 1 {
            let framing=(self.v.focus,self.v.full);
            std::mem::swap(&mut self.shell.workspace, &mut self.v.camera);
            self.show_document(ui);
            std::mem::swap(&mut self.shell.workspace, &mut self.v.camera);
            (self.v.focus,self.v.full)=framing;
            return;
        }
        if self.system == 2 && !self.heatmap && self.show_field && !self.iso {
            if self.jobs.grid.len() != 55 * 55 * 55 {
                ui.label("Select a probe to load its verified local map.");
                return;
            }
            let x = self.jobs.slice;
            if self
                .grid_image
                .as_ref()
                .is_none_or(|a| a.0 != x || a.1 != self.jobs.probe)
            {
                let mut rgb = Vec::new();
                let stops = [
                    (-1.2, [14., 155., 154.]),
                    (-0.2, [74., 116., 199.]),
                    (0., [240., 244., 250.]),
                    (2., [245., 166., 117.]),
                    (15., [174., 44., 78.]),
                ];
                for z in (0..55).rev() {
                    for y in 0..55 {
                        let v = self.jobs.grid[x + 55 * (y + 55 * z)].clamp(-1.2, 15.);
                        let pair = stops.windows(2).find(|p| v <= p[1].0).unwrap();
                        let t = (v - pair[0].0) / (pair[1].0 - pair[0].0);
                        for k in 0..3 {
                            rgb.push((pair[0].1[k] * (1. - t) + pair[1].1[k] * t) as u8)
                        }
                    }
                }
                let im = egui::ColorImage::from_rgb([55, 55], &rgb);
                self.grid_image = Some((
                    x,
                    self.jobs.probe,
                    ui.ctx()
                        .load_texture("map", im, egui::TextureOptions::LINEAR),
                ));
            }
            title(ui, "Vina probe field");
            ui.label(format!("{}    YZ slice at X = {:.3} Å    ·    Teal −1.2   /   White 0   /   Red ≥15 kcal/mol",jobs::PROBES[self.jobs.probe],num(&self.d.abl["results"]["grid_center"][0])+(x as f64-27.)*0.375));
            let size = ui.available_size().min_elem().max(1.);
            ui.centered_and_justified(|ui| {
                ui.image((self.grid_image.as_ref().unwrap().2.id(), egui::Vec2::splat(size)));
            });
            return;
        }
        let mut model = self.d.structures[usize::from(self.system == 2)].clone();
        let mut center = vec3(&self.d.cp["box"]["center"]);
        let mut overlay = None;
        let mut focus = None;
        let mut radius = 12.5;
        let mut m = match self.system {
            0 | 1 | 3 => {
                let chain = if self.system == 3 {
                    ["L", "Z", "I", "W"][self.site]
                } else {
                    "L"
                };
                let r = self.d.reference(chain);
                focus = Some((r.xyz[self.d.atom_id("N53")] + r.xyz[self.d.atom_id("O47")]) * 0.5);
                if self.system == 3 {
                    center = r.bounds().0;
                    r
                } else {
                    overlay = Some(if self.system == 0 && self.edit != 0 && self.compare_parent {
                        let v = &self.d.cp["variants"][EDITS[self.edit]];
                        let parent = &self.d.cp["variants"]["parent"];
                        let matched = list(&parent["runs"])
                            .iter()
                            .find(|p| p["seed"] == v["runs"][self.pose]["seed"])
                            .unwrap();
                        Molecule::from(parent, &matched["xyz"])
                    } else {
                        r
                    });
                    if self.system == 1 {
                        self.d.cf_pose(self.pose)
                    } else {
                        let v = &self.d.cp["variants"][EDITS[self.edit]];
                        Molecule::from(v, &v["runs"][self.pose]["xyz"])
                    }
                }
            }
            2 => {
                let v = &self.d.abl["results"];
                center = vec3(&v["grid_center"]);
                overlay = Some(Molecule::from(v, &v["reference"]));
                self.v.field(
                    if !self.heatmap && self.show_field && self.iso {
                        &self.jobs.grid
                    } else {
                        &[]
                    },
                    self.jobs.probe,
                    center,
                    self.cutoff,
                );
                let mut ligand =
                    Molecule::from(v, &v["runs"][self.trial]["poses"][self.pose]["xyz"]);
                if self.v.style != 2 { ligand.marker = self.sterics.marker((self.trial, self.pose), &self.d); }
                if self.stretch && !self.heatmap {
                    let pose=(self.trial,self.pose);
                    if self.stretch_values.as_ref().is_none_or(|(id,_)|*id!=pose) {
                        self.stretch_values=Some((pose,ligand.stretch_penalties(&v["bonds"])));
                    }
                    if let Some((_,values))=&self.stretch_values {ligand.stretch.clone_from(values);}
                }
                if !self.heatmap {self.strain.paint(&format!("1iep/{}/{}",self.trial,self.pose),&mut ligand,!self.stretch);}
                ligand
            }
            _ => {
                let Some(p) = &self.custom else {
                    if jobs::extended_reader(){self.study_start(ui);return;}
                    title(ui, "New study");
                    ui.label("Select a public receptor or import a fitted PDB or mmCIF model. Preview the protein here before docking.");
                    ui.label("Docking needs a reviewed rigid PDBQT in the same coordinate frame.");
                    return;
                };
                model = p.clone();
                if self.jobs.custom["action"] == "structure" || list(&self.jobs.custom["poses"]).is_empty() {
                    if let Some(chain) = self.study.chain_preview() {
                        model = chain.clone();
                        center = model.center;
                        radius = model.extent.max(1.);
                    } else if self.study.page>=2 {
                        center=glam::Vec3::from_array(self.jobs.center);
                        radius=if self.study.page == 2 {22.} else {self.jobs.size*0.96};
                    } else {
                        center=model.center;
                        radius=model.extent.max(1.);
                    }
                    Molecule::default()
                } else {
                    center = vec3(&self.jobs.custom["center"]);
                    radius = num(&self.jobs.custom["size"]) as f32 * 0.7;
                    overlay=self.reference.as_ref().and_then(|r|r.overlay(&self.jobs.custom)).cloned();
                    let mut mol=Molecule::pose(&self.jobs.custom,self.pose);
                    if !self.study.preview.active(){
                        let key=format!("{}/{}",self.jobs.custom["archiveSHA256"].as_str().unwrap_or_default(),self.pose);
                        self.strain.paint(&key,&mut mol,true);
                    }
                    mol
                }
            }
        };
        if self.system==4 && self.study.preview.active() && self.study.preview.preview["pose"]!=self.pose {
            self.study.preview.clear();
        }
        let preview=self.system==4 && self.study.page==4 && self.study.preview.active();
        let selecting=self.system==4 && self.study.page==4 && self.study.edit_visible && (self.inspector || self.shell.right_open()) && !preview && !self.jobs.busy();
        self.v.pick_pose=selecting && self.v.style==2;
        self.v.pick_site=self.system==4 && self.study.page==2 && (self.inspector || self.shell.right_open()) && !self.jobs.busy();
        #[cfg(target_os="macos")]
        {
            self.v.site_marker=if self.system==4 && (self.inspector || self.shell.right_open()) && self.tab==0 {
                self.study.site_marker(&self.jobs.custom)
            }else{None};
            self.v.pick_site=study::SiteMarker::allow_site_edits(self.v.site_marker.as_ref(),self.v.pick_site);
        }
        self.v.box_resize=None;
        if self.v.pick_site { self.v.picked=None; }
        if selecting {
            if let Some(&point)=m.xyz.get(self.study.edit_atom){ m.marker=Some((point,point)); }
        }
        if preview {
            self.study.preview.trace(ui,&mut m);
        }
        self.v.stack.activate(overlays::Frame::key(self.system,self.site,&self.jobs.custom));
        if m.xyz.is_empty() || self.shell.presenting {self.v.stack.comparison.clear();}
        if !self.shell.presenting && !m.xyz.is_empty(){
            ui.horizontal_wrapped(|ui|{
                if self.system!=4 && ui.selectable_label(self.pocket.active,"Pocket labels").on_hover_text("Inspect nearby residues and measure saved coordinates").clicked() {
                    self.toggle_labels();
                }
                if self.system!=4 && self.pocket.active && !self.pocket.residues_hidden() {
                    self.pocket.measure_picker(ui);
                }
                if matches!(self.system,0|1|2) || self.system==4&&self.study.page==4&&!preview {
                    self.shell.layout.toggle(ui);
                }
                let label=match self.system {
                    0 => format!("CP-17 · {} · seed {}",EDITS[self.edit],self.d.cp["variants"][EDITS[self.edit]]["runs"][self.pose]["seed"]),
                    1 => format!("Carfilzomib · pose {}",self.pose+1),
                    2 => format!("Imatinib · run {} · pose {}",self.trial+1,self.pose+1),
                    3 => "Experimental X5C · L".into(),
                    _ if self.jobs.custom["poses"][self.pose]["run"].is_number() => {
                        let x=&self.jobs.custom["poses"][self.pose];
                        format!("{} · run {} · rank {}",self.jobs.custom["formula"].as_str().unwrap_or("Study"),x["run"],x["rank"])
                    }
                    _ => format!("{} · pose {}",self.jobs.custom["formula"].as_str().unwrap_or("Study"),self.pose+1),
                };
                if !preview && matches!(self.system,2|4) && jobs::extended_reader() {
                    if self.system==2 || self.jobs.custom["poses"][self.pose]["rank"].is_number() {
                        let ready=!self.jobs.busy() && self.motion.solvent.available() && !self.motion.refine.in_progress();
                        self.motion.solvent.dock_buttons(ui,ready,self.system,self.trial,self.pose,&self.jobs.custom);
                    }
                    let cat=if self.system==2 {Some(&self.d.catalogs[1])}else{self.study.catalog.as_ref()};
                    if let Some(cat)=cat {
                        if ui.add_enabled(!self.jobs.busy()&&!self.motion.refine.in_progress(),egui::Button::new("Refine pose"))
                            .on_hover_text("Open the full pose and live contacts. Replaces the current refinement workspace. Original study is preserved.").clicked(){
                            match cat.pose_snapshot(&m,&label) {
                                Ok(mut doc)=>{
                                    doc["topology"]["poseEvidence"]=if self.system==2{
                                        let v=&self.d.abl["results"];
                                        serde_json::json!({"score":v["runs"][self.trial]["poses"][self.pose]["score"],"reference":v["reference"],"maps":[],"protein":self.d.abl_sha,"abl":[self.trial+1,self.pose+1]})
                                    }else{
                                        let study=&self.jobs.custom;
                                        serde_json::json!({"score":study["poses"][self.pose]["score"],"reference":study["review"]["reference"]["xyz"],"maps":study["review"]["permutations"],"output":study["outputSHA256"]})
                                    };
                                    self.motion.refine.dock(doc,&self.v.camera);
                                    self.motion.refine.display_protein(model.clone());
                                    self.motion.page=4;self.tab=8;
                                },
                                Err(e)=>self.jobs.status=e,
                            }
                        }
                    }
                }
                if !m.stretch.is_empty() {
                    ui.label("MMFF94 · active bond colors").on_hover_text("Bond stretch overrides the active pose tint. Reference and interaction colors stay separate.");
                }
                if !preview {
                    let e = if self.system == 4 {
                        pocket::compare::Evidence::for_pose(label, Some(&self.jobs.custom), self.pose)
                    } else {
                        pocket::compare::Evidence::builtin(label, self.system, self.edit)
                    };
                    self.v.stack.controls(ui,&e,&m);
                    if self.v.stack.compare_button(ui,&e,&m){
                        self.inspector=true;
                        self.v.layers_open=false;
                    }
                    let catalog=if self.system==4 {self.study.catalog.as_ref()}else{Some(&self.d.catalogs[usize::from(self.system==2)])};
                    self.v.stack.refresh(catalog,&m,e);
                }else{self.v.stack.comparison.clear();}
            });
        }
        if !self.shell.presenting {
            self.v.toolbar(ui, focus.is_some(), !m.xyz.is_empty(), &mut self.pocket, &mut self.inspector);
        }
        let custom_result=self.system==4 && self.study.page==4 && !list(&self.jobs.custom["poses"]).is_empty();
        self.v.search_box=if self.system==4 && self.study.chain_preview().is_none() && self.study.box_visible && matches!(self.study.page,2|3){
            Some((glam::Vec3::from_array(self.jobs.center),self.jobs.size))
        } else {None};
        let comparison = if custom_result && self.study.cloud {
            Some(orientations::Comparison {
                rows:vec![list(&self.jobs.custom["poses"])], selected:(0,self.pose),
                scope:orientations::Scope::All,cloud:true,selected_visible:self.show_selected,opacity:self.cloud_opacity
            })
        } else {(self.heatmap && self.system <= 2).then(|| orientations::Comparison {
            rows: orientations::rows(&self.d, self.system, EDITS[self.edit]),
            selected: (self.trial, self.pose),
            scope: self.scope,
            cloud: self.density,
            selected_visible: !self.density || self.show_selected,
            opacity: self.cloud_opacity,
        })};
        let stamp = format!(
            "{}/{}/{}/{}/{}/{:?}/{:?}",
            self.pose,
            self.edit,
            self.site,
            self.trial,
            (self.stretch as u8) + 2 * (self.compare_parent as u8),
            m.marker,
            comparison.as_ref().map(|c| (c.scope, c.cloud, c.selected_visible))
        );
        let stamp=if preview {self.study.preview.display_key(stamp)} else {stamp};
        // A focused residue is a camera pivot, independent of overlay visibility.
        let key = if custom_result {
            let parent=format!("custom/{}/{}/{}/0",self.jobs.custom["model"]["sha256"],self.jobs.custom["outputSHA256"],self.pose);
            if preview {self.study.preview.display_key(parent)} else {parent}
        } else {
            format!("{}/{}/{}/{}/{}",self.system,self.pose,self.edit,self.site,self.trial)
        };
        let labels=if self.system==4{self.study.labels}else{self.pocket.active};
        let needs_catalog=labels || self.v.wires_enabled() || self.v.stack.comparison.active();
        let catalog=if custom_result && needs_catalog {
            self.study.catalog.as_ref()
        } else if needs_catalog && self.system!=4 {
            Some(&self.d.catalogs[usize::from(self.system==2)])
        } else {None};
        if let Some(mut pending)=self.recovery.annotations.take(){
            let model=if custom_result {self.study.catalog.as_ref()}else if self.system<4{Some(&self.d.catalogs[usize::from(self.system==2)])}else{None};
            if let Some(model)=model{
                pending.rebind(model,key.clone(),&m);
                pending.active=self.pocket.active;
                self.pocket=pending;
                ui.ctx().request_repaint();
            }
        }
        if let Some(catalog)=catalog {
            let changed=self.pocket.key!=key;
            self.pocket.update(catalog,key.clone(),&m);
            if changed {ui.ctx().request_repaint();}
        }
        self.v.pivot=if self.pocket.key==key {self.pocket.center} else {None};
        let pocket=catalog.map(|catalog|(&mut self.pocket,catalog,labels));
        self.v.render(
            ui,
            self.system,
            Some(model),
            center,
            radius,
            focus,
            stamp,
            &m,
            overlay.as_ref(),
            comparison,
            pocket,
        );
        if self.v.pick_site {
            if let Some(side)=self.v.box_resize.take() {
                self.resize_box(side);
                ui.ctx().request_repaint();
            } else if let Some(i)=self.v.picked.take() {
                self.pick_study_site(i);
                ui.ctx().request_repaint();
            }
        }
        if self.v.pick_pose {
            if let Some(index)=self.v.picked.take() {
                self.study.edit_atom=index;
                ui.ctx().request_repaint();
            }
        }
    }
    fn properties(&mut self, ui: &mut Ui) {
        title(ui, "Molecular properties");
        if ui.available_width() >= 840. {
            ui.columns(2, |cols| {
                self.property_source(&mut cols[0]);
                if self.file_error.is_none() {
                    self.document.property_drawing(&mut cols[0], self.record);
                    self.property_values(&mut cols[1]);
                }
            });
        } else {
            self.property_source(ui);
            if self.file_error.is_none() {
                ui.separator();
                self.property_values(ui);
            }
        }
    }
    fn property_source(&mut self, ui: &mut Ui) {
        self.files(ui);
        if self.file_error.is_some() {
            if ui.button("Continue with the previous structure").clicked() {
                self.file_error = None;
                self.jobs.status.clear();
            }
            return;
        }
        let record = &self.records[self.record];
        ui.label(format!("{} atoms   ·   {} {}", record.xyz.len(), record.bonds.len(),
            if record.bonds.len()==1 {"bond"} else {"bonds"}));
        if ui
            .add_enabled(!self.jobs.busy(), primary_button(ui, "Calculate properties"))
            .clicked()
        {
            self.jobs.file("properties", &self.file, &self.source)
        }
    }
    fn property_values(&mut self, ui: &mut Ui) {
        ui.heading(format!("Descriptors   ·   Record {}", self.record + 1));
        let obj = &self.jobs.props;
        if obj.is_null() {
            if let Some(reason) = &self.jobs.property_error {
                ui.colored_label(appearance::error(ui.visuals().dark_mode), reason);
            } else if self.jobs.busy() && self.jobs.action == "properties" {
                ui.spinner();
                ui.label("Calculating offline…");
            } else {
                small(ui,"Choose Calculate properties for RDKit descriptors and offline reference matches.");
            }
            return;
        }
        let rec = &obj["records"][self.record];
        if let Some(reason) = rec["reason"].as_str() {
            ui.colored_label(appearance::error(ui.visuals().dark_mode), reason);
        }
        if let Some(values) = rec["values"].as_object() {
            small(ui, "Calculated from the supplied chemical form. No 3D conformer required.");
            ui.collapsing("Methods and chemical form", |ui| {
                ui.label("RDKit   ·   Average molar mass for the supplied form. Check salts, hydrates and assay fraction before using a mass in the worksheet.");
                ui.label("Crippen cLogP describes the input graph. For pH-dependent distribution, review the form and logD separately.");
                ui.label("Topological polar surface area uses N and O contributions. Rotatable bonds use the strict RDKit definition.");
            });
            let mut rows = values.iter().map(|(key,val)| {
                let label = match key.as_str() {
                    "formula" => "Formula",
                    "formal_charge" => "Formal charge",
                    "molar_mass_g_mol" => "Molar mass (g/mol)",
                    "clogp" => "cLogP",
                    "tpsa_A2" => "Polar surface area (Å²)",
                    "hba" => "Hydrogen bond acceptors",
                    "hbd" => "Hydrogen bond donors",
                    "rotatable_bonds" => "Rotatable bonds",
                    other => other,
                };
                let display = match (key.as_str(), val.as_f64()) {
                    ("clogp" | "molar_mass_g_mol", Some(n)) => format!("{n:.3}"),
                    ("tpsa_A2", Some(n)) => format!("{n:.2}"),
                    _ => val.to_string().trim_matches('"').to_owned(),
                };
                vec![label.to_owned(), display]
            }).collect::<Vec<_>>();
            if let Some(exact) = rec["exact_mass_Da"].as_f64() {
                rows.push(vec!["Exact mass (Da)".into(), format!("{exact:.5}")]);
            }
            ui.scope(|ui| {
                ui.set_width(ui.available_width().min(600.));
                table::show(ui,"properties",&["Descriptor","Value"],&rows,None);
            });
        }
        if let Some(key) = rec["lab_key"].as_str() {
            reference_observations::show(ui, key, &obj["lab_references"][key]);
        } else if rec["values"].is_object() {
            small(ui, match rec["lab_status"].as_str() {
                Some("no_match") => "No exact match in the bundled reference tables.",
                Some("review") => "Reference lookup withheld. Review fragments, charge, isotopes and stereochemistry.",
                _ => "Reference data unavailable. Calculated descriptors are still shown.",
            });
        }
        export(ui, obj, "properties.json", &mut self.jobs.status);
        ui.collapsing("Methods and full record", |ui| report(ui, obj));
    }
    fn compute(&mut self, ui: &mut Ui) {
        self.jobs.runtime_panel(ui);
        title(ui, "Rendering and compute");
        ui.label(&self.adapter);
        ui.label(&self.v.status);
        small(ui,"Indexed geometry stays on the GPU. Rotation and zoom update the camera uniform. The surface uses a smoothed atom-density envelope, not a solvent-excluded or electrostatic map.");
        ui.add_space(14.);
        ui.heading(format!("{} controls", compute::BACKEND));
        ui.label("Check a synthetic density field, sparse assembly with duplicate slots, a diagonally dominant Jacobi system and a particle update with a fixed point.");
        if ui
            .add_enabled(
                self.verify.is_none(),
                egui::Button::new("Run synthetic GPU checks"),
            )
            .clicked()
        {
            let (tx, rx) = std::sync::mpsc::channel();
            self.verify = Some(rx);
            self.compute = "Running…".into();
            std::thread::spawn(move || {
                let _ = tx.send(
                    compute::Engine::new()
                        .and_then(|c| c.verify())
                        .unwrap_or_else(|e| e),
                );
            });
        }
        ui.label(&self.compute);
        small(ui,"These checks exercise numerical kernels only. Docking and model jobs keep their original engines. No FEA or molecular dynamics model has been validated.");
    }
}
// Keep a single title on the left. The switcher is an action, not a second title.
fn study_heading(ui: &mut Ui, selected: &mut usize, ready: bool, display_font: bool) -> bool {
    let current = *selected;
    let (heading, meta) = match current {
        0 => (
            "CP-17 in the Tv20S proteasome",
            "8P0T   ·   Cryo-EM 2.65 Å   ·   Parent pose recovery failed in all 3 runs",
        ),
        1 => (
            "Carfilzomib in the Tv20S proteasome",
            "8P0T   ·   β5   ·   Noncovalent search   ·   Covalent pose unverified",
        ),
        2 => (
            "Imatinib in the ABL kinase pocket",
            "1IEP   ·   Chain A   ·   Reference pose recovered in 6 of 6 runs",
        ),
        3 => (
            "CP-17 in the Tv20S proteasome",
            "8P0T   ·   Cryo-EM 2.65 Å   ·   Deposited covalent adduct",
        ),
        _ if ready => (
            "Docking results",
            "Local study   ·   Exploratory noncovalent docking",
        ),
        _ => (
            "New study",
            "Public or synthetic inputs   ·   Results stay separate from benchmarks",
        ),
    };
    let title = |ui: &mut Ui| {
        ui.spacing_mut().item_spacing.y = 4.;
        let mut label = RichText::new(heading).size(21.);
        if display_font {
            label = label.family(egui::FontFamily::Name("display".into()));
        }
        ui.label(label);
        small(ui, meta);
    };
    let mut export = false;
    let mut controls = |ui: &mut Ui| {
        study_picker(ui, selected);
        if current != 4 || ready {
            export = ui.button("Export results").clicked();
        }
        if current != 4 && ui.add(primary_button(ui, "New study")).clicked() {
            *selected = 4;
        }
    };
    let width = ui.available_width();
    if width < 835. {
        ui.vertical(title);
        ui.horizontal_wrapped(&mut controls);
    } else {
        ui.horizontal_top(|ui| {
            let text_width = width - 362. - ui.spacing().item_spacing.x;
            ui.allocate_ui_with_layout(
                egui::vec2(text_width, 0.),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(text_width);
                    title(ui);
                },
            );
            ui.horizontal(&mut controls);
        });
    }
    export
}

fn study_picker(ui: &mut Ui, selected: &mut usize) -> egui::Response {
    appearance::dropdown(ui, "system", 140., "Switch study", |ui| {
        ui.set_min_width(220.);
        for (k, name) in SYSTEMS.iter().enumerate() {
            ui.selectable_value(selected, k, *name);
        }
    })
}

fn pose_rows(ui: &mut Ui, runs: &[J], index: &mut usize, metric: Option<&str>) {
    let mut headers = vec!["Pose","kcal/mol"];
    let label = metric.map(|m| format!("{m} Å"));
    if let Some(t) = &label { headers.push(t); }
    let rows = runs.iter().enumerate().map(|(i,p)| {
        let text = if p["seed"].is_number() { format!("Seed {}",p["seed"]) }
                   else { format!("Pose {}",i+1) };
        let mut row = vec![text,format!("{:.3}",num(&p["score"]))];
        if metric.is_some() { row.push(format!("{:.2}",num(&p["rmsd"]))); }
        row
    }).collect::<Vec<_>>();
    table::show(ui,"poses",&headers,&rows,Some(index));
}
impl eframe::App for App {
    fn clear_color(&self, visuals: &egui::Visuals) -> [f32; 4] {
        appearance::chrome(visuals.panel_fill).to_normalized_gamma_f32()
    }
    fn raw_input_hook(&mut self,ctx:&egui::Context,input:&mut egui::RawInput) {
        if let Some(c)=self.capture.as_ref(){c.pointer_input(ctx,input);}
    }
    fn update(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        self.motion.refine.poll(ctx);
        self.motion.solvent.poll(ctx);
        if self.capture.is_none() {
            self.appearance.sync(ctx);
        }
        #[cfg(target_os = "macos")]
        for command in appearance::pending() {
            if dialogs::pending() && (command == 3 || (7..=12).contains(&command)) { continue; }
            match command {
                0..=2 => self.appearance.choose(ctx, command, &mut self.jobs.status),
                3 if self.capture.is_none() && !self.jobs.busy() => {
                    if self.tab == 3 {
                        worksheet::Sheet::choose_file();
                        continue;
                    }
                    self.inspector = true;
                    if !matches!(self.tab, 2 | 5) {
                        self.tab = 1;
                        self.jobs.confirmed = false;

                    }
                    self.open_molecule(None);
                }
                3 => self.jobs.status = "Wait for the current task before opening another file.".into(),
                4 => self.jobs.status = self.library.open(&self.jobs),
                5 => self.guide = true,
                7..=13 => self.command(ctx,command),
                _ => (),
            }
        }
        if matches!(self.tab, 1 | 2 | 3 | 5) && !dialogs::pending()
            && !self.jobs.busy() && self.capture.is_none()
        {
            let dropped = ctx.input(|i| i.raw.dropped_files.clone());
            if !dropped.is_empty() {
                if self.tab == 3 {
                    self.sheet.drop_files(&dropped, &mut self.jobs);
                } else {
                    match dropped.as_slice() {
                        [file] if file.path.is_some() => self.open_molecule(file.path.as_deref()),
                        _ => self.open_error("Drop one local MOL, SDF or CDXML file at a time.".into()),
                    }
                }
            } else if !cfg!(target_os = "macos") && ctx.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::O)) {
                if self.tab == 3 {
                    worksheet::Sheet::choose_file();
                } else {
                    self.open_molecule(None);
                }
            }
        }
        if let Some(rx) = &self.verify {
            if let Ok(s) = rx.try_recv() {
                self.compute = s;
                self.verify = None
            }
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
        if let Some(job) = self.jobs.poll(ctx) {
            if job.starts_with("study_") {
                let result=self.jobs.study.take();
                if job=="study_dock" && self.ensemble.running(){self.ensemble.finish(&mut self.jobs,result);}
                else if job=="study_strain" {self.strain.accept(result); self.v.revision+=1;} else if job=="study_motion" {self.motion.ready(result, &self.jobs.status);} else if job=="study_panel" {self.dashboard.ready(result,&self.jobs.status);} else if job=="study_edit" {self.editor.ready(result,&self.jobs.status);self.v.revision+=1;} else if job == "study_bbb" {
                    if self.bbb_pending.take().is_some_and(|(source,i)| source==self.source && i==self.record) {
                        self.accept_bbb(ctx, result);
                    } else {self.jobs.status="Molecule changed. Predict again for this record.".into();}
                } else if job=="study_conformer" {self.conformer_ready(result);}
                else {
                    if self.recovery_waits_for_study() {
                        self.recovery_reply(&job,result);
                    } else {self.study_reply(&job,result);}
                }
            }
            if job == "structure" || job == "dock" {
                let r = if job == "structure" {
                    &self.jobs.custom
                } else {
                    &self.jobs.custom["model"]
                };
                self.custom = Some(Arc::new(Protein::read(&r["rows"], &r["ranges"])));
                self.pose = 0;
                self.v.reset();
                self.v.revision += 1;
                self.v.full = job == "structure";
                if self.v.full { self.v.style=1; } else {self.v.preferred.apply(&mut self.v);}
            }
        }
        self.finish_document(ctx);
        self.poll_projects(ctx);

        self.render_check(ctx);
        if !dialogs::pending() { self.shortcuts(ctx); }
        self.receive_picture(ctx);
        let canvas = ctx.style().visuals.panel_fill;
        egui::Window::new("Oxiranyl guide").fade_in(false).fade_out(false).open(&mut self.guide).default_width(440.).vscroll(true).show(ctx,|ui|{
            ui.heading(RELEASE);
            provenance::show(ui);
            ui.label("Hover at the left or right edge to reveal a hidden panel. Pin keeps it visible. Use ⌘1 and ⌘2 to toggle panels or ⌘K to find commands. Use − and + below Guide for text size. Drag the inspector edge to resize it.");
            ui.heading("Save and recover");
            ui.label("Saved Studies → Save copy keeps a local snapshot. Resume checks the molecule, record, selected atom and any study before replacing your view. Use Cancel to keep the current session. Export a separate archive for long-term storage.");
            ui.label("Use the sidebar or ⌘K to export the current study, worksheet, properties or BBB record. Check the source and file type before choosing a location. In Dynamics, export inside the active study.");
            ui.heading("Structure Library");
            ui.label("Open Structure Library for public models, maps and datasets. Search 4HHB or EMD-1003, select a record, then Preview or Download. Save record stores metadata only. Use My Library for offline files.");
            ui.heading("Create a study on Mac");
            ui.label("Docking → New study. Open a model or choose Try synthetic peptide. Keep or exclude each chain, then apply the selection. For complete standard chains, choose each histidine state, prepare the receptor and check the assumptions before accepting. You can also import a reviewed rigid PDBQT. In Site, choose a chain to preview it. Select a residue or a verified entry in Ligands & extras to center the box. The full receptor stays loaded. Check the chain, box size and position. Review preparation, seeds and limits before running. Save the study before starting over. Open Validation → Current study for recurrence and reference ranks. Scores are exploratory.");
            ui.label("Pick a residue, then choose a specific atom if needed. Fit side to selection adds padding on each face. Drag an amber corner for manual sizing. Save box keeps coordinates for the same file and model. Verify the site and authorize the search separately.");
            ui.label("Generate 3D checks specified stereo and tries up to three embedding starts. Select Source XY to inspect flat input after a failure. The coordinate table follows the selected view. Inspection ZIP keeps the original source.");
            ui.heading("Whole-complex refinement on Mac");
            ui.label("Docking → Refine pose opens a copy of the selected noncovalent pose. For imatinib use 1IEP dynamics… → Open prepared complex. Authorize Release & relax, choose End and run Short MD. Select a residue to track a specific pair. Explore geometric contacts or match an independently reviewed AMBER pair. Use Dynamics → Refine → Helix + ligand for a fully synthetic demonstration. Choose the mobile region and drag the gold ligand. Minimize, play recorded iterations, then Release & relax. Only a converged, released result enables short MD. Use End before editing and save branches before switching.");
            ui.label("Review → Add reviewed state to ensemble stages up to four separately reviewed receptors. Verify the common frame, then Dock ensemble. Save each study independently. No score is transferred to a moved pose.");
            ui.label("Validation → CP-17 → Inspect the X5C discrepancy explains the chemistry hold. External panel compares top and lower ranks on the same returned poses.");
            ui.heading("Dynamics on Mac");
            ui.label("Solvent MD → New batch → Choose saved study… opens Saved Studies. Open a mapped Mac study JSON or use Return to open study. Select an original pose. Linked batches filters Local studies to that exact archive and pose.");
            ui.label("Solvent MD → Evidence shows the docking source, planned temperature and seed pairs, partial runs and warnings. Keep the study files with the exported index. Validation includes the review protocol.");
            ui.label("Docking → Send to Dynamics copies the selected pose. Use a complete single chain and one noncovalent ligand. Review the drawn protonation and each histidine, then Prepare complex. Check the atom types, charges and any warnings before authorizing a batch. The original pose stays unchanged.");
            ui.label("Solvent MD → Mac compute compares the CPU and available GPU on a synthetic helix. Choose Use Automatic to select the fastest passing device for a new batch. Set Pause after to limit a session. Resuming keeps the original device.");
            ui.label("Solvent MD → Atom analysis compares one residue across two runs. Pick a gain or loss to pin the preceding sample. Dihedrals follows four bonded atoms. Residue motion uses the local N–CA–C frame to follow side chains and polar hydrogens.");
            ui.label("View vectors in 3D draws arrows from the pinned reference to the displayed frame. Toggle Polar H or select a hydrogen. Pick torsion accepts four bonded atoms in order. All views use the saved solute coordinates.");
            ui.label("Solvent MD → Motion → Ligand motion separates heavy-atom centroid translation, net best-fit rotation and residual deformation. Pick two runs. Enter a sample and choose Pin current sample, then step forward. Each run uses its own reference.");
            ui.label("Choose View sample in 3D. Original, Centered and Best fit move the violet reference only. The recorded pose stays in the protein frame. Follow ligand moves the camera. Use Fit both to judge displacement in context.");
            ui.label("Docking → Ligand strain and torsions measures an isolated ligand. Pick an axis to scan, then drag across the plot. Compare contacts has Cation–π and Mixed filters. Solvent MD → Summary links back to a matching loaded archive.");
            ui.label("Atom analysis → Pin sample, advance one frame, then Freeze partners. The two middle rows move one partner while holding the other at the reference. They are coordinate substitutions only.");
            ui.label("My Projects → New SAR practice creates a separate fictional series. Choose Compare series, then pick a point. Use this state opens its registry entry. Open Switch project to create or select another project.");
            ui.label("Measurements can describe one state or the whole compound. Include the material, assay, species, construct, conditions, time and source. SAR lists exclusions and compares exact compatible observations.");
            ui.label("Validation → Data & evidence → BBB lab exercise uses invented scores. Select a count to inspect a decision, then copy a practice matrix or export just the exercise.");
            ui.label("Find (⌘K) opens tasks by name. Try custom docking, saved poses, BBB comparison, or MD history. Back and Forward revisit pages without reopening files.");
            ui.label("Choose a registered compound in My Projects and use Dock in saved pocket to review another ligand at the same receptor and box. For a new structure, search annotated chain names and pick a bound component or a residue in Site.");
            ui.label("BBB → Research & logD separates distribution at pH 7.4 from the historical class. Validation → Data & evidence compares six development rules, logD controls and study limits. The 0.91 score cannot support a negative decision.");
            ui.label("Solvent MD → Contacts shows the spread across complete runs for each residue. Compare matched seeds at two temperatures. Check diagnostics and pending runs first.");
            ui.label("Docking → Validation → Current study separates recovery at the top rank from recovery in lower ranks when a reference is available. A recovery score cannot establish binding affinity.");
            ui.label("Ionization shows a one-site scenario from your own inputs. BBB forms compares saved predictions and separates similarity from overlap. Export research report includes the entire project. Keep the portable snapshot for recovery.");
            ui.label("My Projects → Create project keeps your molecular records, measured rows and portable docking archives together. Open a saved pose in Studies and use Linked batches to return to solvent results. Project & history exports a snapshot or restores a revision.");
            ui.label("Solvent MD → Local studies reopens a saved batch. Select a Summary row for temperature and density checks. A short run cannot establish equilibrium. Motion → Fragments & RMSF shows fragment RMSD from the input pose and atomic fluctuations about each atom’s mean.");
            ui.label("New batch uses 1 fs by default. Switching to 2 fs keeps preset durations and sample times. The experimental 4 fs option changes solute hydrogen masses and requires separate consent. Compare against 1 fs before interpreting changes.");
            ui.label("Contacts outlines the highest occupancy in each run. Sort by temperature and seed, then click a residue name to inspect it across runs. Select a sample on the strip or plots. View sample in 3D opens that exact snapshot. Focus contact zooms into the nearest recorded pair.");
            ui.label("In Compare in 3D, use Fit both for a shared scale or Follow ligand to center each ligand. Overlay A/B adds the other pose in teal. Input pose shows violet carbons. Centroid trail and Analysis → Migration track the ligand center after protein fitting. Periodic images can cause apparent jumps.");
            ui.label("In Contacts, search for MET 318 by number. Select H geometry and use First switch or click a timeline. In Compare in 3D, choose Pairs to follow a specific hydrogen or pin the nearest pair. Cyan marks qualifying H geometry, rose marks a nearest contact, and violet marks a pin. Click Analysis to compare distances and angles, then click a trace to open a saved sample.");
            ui.label("Save your current result, then choose Dynamics → 350 K replay. Step from frame 32 to 33 with the right arrow and jump to 48. Violet dashes mark the frames that meet the geometric criteria. Teal H1 and amber H2 stay on the same water. Use H bonds on other trajectories with qualifying contacts.");
            ui.label("In Fragments, open CP-17 and choose Trp 1 or Trp 2. Turn on Reference. The mapped comparison covers 44 atoms. Select Use current as baseline and Overlay to keep a violet copy of a pose. Click the plot to change frames. Three independent search results have no time axis. Use Current study to inspect your own saved poses.");
            ui.label("Flexibility shows a scaled spring motion. Trajectory reads ordered PDB models. In Simulate, review the water demo and run it locally. Prepared AMBER inputs require a matching topology and coordinates. Short vacuum checks cannot establish binding or equilibrium. Save JSON before switching results. Trace CSV includes selected atom IDs.");
            ui.heading("Read the molecular viewer");
            ui.label("Ribbons are the initial protein view. Layers can add pocket wires or a translucent surface. Contact atom labels follow the selected comparison. Ligand only hides receptor annotations until you return to a protein view.");
            ui.label("In Molecular Workspace, select an atom for its available hybridization and charge. Two or three lanes show double or triple bonds. A solid and a dashed lane mark aromatic bonds. Thin links in older docking studies show connectivity only.");
            ui.label("The imatinib example compares repeated searches with a crystal pose. MMFF94 stretch is an isolated bond term. A substitution preview shows a separate optimization. Neither is a binding energy.");
            ui.heading("Compare poses");
            ui.label("Choose Wireframe or Layers → Surface + wire. Pocket wires can also be combined with Ribbons or Both. Adjust each opacity separately. Select a contact to emphasize residue bonds.");
            ui.label("Compare contacts uses rose bonds for A and cyan for B. Atom colors show elements. Each row starts with the closest pair per pose. Use the pair arrows or Draw all pairs. Several nearby atoms can describe the same contact. Conserved means the same atom pairs. Shifted means the same residue and class with changed pairs. Gained and Lost refer to B.");
            ui.label("Choose an interaction filter, then By residue to inspect a single group. Clear Show lines to hide the guides. Counts can include correlated pairs and cannot measure affinity. Layers offers separate color choices and a Sticks option in Wire settings.");
            ui.label("H geometry shows donor direction, hydrogen source, distances and angle. Modeled hydrogens are estimates. Meeting the limits does not establish a bond.");
            ui.label("On the Box step, Include exact inputs keeps unencrypted source and prepared files with the study. Reopen a portable record to verify and review it again. Regroup saved poses changes families without starting a search.");
            ui.heading("Edit a molecule");
            ui.label("Click an atom in the Workspace coordinate view. Choose an element, then Preview. Replay shows the isolated molecule relaxing. Apply as copy uses the final frame. Relaxation steps have no elapsed physical time. New study results can be compared with Set reference pose.");
            ui.heading("Reaction worksheet");
            ui.label("Choose Stoichiometry → Try practice worksheet to load a synthetic example. Undo restores the previous sheet. You can also drop a worksheet JSON file directly onto Stoichiometry.");
            ui.label("In Stoichiometry, open a structured reaction or paste Reaction SMILES. Review each group and append it. In Plan, choose a reference reactant, set its mmol and fill blank equivalents. Confirm the roles, coefficients, desired product and material details. Reconcile uses measured amounts and units instead.");
            ui.label("For the practice worksheet in Reconcile, enter 1.5 mmol for #1 and 1200 µmol for #2. Review the equation. In #3, enter 85 in Isolated mg and 100 in Assay % to see 80.40% yield. This example assumes 100% assay. Leave unknown assay values blank in other worksheets.");
            ui.label("Expand Source and annotations to review linked arrow text. Verify every suggestion. Save worksheet keeps inputs and history. Export CSV gives a report of every step.");
            ui.heading("Blood–brain barrier");
            ui.label("In BBB, open a public or synthetic molecule, select the record and click Predict BBB. Compare the archived call with the 0.25 candidate, then inspect transporter scores, exposure estimates and measured neighbors. Training overlap limits interpretation. Scores are exploratory. Withheld means no call.");
            ui.label("Performance identifies your candidate score range. The tick is its mean and the bar shows how often those records carried a BBB+ label. Expand Calls, deferrals and denominators to compare all eligible cases with the cases that received calls.");
            ui.heading("Inspect a binding pocket");
            ui.label("Drag to rotate, right-drag to pan and pinch to zoom. Assembly shows the complete model. Reset view returns to the pocket and keeps both opacities.");
            ui.label("Layers opens in the right inspector. Scroll over the model to zoom in Whole, move the front plane in Cutaway or change width in Slice. Shift-scroll moves the slice. Option-scroll zooms in any mode. A shaded cut face shows where the front plane meets the protein envelope.");
            ui.label("Hide all residues clears markers, labels and measurements from view. Show residues restores them. Ligand only also hides the protein. Choose Pinned to see just the residues you pin.");
            ui.label("Binding Analysis shows heavy-atom distances for the saved pose. Interacting is a 4 Å proximity filter only. Click a residue to center it. Pin markers and name the pocket to save a selection. For angles, pick the vertex second.");
            ui.label("CP-17 edits load saved searches. Carfilzomib distance guides use the reacted positions in CP-17. Choose the experimental study to inspect its deposited bonds.");
            ui.heading("Work with your own files");
            ui.label("Use Open structure… in Molecular Workspace for V2000 or V3000 MOL/SDF and expanded CDXML on Mac. Verify the filename and record. Choose Generate 3D for a separate preview of a flat drawing. Use Properties for descriptors, or Stoichiometry to review a reaction and export CSV. New study accepts fitted atomic models and a reviewed rigid receptor for docking.");
            ui.label("Use the layout icon beside the sidebar button to switch between Compact, Expanded and Hidden or restore the default layout. Drag panel edges to resize. Click a table heading to sort. Click a third time for source order. Analysis opens the lower plots in supported views.");
            ui.label("On Mac, choose Oxiranyl → Settings… for System, Light or Dark appearance. In Stoichiometry, File → Open… accepts worksheet JSON. In Molecular Workspace it accepts MOL, SDF or CDXML. The installer includes offline file inspection and RDKit properties.");
            ui.heading("Presentation and recovery");
            ui.label("Use ⇧⌘P for presentation, Esc to return and ⇧⌘E to export a PNG of the viewer. Select Focus cloud to dim the protein temporarily. Selecting a residue centers it without resetting rotation.");
            ui.label("Saved Studies (⌘J) contains up to six local recovery copies. Resume loads a copy and clears any earlier approvals. Autosave can be turned off there. Export JSON separately for a permanent record.");
            ui.label("Use Switch study to change examples. In custom Results, open Run details and comparison to check a second Vina file. Save your results before closing. See Validation for the limits of each control.");
        });
        if !self.shell.presenting && !self.jobs.status.is_empty() {
        egui::TopBottomPanel::bottom("status")
            .frame(egui::Frame::new().fill(canvas).inner_margin(10))
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    if self.jobs.busy(){ui.spinner();}
                    ui.label(&self.jobs.status);
                    if !self.jobs.busy() && ui.small_button("Dismiss").clicked(){self.jobs.status.clear();}
                });
            });
        }
        if !self.shell.presenting {self.header(ctx);}
        if !self.shell.presenting && self.inspector && matches!(self.tab, 0 | 1 | 4 | 5) {
            let limit = (ctx.screen_rect().width() * 0.43).clamp(285., 540.);
            egui::SidePanel::right("inspector")
                .resizable(false)
                .show_separator_line(false)
                .exact_width(self.shell.width.clamp(270., limit))
                .frame(appearance::side_frame(canvas))
                .show(ctx, |ui| {
                    appearance::inspector_background(ui);
                    appearance::resize_inspector(ui, &mut self.shell.width, limit);
                    self.inspector_contents(ui);
                });
        }
        self.v.rect=None;
        let model=self.tab<=1 || self.tab==8;
        let pad=if self.shell.presenting {0} else if model {8} else {16};
        let fill=if model {appearance::palette(ctx.style().visuals.dark_mode).viewport}else{canvas};
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(fill).inner_margin(pad))
            .show(ctx, |ui| {
                ui.scope(|ui| {
                    ui.set_min_size(ui.available_size());
                    if self.tab == 8 {
                        self.motion.ui(ui, &mut self.jobs, &self.v.renderer,&mut self.shell.layout);
                        if let Some((trial,i))=self.motion.solvent.return_abl.take() {
                            if self.d.abl["results"]["runs"][trial]["poses"][i].is_object(){
                                self.tab=0;self.system=2;self.trial=trial;self.pose=i;
                                self.inspector=true;self.heatmap=false;self.show_field=false;self.v.reset();self.v.revision+=1;
                            }
                        }
                        if let Some(i)=self.motion.solvent.return_pose.take() {
                            self.tab=0;self.system=4;self.study.page=4;self.pose=i;
                            self.study.preview.clear();self.study.edit_visible=false;
                            self.inspector=true;self.heatmap=false;self.v.reset();self.v.revision+=1;
                        }
                        if std::mem::take(&mut self.motion.refine.back){self.tab=0;}
                        return;
                    }
                    if self.tab <= 1 {
                        if self.has_model()&&!self.shell.presenting&&self.shell.layout.expanded {
                            let poses=match self.system{
                                0=>list(&self.d.cp["variants"][EDITS[self.edit]]["runs"]),
                                1=>list(&self.d.cf["poses"]),
                                2=>list(&self.d.abl["results"]["runs"][self.trial]["poses"]),
                                4 if self.study.page==4=>list(&self.jobs.custom["poses"]),
                                _=>&[]
                            };
                            if !poses.is_empty(){
                                self.shell.layout.show(ui,"scores",|ui|{
                                    ui.strong("Vina score · kcal/mol");
                                    if let Some(values)=poses.iter().map(|p|p["score"].as_f64()).collect::<Option<Vec<_>>>(){
                                        let mut t=chart::Trace::new("Vina · kcal/mol",&values);
                                        let labels=poses.iter().enumerate().map(|(i,item)|{
                                            let rank=item["rank"].as_u64().unwrap_or((i+1) as u64);
                                            match self.system {
                                                0=>format!("Seed {}",item["seed"]),
                                                2=>format!("Run {} · Pose {rank}",self.trial+1),
                                                _ if item["run"].is_number()=>format!("Run {} · Pose {rank}",item["run"]),
                                                _=>format!("Pose {rank}"),
                                            }
                                        }).collect::<Vec<_>>();
                                        t.labels=Some(&labels);
                                        t.dots=true;t.focus=Some(self.pose);t.interactive=true;t.height=(ui.available_height()-4.).max(66.);
                                        if let Some(idx)=t.show(ui){self.pose=idx;}
                                    }else{small(ui,"Scores unavailable for this view.");}
                                });
                            }
                        }
                        self.scene(ui);
                        return;
                    }
                    egui::ScrollArea::vertical()
                        .id_salt(self.tab)
                        .show(ui, |ui| match self.tab {
                            9 => self.projects_ui(ui),
                            2 => self.properties(ui),
                            3 => self.sheet.show(ui, &mut self.jobs),
                            4 => {
                                ui.horizontal_wrapped(|ui| {
                                    if ui.button("Open project SAR").clicked() {
                                        self.destination(14);
                                        self.projects.series();
                                    }
                                    ui.weak("Compare your recorded observations. Published examples below stay separate.");
                                });
                                lab::assays(ui, false, &self.d.sar)
                            },
                            5 => self.bbb_page(ui),
                            6 => {
                                self.dashboard.controls(ui,&mut self.jobs);
                                if self.dashboard.panel {return;}
                                if let Some((system, index)) = self.dashboard.show(ui, &mut self.jobs.status) {
                                    self.tab=0;
                                    self.system=system;
                                    self.inspector=true;
                                    self.pose=if system==0 {index} else {0};
                                    self.trial=if system==2 {index} else {0};
                                    self.edit=0;
                                    self.draft=0;
                                    self.cp_check=system==0;
                                    self.heatmap=false;
                                    self.show_field=false;
                                    self.pocket.active=false;
                                    self.sterics.clear_selection();
                                    self.v.reset();
                                    self.v.style=1;
                                    self.v.overlay=true;
                                }
                                ui.collapsing("Earlier validation summary", |ui| {
                                if ui.button("Save validation summary").clicked() {
                                    self.jobs.status = save("validation.md", format!("{VALIDATION}\n\nExported by {RELEASE} · {}\n",provenance::label()).as_bytes())
                                }
                                for line in VALIDATION.lines() {
                                    if line.starts_with('#') {
                                        title(ui, line.trim_start_matches('#').trim())
                                    } else if line.starts_with('[') {
                                        ui.horizontal_wrapped(|ui| {
                                            for part in line.split(" · ") {
                                                if let Some((name, url)) =
                                                    part.trim_start_matches('[').split_once("](")
                                                {
                                                    ui.hyperlink_to(
                                                        name,
                                                        url.strip_suffix(')').unwrap_or(url),
                                                    );
                                                }
                                            }
                                        });
                                    } else if !line.is_empty() {
                                        ui.label(line.replace("**", ""));
                                    }
                                }
                                });
                            }
                            _ => self.compute(ui),
                        });
                });
            });
        if !self.shell.presenting && !self.shell.export.active() {self.drawers(ctx);}
        self.capture_picture(ctx);
        self.autosave(ctx);
        dialogs::pump(self, ctx, frame);
    }
    fn on_exit(&mut self){self.finish_recovery();}
}
fn main() -> eframe::Result {
    #[cfg(target_os="macos")]
    unsafe {
        extern "C" { fn ox_prepare_documents(); }
        ox_prepare_documents();
    }
    let viewport=egui::ViewportBuilder::default()
        .with_inner_size([1420., 900.])
        .with_min_inner_size([980., 640.]);
    #[cfg(target_os="macos")]
    let viewport=viewport.with_fullsize_content_view(true)
        .with_titlebar_shown(false).with_title_shown(false).with_transparent(false);
    let mut opt = eframe::NativeOptions {
        viewport,
        renderer: eframe::Renderer::Wgpu,
        multisampling: 4,
        depth_buffer: 24,
        ..Default::default()
    };
    if let egui_wgpu::WgpuSetup::CreateNew(setup) = &mut opt.wgpu_options.wgpu_setup {
        setup.power_preference = wgpu::PowerPreference::HighPerformance;
        setup.instance_descriptor.backends = if cfg!(target_os = "macos") {
            wgpu::Backends::METAL
        } else {
            wgpu::Backends::VULKAN
        };
    }
    eframe::run_native("Oxiranyl", opt, Box::new(|cc| Ok(Box::new(App::new(cc)))))
}
