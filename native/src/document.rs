use super::*;
use base64::{engine::general_purpose::STANDARD, Engine};

#[derive(Default)]
pub struct Document {
    pending: Option<(String, String, usize)>,
    info: J,
    drawing: Option<egui::TextureHandle>,
    mode: usize,
    generated: Option<Vec<glam::Vec3>>,
    use_generated: bool,
    show_stereo: bool,
    stereo: J,
    notice: String,
}

impl Document {
    pub fn reveal_coordinates(&mut self) {
        if self.mode == 1 {
            self.mode = 0;
        }
    }

    pub fn has_3d(&self) -> bool {
        self.generated.is_some() && self.use_generated
    }
}

#[cfg(target_os = "macos")]
static OPEN: std::sync::Mutex<Vec<std::path::PathBuf>> = std::sync::Mutex::new(Vec::new());

#[cfg(target_os = "macos")]
#[no_mangle]
extern "C" fn ox_document(path: *const std::ffi::c_char) {
    use std::os::unix::ffi::OsStrExt;
    if !path.is_null() {
        let bytes = unsafe { std::ffi::CStr::from_ptr(path) }.to_bytes();
        if let Ok(mut pending) = OPEN.lock() {
            pending.push(std::ffi::OsStr::from_bytes(bytes).into());
        }
    }
}

impl App {
    pub fn document_is_legacy(&self) -> bool {
        self.document.info.is_null()
    }
    pub fn request_file(&mut self, name: String, text: String, index: usize) {
        if self.jobs.preview_file(&name, &text, index) {
            self.document.pending = Some((name, text, index));
            self.file_error = None;
            self.jobs.status = "Reading structure…".into();
        } else {
            self.load(name, text)
        }
    }
    pub fn finish_document(&mut self, ctx: &egui::Context) {
        if self.jobs.busy() {
            return;
        }
        if let Some((name, text, index)) = self.document.pending.take() {
            let mut info = self.jobs.preview.take();
            if info.is_null() {
                self.open_error(self.jobs.status.clone());
                return;
            }
            let records: Vec<_> = list(&info["records"])
                .iter()
                .map(|r| {
                    let mut m = Molecule::from(r, &r["xyz"]);
                    m.name = r["name"].as_str().unwrap_or_default().into();
                    m
                })
                .collect();
            if records.get(index).is_none_or(|r| r.xyz.is_empty()) {
                self.open_error("Empty structure.".into());
                return;
            }
            let drawing = info["drawing"]
                .take()
                .as_str()
                .and_then(|s| STANDARD.decode(s).ok())
                .filter(|v| v.len() == 850 * 650 * 3)
                .map(|v| {
                    ctx.load_texture(
                        "Drawing",
                        egui::ColorImage::from_rgb([850, 650], &v),
                        egui::TextureOptions::LINEAR,
                    )
                });
            let same = name == self.file && text == self.source;
            if !same {
                self.jobs.props = J::Null;
                self.jobs.report = J::Null;
                self.jobs.property_error = None;
                self.document.mode = 0;
            }
            self.file = name;
            self.source = text;
            self.records = records;
            self.editor.loaded();
            self.bbb = J::Null;
            self.bbb_error = None;
            self.record = index;
            self.selected = None;
            self.document.drawing = drawing;
            self.document.generated = None;
            self.document.use_generated = false;
            self.document.notice.clear();
            self.document.info = info;
            self.v.revision += 1;
            self.v.reset();
            self.v.camera.rot = glam::Quat::IDENTITY;
            self.jobs.status = format!("Opened {}", self.file);
            #[cfg(debug_assertions)]
            if std::env::args_os().any(|s| s == "--verify-finder")
                && self.source == include_str!("../../examples/synthetic-v3000.mol")
            {
                println!("Synthetic Finder open confirmed");
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
        #[cfg(target_os = "macos")]
        if self.capture.is_none() {
            let files = std::mem::take(&mut *OPEN.lock().unwrap());
            if !files.is_empty() {
                if !matches!(self.tab, 2 | 5) {
                    self.tab = 1;
                }
                self.inspector = true;
                self.jobs.confirmed = false;
                if files.len() == 1 {
                    self.open_molecule(Some(&files[0]));
                } else {
                    self.open_error("Choose one document at a time.".into());
                }
            }
        }
    }
    pub fn document_info(&self, ui: &mut Ui) {
        let info = &self.document.info;
        let r = &info["records"][self.record];
        if let Some(fmt) = r["format"].as_str() {
            let space = if r["spatial"] == true {
                "3D coordinates"
            } else {
                "Flat coordinates"
            };
            small(ui, &format!("{fmt}   ·   {space}   ·   Original preserved"));
            if fmt == "CDXML" {
                small(
                    ui,
                    "Fragments only. Drawing text and conditions are omitted.",
                );
            }
            if let Some(w) = info["warning"].as_str() {
                ui.label(w);
            }
            ui.collapsing("Atom labels and bond orders", |ui| {
                for (i, a) in list(&r["labels"]).iter().enumerate() {
                    if a["charge"] != 0 || a["isotope"] != 0 || a["stereo"] != "CHI_UNSPECIFIED" {
                        ui.label(format!(
                            "{} {}   charge {}   isotope {}   {}",
                            i + 1,
                            self.records[self.record].symbols[i],
                            a["charge"],
                            a["isotope"],
                            a["stereo"].as_str().unwrap_or_default()
                        ));
                    }
                }
                for b in list(&r["bonds"]) {
                    ui.label(format!(
                        "{} – {}   order {}   {}   {}",
                        b[0].as_u64().unwrap() + 1,
                        b[1].as_u64().unwrap() + 1,
                        b[2],
                        b[3].as_str().unwrap_or_default(),
                        b[4].as_str().unwrap_or_default()
                    ));
                }
            });
        }
    }
    pub fn conformer_ready(&mut self, result: J) {
        let doc = &mut self.document;
        if list(&result["xyz"]).len() != self.records[self.record].xyz.len() {
            doc.notice = self.jobs.status.clone();
            return;
        }
        doc.generated = Some(list(&result["xyz"]).iter().map(vec3).collect());
        doc.use_generated = true;
        doc.show_stereo = true;
        doc.stereo = result["labels"].clone();
        doc.mode = 0;
        doc.notice = format!(
            "ETKDGv3   ·   Stereo features checked   {}   ·   Original unchanged",
            result["checked"]
        );
        self.v.reset();
        self.v.camera.rot = glam::Quat::IDENTITY;
        self.v.revision += 1;
    }
    pub fn show_document(&mut self, ui: &mut Ui) {
        let mut m = self.records[self.record].clone();
        if self.editor.active() {
            self.editor.trace(ui, &mut m);
            self.v.stereo.clear();
            let (c, r) = m.display_bounds(self.v.camera.rot);
            self.v.render(
                ui,
                10,
                None,
                c,
                r,
                None,
                format!("edit/{}", self.editor.frame),
                &m,
                None,
                None,
                None,
            );
            self.v.picked = None;
            return;
        }

        let doc = &mut self.document;
        let wide = ui.available_width() >= 510.;
        ui.horizontal_wrapped(|ui| {
            if doc.drawing.is_some() {
                for (i, label) in ["Both", "2D drawing", "Coordinates"].iter().enumerate() {
                    ui.selectable_value(&mut doc.mode, i, *label);
                }
            }
            if jobs::extended_reader() {
                if doc.generated.is_some() && doc.mode != 1 {
                    ui.toggle_value(&mut doc.use_generated, "Generated 3D");
                    if doc.use_generated && !list(&doc.stereo).is_empty() {
                        ui.checkbox(&mut doc.show_stereo, "Stereo labels");
                    }
                } else if doc.generated.is_none()
                    && ui
                        .add_enabled(
                            !self.jobs.busy() && self.file_error.is_none(),
                            primary_button(ui, "Generate 3D"),
                        )
                        .on_hover_text(
                            "Build a separate conformer and check specified stereochemistry",
                        )
                        .clicked()
                {
                    doc.notice.clear();
                    self.jobs.submit(
                        serde_json::json!({"action":"study_conformer","ligand":self.source,
                        "record":self.record,"suffix":crate::study::suffix(&self.file)}),
                    );
                }
            }
            if ui.button("Reset view").clicked() {
                self.v.reset();
                self.v.camera.rot = glam::Quat::IDENTITY;
            }
        });
        if !doc.notice.is_empty() && (doc.use_generated || doc.generated.is_none()) {
            small(ui, &doc.notice);
        }
        self.v.stereo.clear();
        let descriptor = if doc.use_generated {
            m.xyz = doc.generated.as_ref().unwrap().clone();
            if doc.show_stereo {
                for label in list(&doc.stereo) {
                    let a = label[0].as_u64().unwrap() as usize;
                    let b = label[1].as_u64().unwrap() as usize;
                    self.v.stereo.push((
                        (m.xyz[a] + m.xyz[b]) * 0.5,
                        label[2].as_str().unwrap().into(),
                    ));
                }
            }
            "Generated 3D   ·   Drag to rotate"
        } else if doc.info["records"][self.record]["spatial"] == true {
            "Supplied 3D   ·   Drag to rotate"
        } else {
            "Flat input   ·   Supplied coordinates"
        };
        if let Some(i) = self.selected {
            m.guides.push((m.xyz[i], m.xyz[i]));
        }
        let mut coords = |ui: &mut Ui| {
            ui.vertical_centered(|ui| small(ui, descriptor));
            let (c, r) = m.display_bounds(self.v.camera.rot);
            self.v.render(
                ui,
                10,
                None,
                c,
                r.max(1.),
                None,
                format!("{}{:?}{}", self.record, self.selected, doc.use_generated),
                &m,
                None,
                None,
                None,
            )
        };
        if let Some(tex) = &doc.drawing {
            let draw = |ui: &mut Ui| {
                ui.vertical_centered(|ui| small(ui, "2D drawing   ·   Check stereochemistry"));
                let size = ui.available_size();
                let scale = (size.x / 850.).min(size.y / 650.).max(0.01);
                ui.centered_and_justified(|ui| {
                    ui.add(egui::Image::new((tex.id(), tex.size_vec2() * scale)).corner_radius(12));
                });
            };
            match doc.mode {
                1 => draw(ui),
                2 => coords(ui),
                _ if wide => ui.columns(2, |cols| {
                    draw(&mut cols[0]);
                    coords(&mut cols[1]);
                }),
                _ => {
                    ui.allocate_ui(
                        egui::vec2(ui.available_width(), ui.available_height() * 0.46),
                        draw,
                    );
                    coords(ui);
                }
            }
        } else {
            coords(ui);
        }
        if let Some(i) = self.v.picked.take().filter(|_| !self.jobs.busy()) {
            self.editor.select(&m.symbols[i]);
            self.selected = Some(i);
            self.inspector = true;
            ui.ctx().request_repaint();
        }
    }
}
