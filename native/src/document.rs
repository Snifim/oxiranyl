use super::*;
use base64::{engine::general_purpose::STANDARD, Engine};

#[derive(Default)]
pub struct Document {
    pending: Option<(String, String, usize)>,
    info: J,
    drawing: Option<egui::TextureHandle>,
    mode: usize,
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
            self.record = index;
            self.selected = None;
            self.document.drawing = drawing;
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
                if self.tab != 2 {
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
    pub fn show_document(&mut self, ui: &mut Ui) {
        let mut m = self.records[self.record].clone();
        let (c, r) = m.bounds();
        if let Some(i) = self.selected {
            m.guides.push((m.xyz[i], m.xyz[i]))
        }
        let doc = &mut self.document;
        let wide = ui.available_width() >= 510.;
        ui.horizontal_wrapped(|ui| {
            if doc.drawing.is_some() {
                for (i, label) in ["Both", "2D drawing", "Coordinates"].iter().enumerate() {
                    ui.selectable_value(&mut doc.mode, i, *label);
                }
            }
            if ui.button("Reset view").clicked() {
                self.v.reset();
                self.v.camera.rot = glam::Quat::IDENTITY;
            }
        });
        let mut coords = |ui: &mut Ui| {
            small(ui, "Supplied coordinates  ·  Drag to rotate");
            self.v.render(
                ui,
                10,
                None,
                c,
                r.max(1.),
                None,
                format!("{}{:?}", self.record, self.selected),
                &m,
                None,
                None,
                None,
            )
        };
        if let Some(tex) = &doc.drawing {
            let draw = |ui: &mut Ui| {
                small(ui, "2D drawing  ·  Check stereochemistry");
                let size = ui.available_size();
                let scale = (size.x / 850.).min(size.y / 650.).max(0.01);
                ui.centered_and_justified(|ui| {
                    ui.add(egui::Image::new((tex.id(), tex.size_vec2() * scale)).corner_radius(10));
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
    }
}
