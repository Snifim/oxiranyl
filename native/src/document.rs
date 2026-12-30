use super::*;
mod checks;
use base64::{engine::general_purpose::STANDARD, Engine};
#[cfg(target_os = "macos")]
pub(crate) use checks::source_hash;

#[derive(Default)]
pub struct Document {
    pending: Option<(String, String, usize)>,
    info: J,
    drawing: Option<egui::TextureHandle>,
    mode: usize,
    generated: Option<Vec<glam::Vec3>>,
    use_generated: bool,
    show_stereo: bool,
    stereo: Vec<(usize, usize, String)>,
    conformer: Option<checks::Pending>,
    generate_after_preview: bool,
    notice: String,
    failed: bool,
}

fn source_geometry(source:&str,index:usize,coords:&[glam::Vec3])->&'static str {
    // Legacy MOL and the synthetic startup fixture have no extended inspection.
    let header=source.split("$$$$").nth(index).and_then(|s| {
        let rec=if index==0 {s} else {s.strip_prefix("\r\n").or_else(||s.strip_prefix('\n')).unwrap_or(s)};
        rec.lines().nth(1)?.get(20..22)
    });
    if header == Some("3D") && coords.first().is_some_and(|p| coords.iter().any(|q|(p.z-q.z).abs()>1e-5)) {
        "Supplied 3D · Geometry unverified"
    }else{
        "Source coordinates · Dimension unverified"
    }
}
#[test]
fn initial_sample_and_missing_metadata_are_never_labeled_flat(){
    let m=read_mols(SAMPLE).unwrap();
    assert!(source_geometry(SAMPLE,0,&m[0].xyz).starts_with("Supplied 3D"));
    assert!(source_geometry("",0,&m[0].xyz).contains("unverified"));
}
impl Document {
    fn flat_with_drawing(&self, record: usize) -> bool {
        self.drawing.is_some() && self.info["records"][record]["spatial"] == false
    }
    fn generation_failed(&mut self, flat_drawing: bool, reason: String) {
        self.failed = true;
        self.notice = reason;
        if flat_drawing && self.generated.is_none() {
            self.mode = 1;
        }
    }
    pub(super) fn generated_points(&self) -> Option<&[glam::Vec3]> {
        if self.use_generated && self.mode != 1 {
            self.generated.as_deref()
        } else {
            None
        }
    }
    pub fn reveal_original(&mut self) {
        self.use_generated = false;
        self.mode = 0;
    }
    pub fn reveal_coordinates(&mut self) {
        if self.mode == 1 {
            self.mode = 0;
        }
    }

    pub(super) fn property_drawing(&self, ui: &mut Ui, index: usize) {
        if let Some(texture) = &self.drawing {
            ui.add_space(16.);
            let w = ui.available_width().min(410.).min(ui.ctx().screen_rect().height() * 0.52);
            ui.add(egui::Image::new((texture.id(), egui::vec2(w, w * 650. / 850.))).corner_radius(12));
            small(ui, &format!("Record {}   ·   2D drawing", index + 1));
        }
    }
    pub(super) fn check_stereo_refusal(&self) {
        assert!(self.failed && self.generated.is_none() && self.mode == 1);
        assert!(self.notice.contains("Unassigned stereochemistry"), "{}", self.notice);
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

pub(crate) struct Prepared {
    records: Vec<Molecule>,
    info: J,
    drawing: Option<egui::TextureHandle>,
}
impl Prepared {
    pub(crate) fn identity(&self) -> &J {
        &self.info["identity"]
    }

    pub(crate) fn show_drawing(&self, ui:&mut Ui) {
        if let Some(drawing)=&self.drawing {
            let w=ui.available_width().min(265.).min(ui.ctx().screen_rect().height()*0.4);
            ui.vertical_centered(|ui|{
                ui.add(egui::Image::new(drawing).fit_to_exact_size(egui::vec2(w,w*650./850.)).corner_radius(8));
            });
        }
    }

    pub fn parse(
        name: &str,
        text: &str,
        index: usize,
        atom: Option<usize>,
        extended: Option<(&egui::Context, J)>,
    ) -> Result<Self, String> {
        let (records, info, drawing) = if let Some((ctx, mut info)) = extended {
            let records = checks::preview(name, text, index, &info)
                .ok_or("Invalid or mismatched structure preview.")?;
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
            (records, info, drawing)
        } else {
            (read_mols(text)?, J::Null, None)
        };
        let mol = records.get(index).ok_or("Invalid record number.")?;
        if mol.xyz.is_empty() || atom.is_some_and(|i| i >= mol.xyz.len()) {
            return Err("Invalid structure or selected atom.".into());
        }
        Ok(Self {
            records,
            info,
            drawing,
        })
    }
}
impl App {
    pub fn document_is_legacy(&self) -> bool {
        self.document.info.is_null()
    }
    pub fn install_document(
        &mut self,
        name: String,
        text: String,
        index: usize,
        prepared: Prepared,
    ) {
        self.jobs.input_generation += 1;
        let same = name == self.file && text == self.source && self.projects.origin.is_null();
        if !same {
            self.jobs.props = J::Null;
            self.jobs.report = J::Null;
            self.jobs.property_error = None;
        }
        self.document = Document {
            info: prepared.info,
            drawing: prepared.drawing,
            mode: if same { self.document.mode } else { 0 },
            ..Default::default()
        };
        self.file = name;
        self.source = text;
        self.records = prepared.records;
        self.editor.loaded();
        self.bbb_images.clear();
        self.bbb_pending = None;
        self.bbb = J::Null;
        self.bbb_error = None;
        self.file_error = None;
        self.projects.origin = J::Null;
        self.record = index;
        self.selected = None;
        self.v.revision += 1;
        self.shell.reset_workspace();
        self.jobs.status = format!("Opened {}", self.file);
    }
    pub fn request_file(&mut self, name: String, text: String, index: usize) {
        if self.jobs.busy() {
            self.jobs.status = "Finish the current operation first.".into();
            return;
        }
        if self.jobs.preview_file(&name, &text, index) {
            self.document.pending = Some((name, text, index));
            self.jobs.status = "Reading structure…".into();
        } else {
            self.load_record(name, text, index)
        }
    }
    pub fn finish_document(&mut self, ctx: &egui::Context) {
        if self.jobs.busy() {
            return;
        }
        if self.finish_recovery_preview(ctx) {
            return;
        }
        if let Some((name, text, index)) = self.document.pending.take() {
            let info = self.jobs.preview.take();
            let generate = std::mem::take(&mut self.document.generate_after_preview);
            if info.is_null() {
                self.open_error(self.jobs.status.clone());
                return;
            }
            match Prepared::parse(&name, &text, index, None, Some((ctx, info))) {
                Err(e) => {
                    self.open_error(e);
                    return;
                }
                Ok(doc) => self.install_document(name, text, index, doc),
            }
            if generate {
                self.generate_conformer();
                return;
            }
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
        }
        self.records[self.record].inspect_topology(ui);
    }
    pub fn generate_conformer(&mut self) {
        if self.jobs.busy() {
            return;
        }
        if self.document_is_legacy() {
            if jobs::extended_reader() {
                self.request_file(self.file.clone(), self.source.clone(), self.record);
                self.document.generate_after_preview = self.document.pending.is_some();
            }
            return;
        }
        let doc = &mut self.document;
        let pending = checks::Pending::new(&self.source, &doc.info["identity"]);
        self.jobs.submit(serde_json::json!({"action":"study_conformer","ligand":self.source,
            "record":self.record,"suffix":study::suffix(&self.file),"request":pending.request,"identity":pending.identity}));
        doc.conformer = Some(pending);
        doc.failed = false;
        doc.notice.clear();
    }
    pub(crate) fn reopen_conformer(&mut self, mut result: J) {
        let pending = checks::Pending::new(&self.source, &self.document.info["identity"]);
        result["request"] = pending.request.into();
        self.document.conformer = Some(pending);
        self.conformer_ready(result);
    }
    pub fn conformer_ready(&mut self, result: J) {
        let doc = &mut self.document;
        if let Some(id) = result["request"].as_u64() {
            if doc.conformer.as_ref().is_some_and(|p| p.request != id) {
                return;
            }
        }
        let Some(pending) = doc.conformer.take() else {
            return;
        };
        let Some((coords, stereo)) = pending.accept(
            &result,
            &self.source,
            self.record,
            &doc.info,
            self.records[self.record].xyz.len(),
        ) else {
            let reason = if result.is_null() && !self.jobs.status.trim().is_empty() {
                self.jobs.status.clone()
            } else {
                "3D result did not match this structure. Original retained.".into()
            };
            doc.generation_failed(doc.flat_with_drawing(self.record), reason);
            self.jobs.status.clear();
            return;
        };
        doc.generated = Some(coords);
        doc.stereo = stereo;
        doc.use_generated = true;
        doc.show_stereo = true;
        doc.mode = 0;
        doc.failed = false;
        let provenance = result["embedding"].as_array().and_then(|a| {
            let seed = a.last()?["seed"].as_u64()?;
            Some(format!("   ·   Seed {seed}   ·   Attempt {}", a.len()))
        }).unwrap_or_default();
        doc.notice = format!(
            "ETKDGv3{provenance}   ·   {} stereo checks   ·   Original unchanged", doc.stereo.len()
        );
        self.shell.reset_workspace();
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
        let mut generate = false;
        let wide = ui.available_width() >= 510.;
        let flat = doc.flat_with_drawing(self.record);
        ui.horizontal_wrapped(|ui| {
            if doc.drawing.is_some() {
                let coords = if flat && !doc.use_generated { "Source XY" } else { "Coordinates" };
                for (i, label) in ["Both", "2D drawing", coords].iter().enumerate() {
                    ui.selectable_value(&mut doc.mode, i, *label);
                }
            }
            if jobs::extended_reader() {
                if doc.generated.is_some() && doc.mode != 1 {
                    ui.toggle_value(&mut doc.use_generated, "Generated 3D");
                    if doc.use_generated && !doc.stereo.is_empty() {
                        ui.checkbox(&mut doc.show_stereo, "Stereo labels");
                    }
                } else if doc.generated.is_none()
                    && ui
                        .add_enabled(
                            !self.jobs.busy() && self.file_error.is_none(),
                            primary_button(ui, if doc.conformer.is_some() { "Building 3D…" } else { "Generate 3D" }),
                        )
                        .on_hover_text(
                            "Build a separate conformer and check specified stereochemistry",
                        )
                        .clicked()
                {
                    generate = true;
                }
            }
            if doc.mode != 1 && ui.button("Reset view").clicked() {
                self.v.camera.reset_view();
                self.v.camera.rot = glam::Quat::IDENTITY;
            }
        });
        if generate {
            self.generate_conformer();
            return;
        }
        if doc.failed {
            ui.colored_label(appearance::error(ui.visuals().dark_mode), "3D generation unavailable");
            ui.label(&doc.notice);
            if flat && doc.mode == 1 {
                small(ui, "Showing the 2D drawing. Source XY inspects the original flat coordinates.");
            }
        } else if !doc.notice.is_empty() && doc.use_generated && doc.mode != 1 {
            small(ui, &doc.notice);
        } else if flat && !doc.use_generated && doc.conformer.is_none() {
            small(ui, "2D input   ·   Generate 3D creates a separate conformer and checks the specified stereo.");
        }
        self.v.stereo.clear();
        let descriptor = if doc.use_generated {
            m.xyz = doc.generated.as_ref().unwrap().clone();
            if doc.show_stereo {
                for (a, b, code) in &doc.stereo {
                    if let (Some(p), Some(q)) = (m.xyz.get(*a), m.xyz.get(*b)) {
                        self.v.stereo.push(((*p + *q) * 0.5, code.clone()));
                    }
                }
            }
            "Generated 3D   ·   Drag to rotate"
        } else if doc.info["records"][self.record]["spatial"] == true {
            "Supplied 3D   ·   Drag to rotate"
        } else if doc.info["records"][self.record]["spatial"] == false {
            "Flat drawing · No generated conformer"
        } else {
            source_geometry(&self.source, self.record, &m.xyz)
        };
        if let Some(i) = self.selected {
            m.guides.push((m.xyz[i], m.xyz[i]));
            self.v.stereo.push((
                m.xyz[i],
                format!("{} {} · {}", i + 1, m.symbols[i], m.topology.atom(i)),
            ));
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

#[test]
fn stage_selected_record_and_atom_for_both_readers() {
    use serde_json::json;
    let text = include_str!("../../examples/pair.sdf");
    let legacy = |i, atom| Prepared::parse("pair.sdf", text, i, Some(atom), None);
    assert_eq!(legacy(1, 1).unwrap().records.len(), 2);
    assert!(legacy(2, 0).is_err() && legacy(0, 2).is_err());
    let ctx = egui::Context::default();
    let label = json!({"charge":0,"isotope":0,"stereo":"CHI_UNSPECIFIED"});
    let row = json!({"name":"one","atoms":["C","O"],"labels":[label,label],"xyz":[[0,0,0],[1,0,0]],"bonds":[[0,1,1,"STEREONONE","NONE"]]});
    #[cfg(target_os = "macos")]
    let hash = source_hash(text);
    #[cfg(not(target_os = "macos"))]
    let hash = "1".repeat(64);
    let mut info = json!({"identity":{"suffix":".sdf","record":1,"sourceSHA256":hash,"graphSHA256":"b".repeat(64)},"records":[row,row]});
    info["records"][1]["name"] = json!("two");
    let parse = |v, i, a| Prepared::parse("pair.sdf", text, i, Some(a), Some((&ctx, v)));
    assert_eq!(parse(info.clone(), 1, 1).unwrap().records[1].name, "two");
    assert!(parse(info.clone(), 0, 0).is_err() && parse(info.clone(), 1, 3).is_err());
    assert!(parse(J::Null, 1, 0).is_err());
    info["records"][0]["bonds"][0][0] = json!(5);
    assert!(parse(info, 1, 0).is_err());
}

#[test]
fn coordinate_basis_tracks_display_and_failure() {
    let mut doc = Document::default();
    doc.generation_failed(true, "flat".into());
    assert!(doc.failed && doc.mode == 1);
    assert!(doc.generated_points().is_none());
    doc.reveal_coordinates();
    doc.generation_failed(false, "spatial".into());
    assert_eq!(doc.mode, 0);
    doc.generated = Some(vec![glam::Vec3::Z]);
    doc.use_generated = true;
    assert_eq!(doc.generated_points().unwrap()[0], glam::Vec3::Z);
    doc.mode = 1;
    assert!(doc.generated_points().is_none());
    doc.reveal_original();
    assert!(doc.generated_points().is_none());
}
