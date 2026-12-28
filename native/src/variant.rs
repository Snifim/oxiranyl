use super::*;

pub const ELEMENTS: [&str; 6] = ["C", "N", "O", "F", "Cl", "Br"];
type Source = (String, String, usize);

#[derive(Default)]
pub struct Editor {
    pub preview: J,
    replacement: usize,
    pub frame: usize,
    next: Option<f64>,
    pub error: Option<String>,
    undo: Option<Source>,
    applying: bool,
}

impl Editor {
    pub fn active(&self) -> bool {
        !self.preview.is_null()
    }
    pub fn loaded(&mut self) {
        let undo = if self.applying {
            self.undo.take()
        } else {
            None
        };
        *self = Self {
            undo,
            ..Self::default()
        };
    }
    pub fn clear(&mut self) {
        self.preview = J::Null;
        self.error = None;
        self.next = None;
        self.frame = 0;
    }
    pub fn select(&mut self, symbol: &str) {
        self.clear();
        self.replacement = if symbol == "N" { 0 } else { 1 };
    }
    pub fn ready(&mut self, result: J, status: &str) {
        self.clear();
        if list(&result["frames"]).is_empty() {
            self.error = Some(status.to_owned());
        } else {
            self.frame = list(&result["frames"]).len() - 1;
            self.preview = result;
        }
    }

    pub fn display_key(&self, parent:String) -> String {
        if !self.active() {return parent;}
        format!("{parent}/variant/{}/{}/{}", self.preview["atom"],
                self.preview["element"].as_str().unwrap_or_default(),self.frame)
    }

    pub fn play_from_pose(&mut self) {
        self.frame=0;
        self.next=Some(0.);
    }

    pub fn trace(&mut self, ui: &mut Ui, m: &mut Molecule) {
        let now = ui.input(|i| i.time);
        let rows = list(&self.preview["frames"]);
        let last = rows.len() - 1;
        let a = self.preview["atom"].as_u64().unwrap() as usize;
        m.symbols[a] = self.preview["element"].as_str().unwrap().into();
        // The editor substitutes a neutral atom connected by single bonds.
        // Only the source record has checked atom annotations until reimport.
        m.topology.labels.clear();
        if let Some(next) = self.next {
            if next==0. { self.next=Some(now+0.12); } else if now >= next {
                self.frame = (self.frame + 1).min(last);
                self.next = (self.frame < last).then_some(now + 0.12);
            }
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(30));
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .button(if self.next.is_some() {
                    "Pause"
                } else if self.frame == last {
                    "Replay"
                } else {
                    "Play"
                })
                .clicked()
            {
                if self.next.is_some() {
                    self.next = None
                } else {
                    if self.frame == last {
                        self.frame = 0
                    }
                    self.next = Some(now + 0.12);
                    ui.ctx().request_repaint();
                }
            }
            if ui
                .add(egui::Slider::new(&mut self.frame, 0..=last).text("Frame"))
                .changed()
            {
                self.next = None
            }
            ui.label(format!(
                "MMFF94   ·   {:.3} kcal/mol",
                num(&rows[self.frame]["energy"])
            ));
        });
        if self.preview["pose"].is_number(){
            small(ui,"Isolated MMFF94 steps in the original frame. The protein exerts no forces. This is not a docking search or dynamics.");
        } else {
            small(ui,"Isolated molecule   ·   Recorded minimization steps. No protein, binding energy or time scale.");
        }
        m.xyz = list(&rows[self.frame]["xyz"]).iter().map(vec3).collect();
    }
}

impl App {
    pub fn edit_panel(&mut self, ui: &mut Ui) {
        if !jobs::extended_reader() || self.file_error.is_some() {
            return;
        }
        ui.separator();
        ui.heading("Change atom");
        let busy = self.jobs.busy();
        if self.editor.active() {
            let p = &self.editor.preview;
            ui.strong(format!(
                "Atom {}   ·   {} → {}",
                p["atom"].as_u64().unwrap() + 1,
                p["before"].as_str().unwrap(),
                p["element"].as_str().unwrap()
            ));
            ui.label(format!(
                "{} → {}   ·   MMFF94 converged",
                p["sourceFormula"].as_str().unwrap(),
                p["formula"].as_str().unwrap()
            ));
            small(ui,"The viewer shows a preview. Apply uses the final frame as a new Workspace molecule. The original file stays unchanged.");
            let block = p["block"].as_str().unwrap().to_owned();
            ui.add_enabled_ui(!busy, |ui| {
                ui.horizontal_wrapped(|ui| {
                    if ui.add(primary_button(ui, "Apply as copy")).clicked() {
                        self.editor.undo =
                            Some((self.file.clone(), self.source.clone(), self.record));
                        self.editor.applying = true;
                        self.request_file("Variant.mol".into(), block.clone(), 0);
                    }
                    if ui.button("Save MOL…").clicked() {
                        self.jobs.status = save("variant.mol", block.as_bytes());
                    }
                    if ui.button("Discard").clicked() {
                        self.editor.clear();
                        self.v.revision += 1;
                    }
                });
            });
        } else {
            if let Some(index) = self.selected {
                let symbol = self.records[self.record].symbols[index].clone();
                ui.horizontal_wrapped(|ui|{
                    ui.label(format!("{} {}  →",index+1,symbol));
                    let k=&mut self.editor.replacement;
                    appearance::dropdown(ui,"element",78.,ELEMENTS[*k],|ui|{
                        for (i,s) in ELEMENTS.iter().enumerate(){ui.selectable_value(k,i,*s);}
                    });
                    let target=ELEMENTS[*k];
                    if ui.add_enabled(!busy && target!=symbol,primary_button(ui,"Preview")).clicked(){
                        self.editor.error=None;
                        self.jobs.submit(serde_json::json!({"action":"study_edit","ligand":self.source,"record":self.record,
                            "suffix":study::suffix(&self.file),"atom":index,"element":target}));
                    }
                });
                small(ui,"Choose a neutral atom with single bonds. Review the new formula and implicit hydrogens.");
            } else {
                small(
                    ui,
                    "Click an atom in the coordinate view or select a row below. Drag to rotate.",
                );
            }
            if busy && self.jobs.action == "study_edit" {
                ui.spinner();
                ui.label("Checking this substitution…");
            }
            if let Some(e) = &self.editor.error {
                ui.colored_label(appearance::error(ui.visuals().dark_mode), e);
            }
            if self.editor.undo.is_some() {
                ui.add_enabled_ui(!busy, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        if ui.button("Undo edit").clicked() {
                            let (name, text, idx) = self.editor.undo.clone().unwrap();
                            self.request_file(name, text, idx);
                        }
                        if ui.button("Save MOL…").clicked() {
                            self.jobs.status = save("variant.mol", self.source.as_bytes());
                        }
                    });
                });
            }
            if ui
                .add_enabled(!busy, egui::Button::new("Open in BBB"))
                .clicked()
            {
                self.tab = 5;
            }
        }
        ui.separator();
    }
}

#[test]
fn paused_edits_and_saved_pose_have_distinct_contact_keys() {
    let mut e=Editor::default();
    let parent=String::from("custom/model/pose/0/0");
    e.preview=serde_json::json!({"atom":1,"element":"N"});
    assert_ne!(e.display_key(parent.clone()),parent);
    e.preview["element"]=serde_json::json!("F");
    assert_eq!(e.display_key(parent.clone()),format!("{parent}/variant/1/F/0"));
    e.clear();
    assert_eq!(e.display_key(parent.clone()),parent);
}
