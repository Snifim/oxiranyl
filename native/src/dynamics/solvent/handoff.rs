//! Snapshot the selected docking result. A new pose or chemistry choice clears consent.
use super::*;
use std::collections::BTreeMap;

pub(super) struct Transfer {
    archive: J,
    index: usize,
    histidines: BTreeMap<String, String>,
    ready: J,
    confirmed: bool,
    camera: render::Camera,
    drawing: Option<render::Draw>,
    bounds: (Vec3, f32),
}
impl Transfer {
    fn new(archive: &J, index: usize) -> Self {
        let model = &archive["model"];
        let histidines = list(&model["rows"])
            .iter()
            .zip(list(&model["labels"]))
            .filter(|(_, names)| names[0] == "HIS")
            .map(|(r, _)| (r[1].to_string(), "HIE".into()))
            .collect();
        Self {
            archive: archive.clone(),
            index,
            histidines,
            ready: J::Null,
            confirmed: false,
            camera: Default::default(),
            drawing: None,
            bounds: (Vec3::ZERO, 1.),
        }
    }
    fn preview(&mut self, ui: &mut Ui, renderer: &Arc<render::Renderer>) {
        if self.drawing.is_none() {
            let m = crate::data::Molecule::pose(&self.archive, self.index);
            if m.xyz.is_empty() {
                return;
            }
            self.bounds = m.bounds();
            let mut model = mesh::Mesh::default();
            m.draw_tinted(&mut model, false, false, None);
            self.drawing = renderer.upload(&model);
        }
        ui.horizontal_wrapped(|ui| {
            muted(ui, "Docked ligand   ·   Drag to rotate");
            if ui.small_button("Reset").clicked() {
                self.camera.reset_view();
            }
        });
        let size = egui::vec2(
            ui.available_width(),
            if self.ready.is_object() { 170. } else { 230. },
        );
        ui.allocate_ui(size, |ui| {
            self.camera.show(
                ui,
                renderer,
                self.drawing.iter().cloned().collect(),
                None,
                None,
                None,
                None,
                Some(false),
                None,
                0.,
                self.bounds.0,
                self.bounds.1 * 1.12,
            );
        });
    }
    pub(super) fn source_summary(&self)->String{
        let pose=self.pose();
        format!("Docking · {} · run {} · pose {} · output {}",
            raw(&self.archive["review"]["formula"]),pose["run"],pose["rank"],
            raw(&self.archive["outputSHA256"]).chars().take(12).collect::<String>())
    }
    fn pose(&self) -> &J {
        &self.archive["poses"][self.index]
    }
    fn request(&self) -> J {
        json!({"op":"prepare","index":self.index,"study":self.archive,
               "histidines":self.histidines,"confirmed":true})
    }
    pub(super) fn accept(&mut self, mut reply: J) -> Result<(), String> {
        self.ready = J::Null;
        self.confirmed = false;
        let r = &reply["review"];
        let mut src = reply["package"]["source"].clone();
        if src.is_object() {
            // The package digest is computed over the package including its source.
            src["preparation"] = r["preparation"].clone();
        }
        if r["histidines"] != json!(self.histidines)
            || report::matching_pose(&src, r, &self.archive) != Some(self.index)
        {
            return Err(
                "Prepared pose differs from the selected study. Send the pose again.".into(),
            );
        }
        self.ready = json!({"review":reply["review"].take(),"package":reply["package"].take()});
        Ok(())
    }
    pub(super) fn plan(&self, mut p: J) -> J {
        let r = &self.ready["review"];
        p["model"] = "docking".into();
        for key in ["formula", "preparation", "run", "rank"] {
            p[key] = r[key].clone();
        }
        p
    }
    pub(super) fn can_start(&self) -> bool {
        self.confirmed && self.ready["package"].is_object()
    }
    pub(super) fn attach(&self, job: &mut J) {
        job["reviewed"] = self.ready["review"]["preparation"].clone();
        job["package"] = self.ready["package"].clone();
    }
}

pub(super) fn chemistry(ui: &mut Ui, r: &J) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 22.;
        metric(
            ui,
            "Protein",
            format!("{}  ·  {} residues", raw(&r["chain"]), r["residues"]),
        );
        metric(ui, "All atoms", r["atomCount"].to_string());
        metric(ui, "Closest pair", format!("{:.2} Å", num(&r["nearest"])));
        metric(ui, "Protein charge", format!("{} e", r["receptorCharge"]));
        metric(ui, "Ligand charge", format!("{} e", r["charge"]));
    });
    muted(
        ui,
        format!(
            "{}   ·   AmberTools {}   ·   RDKit {}",
            raw(&r["field"]),
            raw(&r["ambertools"]),
            raw(&r["rdkit"])
        ),
    );
    if r["addedOXT"] == true {
        ui.label("The terminal OXT was modeled.");
    }
    if let Some(h) = r["histidines"].as_object().filter(|h| !h.is_empty()) {
        muted(
            ui,
            h.iter()
                .map(|(n, t)| format!("{} {n}", raw(t)))
                .collect::<Vec<_>>()
                .join("   ·   "),
        );
    }
    muted(ui,"Charged termini   ·   Reduced cysteines   ·   Source waters replaced with TIP3P");
    ui.label(format!(
        "LEaP warnings   {}   ·   GAFF2 may include analogous or default terms.",
        r["warnings"]
    ));
    ui.collapsing("Parameters and warnings", |ui| {
        for note in list(&r["notes"]) {
            muted(ui, raw(note));
        }
        ui.add(egui::Label::new(RichText::new(raw(&r["terms"])).monospace().small()).wrap());
    });
    ui.collapsing("Ligand atom types and partial charges", |ui| {
        muted(
            ui,
            format!(
                "AM1-BCC sum {:.6} e   ·   rounding correction {:+.7} e per atom",
                num(&r["originalCharge"]),
                num(&r["offset"])
            ),
        );
        egui::Grid::new("charges")
            .striped(true)
            .min_col_width(62.)
            .show(ui, |ui| {
                for text in ["Atom", "GAFF2", "Charge · e"] {
                    ui.strong(text);
                }
                ui.end_row();
                for a in list(&r["ligandAtoms"]) {
                    ui.label(raw(&a[0]));
                    ui.label(raw(&a[1]));
                    ui.monospace(format!("{:+.5}", num(&a[2])));
                    ui.end_row();
                }
            });
    });
    ui.collapsing("Docking source", |ui| {
        ui.label(format!(
            "{}   ·   run {}   ·   pose {}   ·   Vina {:.3} kcal/mol",
            raw(&r["formula"]),
            r["run"],
            r["rank"],
            num(&r["score"])
        ));
        ui.add(egui::Label::new(raw(&r["smiles"])).wrap());
        for (key, name) in [
            ("archive", "Docking archive"),
            ("preparation", "Prepared system"),
        ] {
            muted(ui, format!("{name} SHA-256"));
            ui.add(egui::Label::new(RichText::new(raw(&r[key])).monospace().small()).wrap());
        }
    });
}

impl Study {
    pub(crate) fn available(&self) -> bool {
        self.session.is_none()
    }

    pub(crate) fn from_docking(&mut self, study: Option<&J>, run: usize, index: usize) {
        if !self.available() {
            return;
        }
        self.page = 0;
        self.note.clear();
        self.approved = false;
        self.resume_ok = false;
        // The previous result remains in Local studies. Never display its
        // contacts or trajectories under a new, unprepared pose.
        self.result = J::Null;
        self.playback = Playback::default();
        self.form = Plan::default();
        self.examples_open = study.is_none();
        self.transfer = study.map(|v| Transfer::new(v, index));
        if study.is_none() {
            self.form.run = run + 1;
            self.form.rank = index + 1;
        }
    }
    pub(super) fn prepare_ui(
        &mut self,
        ui: &mut Ui,
        jobs: &Jobs,
        renderer: &Arc<render::Renderer>,
    ) -> bool {
        let Some(t) = self.transfer.as_mut() else {
            return true;
        };
        let mut remove = false;
        let mut submit = false;
        ui.group(|ui| {
            ui.set_width((ui.available_width() - 2.).max(260.));
            if ui.available_width() >= 780. {
                let width = ui.available_width();
                ui.horizontal_top(|ui| {
                    ui.vertical(|ui| {
                        ui.set_width(width * 0.62);
                        t.details(ui, jobs, &mut remove, &mut submit, &mut self.approved);
                    });
                    ui.vertical(|ui| t.preview(ui, renderer));
                });
            } else {
                t.details(ui, jobs, &mut remove, &mut submit, &mut self.approved);
                ui.collapsing("Docked ligand in 3D", |ui| t.preview(ui, renderer));
            }
        });
        ui.add_space(8.);
        if remove {
            self.transfer = None;
            self.examples_open = false;
            self.approved = false;
            self.note.clear();
            return false;
        }
        if submit {
            let req = t.request();
            self.send(req);
            self.note = "Checking atoms and assigning local force-field parameters…".into();
            return false;
        }
        t.ready.is_object()
    }
}

#[test]
fn selected_pose_and_approval_do_not_leak_between_transfers() {
    let mut s = Study::default();
    let hash="1".repeat(64);
    let archive = json!({"schema":"oxiranyl-mac-study/3","action":"dock",
        "archiveSHA256":hash,"outputSHA256":hash,"review":{"receptorSHA256":hash,"modelSHA256":hash,
        "ligandSHA256":hash,"charge":0,"formula":"CH4O","smiles":"CO","excluded":[],
        "heavyAtoms":2,"topology":{"graphToPose":[1,0]}},
        "poses":[{"id":"1.1"},{"id":"2.1","run":2,"rank":1,"score":-0.5}]});
    s.from_docking(Some(&archive), 0, 1);
    let t = s.transfer.as_mut().unwrap();
    let source=json!({"archive":hash,"output":hash,"model":hash,"ligand":hash,"receptor":hash,
        "charge":0,"formula":"CH4O","smiles":"CO","graphToPose":[1,0],"histidines":{},"excluded":[],
        "run":2,"rank":1,"pose":"2.1","score":-0.5});
    let mut r=json!({"package":{"source":source},"review":source});
    r["review"]["preparation"]="a".repeat(64).into();
    for key in ["pose","graphToPose","score","receptor","excluded","charge"] {
        t.accept(r.clone()).unwrap();
        t.confirmed=true;
        let mut changed=r.clone();
        changed["package"]["source"][key]=J::Null;
        assert!(t.accept(changed).is_err());
        assert!(!t.can_start());
    }
    let mut swapped=r.clone();
    swapped["review"]["graphToPose"]=json!([0,1]);
    swapped["package"]["source"]["graphToPose"]=json!([0,1]);
    assert!(t.accept(swapped).is_err());
    t.accept(r).unwrap();
    assert!(!t.can_start());
    t.confirmed = true;
    assert!(t.can_start());
    assert_eq!(t.plan(s.form.as_json())["run"], 2);
    s.approved = true;
    s.from_docking(Some(&archive), 0, 0);
    assert!(!s.approved && !s.transfer.as_ref().unwrap().can_start());
    s.from_docking(None, 2, 3);
    assert!(s.transfer.is_none());
    assert_eq!(s.form.as_json()["run"], 3);
    assert_eq!(s.form.as_json()["rank"], 4);
}

// Opt-in Mac UI test. Only the separate --check-solvent worker writes these samples.
impl Study {
    pub(super) fn custom_check(&mut self, step: usize, first: bool) -> bool {
        if first {
            match step {
                1 => self.send(self.transfer.as_ref().unwrap().request()),
                2 => {
                    let t = self.transfer.as_mut().unwrap();
                    assert_eq!(t.ready["review"]["pose"], "1.2");
                    t.confirmed = true;
                    self.approved = true;
                    self.form = Plan {
                        equil: 25,
                        steps: 50,
                        intervals: 5,
                        repeats: 1,
                        ..Default::default()
                    };
                    self.start_batch();
                }
                4 => self.page = 3,
                5 => self.page = 5,
                6 => {
                    self.page = 4;
                    self.explore.graph = Graph::Fragments;
                }
                _ => (),
            }
        }
        if self.session.is_some() {
            return step == 2 && self.progress["info"].is_object();
        }
        assert!(self.note.is_empty(), "{}", self.note);
        if step >= 3 {
            assert_eq!(self.result["chemistry"]["pose"], "1.2");
            assert_eq!(list(&self.result["runs"]).len(), 2);
            assert_eq!(self.playback.len(), 6);
        }
        true
    }
}

impl Transfer {
    fn details(
        &mut self,
        ui: &mut Ui,
        jobs: &Jobs,
        remove: &mut bool,
        submit: &mut bool,
        approved: &mut bool,
    ) {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!(
                "{}   ·   Run {}   ·   Pose {}",
                raw(&self.archive["formula"]),
                self.pose()["run"],
                self.pose()["rank"]
            ));
            muted(
                ui,
                format!("Vina {:.3} kcal/mol", num(&self.pose()["score"])),
            );
            *remove = ui.button("Remove pose").clicked();
        });
        let m = &self.archive["model"];
        let chain = if m["chains"] == 1 {
            format!("chain {}", raw(&m["rows"][0][0]))
        } else {
            format!("{} chains", m["chains"])
        };
        muted(
            ui,
            format!(
                "{} residues   ·   {}   ·   {} ligand heavy atoms   ·   formal charge {} e",
                m["residues"],
                chain,
                self.archive["review"]["heavyAtoms"],
                self.archive["review"]["charge"]
            ),
        );
        ui.add(
            egui::Label::new(
                RichText::new(raw(&self.archive["smiles"]))
                    .monospace()
                    .small(),
            )
            .wrap(),
        );
        ui.separator();
        if self.ready.is_object() {
            chemistry(ui, &self.ready["review"]);
            ui.horizontal_wrapped(|ui| {
                if ui.button("Edit chemistry").clicked() {
                    self.ready = J::Null;
                    self.confirmed = false;
                    *approved = false;
                }
                if self.ready.is_object() {
                    ui.checkbox(
                        &mut self.confirmed,
                        "I reviewed the pose, charges, parameters and warnings",
                    );
                }
            });
        } else {
            ui.strong("Review chemistry");
            ui.label("One complete protein chain   ·   Noncovalent ligand   ·   Charged termini");
            muted(ui,"Assumed states   ·   Asp and Glu −1   ·   Lys and Arg +1   ·   Reduced cysteines   ·   No pH prediction");
            muted(ui,"Hydrogens are rebuilt. Missing terminal OXT can be added. Source waters are replaced. The ligand retains its drawn protonation and docking coordinates.");
            if !self.histidines.is_empty() {
                ui.add_space(5.);
                muted(ui, "Review each histidine   ·   HIE ε   ·   HID δ   ·   HIP both (+1)");
                ui.horizontal_wrapped(|ui| {
                    for (num, choice) in &mut self.histidines {
                        egui::ComboBox::from_id_salt(("his", num))
                            .width(100.)
                            .selected_text(format!("{num}   {choice}"))
                            .show_ui(ui, |ui| {
                                for state in ["HIE", "HID", "HIP"] {
                                    ui.selectable_value(choice, state.to_owned(), state);
                                }
                            });
                    }
                });
            }
            ui.add_space(6.);
            ui.horizontal_wrapped(|ui| {
                *submit = ui
                    .add_enabled(!jobs.busy(), crate::primary_button(ui, "Prepare complex"))
                    .clicked();
                muted(
                    ui,
                    "Offline   ·   ff14SB and GAFF2 with AM1-BCC   ·   No simulation yet",
                );
            });
        }
    }
}
