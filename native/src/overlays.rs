//! Session-only, frame-locked ligand layers. Never transform or refit a pose.
use super::*;
use glam::Vec3;
const COLORS: [(Vec3, &str); 4] = [
    (Vec3::new(0.85, 0.28, 0.58), "Rose"),
    (Vec3::new(0.20, 0.80, 0.62), "Mint"),
    (Vec3::new(0.58, 0.48, 0.94), "Violet"),
    (Vec3::new(0.96, 0.81, 0.26), "Yellow"),
];

#[derive(PartialEq, Clone, Debug)]
pub enum Frame {
    Tv,
    Abl,
    Local(String, String, [f64; 3], f64),
}

impl Frame {
    pub fn key(system: usize, site: usize, study: &J) -> Option<Self> {
        match system {
            0 | 1 => Some(Self::Tv),
            3 if site == 0 => Some(Self::Tv),
            2 => Some(Self::Abl),
            4 if study["action"] == "dock" => {
                let model = study["model"]["sha256"].as_str()?;
                let rec = study["review"]["receptorSHA256"].as_str()?;
                if ![model, rec]
                    .iter()
                    .all(|s| s.len() == 64 && s.bytes().all(|c| c.is_ascii_hexdigit()))
                    || study["review"]["modelSHA256"] != model
                    || study["receptorSHA256"] != rec
                    || study["review"]["center"] != study["center"]
                    || study["review"]["size"] != study["size"]
                {
                    return None;
                }
                Some(Self::Local(
                    model.into(),
                    rec.into(),
                    [
                        study["center"][0].as_f64()?,
                        study["center"][1].as_f64()?,
                        study["center"][2].as_f64()?,
                    ],
                    study["size"].as_f64()?,
                ))
            }
            _ => None,
        }
    }
}

struct Layer {
    frame: Frame,
    label: String,
    molecule: Molecule,
    visible: bool,
    evidence: pocket::compare::Evidence,
}

#[derive(Default)]
pub struct Stack {
    slots: [Option<Layer>; 4],
    pub version: u64,
    current: Option<Frame>,
    pub comparison: pocket::compare::Panel,
    auto_pin: Option<usize>,
}

impl Stack {
    pub fn activate(&mut self, frame: Option<Frame>) {
        if frame != self.current {
            self.comparison.clear();
            self.current = frame;
            self.version += 1;
        }
    }
    pub fn close_comparison(&mut self) {
        self.comparison.open = false;
        self.comparison.clear();
        if let Some(i) = self.auto_pin.take() {
            self.slots[i] = None;
            self.version += 1;
        }
    }
    pub fn compare_button(
        &mut self,
        ui: &mut Ui,
        e: &pocket::compare::Evidence,
        m: &Molecule,
    ) -> bool {
        if self.current.is_none() {
            ui.label("Contact comparison needs a verified coordinate frame.");
            return false;
        }
        if !ui
            .selectable_label(self.comparison.open, "Compare contacts")
            .on_hover_text("Use a pinned pose as A and change the active pose B")
            .clicked()
        {
            return false;
        }
        ui.close_menu();
        if self.comparison.open {
            self.close_comparison();
            return false;
        }
        if self.count() == 0 {
            if let Some(l) = self
                .slots
                .iter_mut()
                .flatten()
                .find(|l| Some(&l.frame) == self.current.as_ref())
            {
                l.visible = true;
                self.version += 1;
            } else {
                let i = self.slots.iter().position(Option::is_none);
                if !self.capture(e.clone(), m) {
                    return false;
                }
                self.auto_pin = i;
            }
        }
        self.comparison.open = true;
        self.comparison.slot = self
            .slots
            .iter()
            .position(|l| {
                l.as_ref()
                    .is_some_and(|l| Some(&l.frame) == self.current.as_ref() && l.visible)
            })
            .unwrap_or(0);
        true
    }
    pub fn refresh(
        &mut self,
        catalog: Option<&pocket::Catalog>,
        mol: &Molecule,
        e: pocket::compare::Evidence,
    ) {
        if !self.comparison.open {
            return;
        }
        let available = |l: &Option<Layer>| {
            l.as_ref()
                .is_some_and(|l| l.visible && self.current.as_ref() == Some(&l.frame))
        };
        if !available(&self.slots[self.comparison.slot]) {
            if let Some(i) = self.slots.iter().position(available) {
                self.comparison.slot = i;
            }
        }
        if let (Some(c), Some(layer)) = (
            catalog,
            self.slots[self.comparison.slot]
                .as_ref()
                .filter(|l| l.visible && self.current.as_ref() == Some(&l.frame)),
        ) {
            let key = format!(
                "{}:{}:{}:{}",
                self.version, self.comparison.slot, e.label, e.origin
            );
            self.comparison
                .update(key, c, &layer.molecule, &layer.evidence, mol, e);
        } else {
            self.comparison.clear();
        }
    }
    pub fn inspector(&mut self, ui: &mut Ui, status: &mut String) {
        if !self.comparison.open {
            return;
        }
        if self.count() > 1 {
            small(ui,"Choose pin A · other pins return when you click Done.");
            ui.horizontal_wrapped(|ui| {
                for (i, s) in self.slots.iter().enumerate() {
                    if let Some(layer) = s
                        .as_ref()
                        .filter(|l| l.visible && self.current.as_ref() == Some(&l.frame))
                    {
                        if ui
                            .selectable_value(
                                &mut self.comparison.slot,
                                i,
                                format!("Pin {}", i+1),
                            )
                            .on_hover_text(&layer.label)
                            .changed()
                        {
                            self.comparison.clear();
                        }
                    }
                }
            });
        }
        self.comparison.show(ui, status);
    }
    pub fn count(&self) -> usize {
        self.slots
            .iter()
            .flatten()
            .filter(|l| Some(&l.frame) == self.current.as_ref() && l.visible)
            .count()
    }
    #[cfg(test)]
    fn pin(&mut self, label: String, mol: &Molecule) -> bool {
        self.capture(
            pocket::compare::Evidence {
                label,
                ..Default::default()
            },
            mol,
        )
    }
    pub(crate) fn capture(&mut self, evidence: pocket::compare::Evidence, mol: &Molecule) -> bool {
        let Some(frame) = self.current.clone() else {
            return false;
        };
        if mol.xyz.is_empty()
            || self.slots.iter().flatten().any(|l| {
                l.frame == frame && l.molecule.xyz == mol.xyz && l.molecule.symbols == mol.symbols
            })
        {
            return false;
        }
        let Some(slot) = self.slots.iter_mut().find(|s| s.is_none()) else {
            return false;
        };
        let mut molecule = mol.clone();
        molecule.marker = None;
        molecule.stretch.clear();
        *slot = Some(Layer {
            frame,
            label: evidence.label.clone(),
            evidence,
            molecule,
            visible: true,
        });
        self.version += 1;
        true
    }
    pub fn reference(&self) -> Option<&Molecule> {
        if !self.comparison.active() {
            return None;
        }
        self.slots
            .get(self.comparison.slot)?
            .as_ref()
            .filter(|layer| layer.visible && Some(&layer.frame) == self.current.as_ref())
            .map(|layer| &layer.molecule)
    }
    pub fn paint(&self, mesh: &mut mesh::Mesh, show_contacts: bool) {
        if let Some(reference) = self.reference() {
            if show_contacts {
                self.comparison.paint(mesh);
            }
            reference.draw_pose(mesh,true,pocket::compare::ROSE,false);
            return;
        }
        for (i, slot) in self.slots.iter().enumerate() {
            if let Some(layer) = slot
                .as_ref()
                .filter(|l| l.visible && self.current.as_ref() == Some(&l.frame))
            {
                layer
                    .molecule
                    .draw_tinted(mesh, true, false, Some(COLORS[i].0));
            }
        }
    }

    pub fn controls(&mut self, ui: &mut Ui, evidence: &pocket::compare::Evidence, mol: &Molecule) {
        ui.menu_button(format!("Overlays · {}",self.count()),|ui|{
            ui.set_width(288.);
            ui.heading("Compare ligands");
            small(ui,"Pin the current ligand, then switch pose, ligand or study. Only matching pockets are shown.");
            let can_pin=self.current.is_some() && self.slots.iter().any(Option::is_none)
                && !self.slots.iter().flatten().any(|l|Some(&l.frame)==self.current.as_ref() && l.molecule.xyz==mol.xyz && l.molecule.symbols==mol.symbols);
            if ui.add_enabled(can_pin,egui::Button::new("Pin current ligand")).clicked(){
                self.capture(evidence.clone(),mol);
            }
            if self.current.is_none() {small(ui,"No compatible comparison frame here.");}
            else if self.slots.iter().all(Option::is_some){small(ui,"Remove a layer to pin another ligand.");}
            else if !can_pin {small(ui,"This pose is pinned.");}
            for (i,slot) in self.slots.iter_mut().enumerate(){
                let Some(layer)=slot else {continue};
                ui.separator();
                let matches=self.current.as_ref()==Some(&layer.frame);
                let (rgb,name)=COLORS[i];
                let color=Color32::from_rgb((rgb.x*255.)as u8,(rgb.y*255.)as u8,(rgb.z*255.)as u8);
                ui.label(&layer.label);
                let remove=ui.push_id(i,|ui|ui.horizontal_wrapped(|ui|{
                    if ui.add_enabled(matches,egui::Checkbox::new(&mut layer.visible,RichText::new(name).color(color))).changed(){
                        self.version+=1;
                    }
                    ui.button("Remove").clicked()
                }).inner).inner;
                if !matches{small(ui,"Hidden · different model, receptor or box");}
                if remove {
                    if self.auto_pin==Some(i){self.auto_pin=None;}
                    *slot=None;
                    self.version+=1;
                }
            }
        });
    }
}

#[test]
fn ligand_layers_never_cross_frames() {
    let mut layers = Stack::default();
    let model = Data::new();
    let m = model.cf_pose(0);
    layers.activate(Frame::key(1, 0, &J::Null));
    assert!(layers.pin("one".into(), &m));
    assert!(!layers.pin("repeat".into(), &m));
    assert!(layers.pin("two".into(), &model.reference("L")));
    layers.activate(Frame::key(0, 0, &J::Null));
    assert_eq!(layers.count(), 2);
    for sys in [2, 3, 4] {
        layers.activate(Frame::key(sys, 1, &J::Null));
        assert_eq!(layers.count(), 0);
    }
    let mut r = data::json(include_str!("../../examples/tutorial/04-saved-study.json"));
    let original = Frame::key(4, 0, &r).unwrap();
    r["center"][0] = serde_json::json!(12);
    assert!(Frame::key(4, 0, &r).is_none());
    r["review"]["center"] = r["center"].clone();
    assert_ne!(Frame::key(4, 0, &r).unwrap(), original);
}

#[test]
fn done_removes_only_temporary_comparison_pins() {
    let mut panel = crate::ui_test::Panel::new(320.);
    let mut stack = Stack::default();
    let m = Molecule {
        xyz: vec![Vec3::ZERO],
        symbols: vec!["C".into()],
        ..Default::default()
    };
    let e = pocket::compare::Evidence::default();
    stack.activate(Some(Frame::Abl));
    for manual in [false, true] {
        if manual {
            assert!(stack.pin("keep".into(), &m));
        }
        panel.click("Compare contacts", |ui| {
            stack.compare_button(ui, &e, &m);
        });
        assert!(stack.comparison.open);
        assert_eq!(stack.count(), 1);
        stack.close_comparison();
        assert_eq!(stack.count(), usize::from(manual));
    }
}
