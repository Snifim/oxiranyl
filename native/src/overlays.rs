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
}

#[derive(Default)]
pub struct Stack {
    slots: [Option<Layer>; 4],
    pub version: u64,
    current: Option<Frame>,
}

impl Stack {
    pub fn activate(&mut self, frame: Option<Frame>) {
        if frame != self.current {
            self.current = frame;
            self.version += 1;
        }
    }
    pub fn count(&self) -> usize {
        self.slots
            .iter()
            .flatten()
            .filter(|l| Some(&l.frame) == self.current.as_ref() && l.visible)
            .count()
    }
    fn pin(&mut self, label: String, mol: &Molecule) -> bool {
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
            label,
            molecule,
            visible: true,
        });
        self.version += 1;
        true
    }
    pub fn paint(&self, mesh: &mut mesh::Mesh) {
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

    pub fn controls(&mut self, ui: &mut Ui, label: &str, mol: &Molecule) {
        ui.menu_button(format!("Overlays · {}",self.count()),|ui|{
            ui.set_width(288.);
            ui.heading("Compare ligands");
            small(ui,"Pin the current ligand, then switch pose, ligand or study. Only matching pockets are shown.");
            let can_pin=self.current.is_some() && self.slots.iter().any(Option::is_none)
                && !self.slots.iter().flatten().any(|l|Some(&l.frame)==self.current.as_ref() && l.molecule.xyz==mol.xyz && l.molecule.symbols==mol.symbols);
            if ui.add_enabled(can_pin,egui::Button::new("Pin current ligand")).clicked(){
                self.pin(label.into(),mol);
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
                if remove { *slot=None;self.version+=1; }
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
