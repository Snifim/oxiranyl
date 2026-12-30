use crate::{
    compute::Engine,
    data::Molecule,
    mesh::{Mesh, Protein},
    render::{Camera, Draw, Renderer},
};
use eframe::egui::{self, Ui};
use glam::Vec3;
use std::sync::{mpsc, Arc};
#[derive(Clone, Copy, PartialEq)]
struct Key {
    system: usize,
    tubes: bool,
    style: usize,
    full: bool,
    center: Vec3,
    revision: u64,
}
struct Request {
    key: Key,
    protein: Arc<Protein>,
}
struct Reply {
    key: Key,
    mesh: Mesh,
    envelope: Option<crate::mesh::Envelope>,
    ribbon: Mesh,
    detail: String,
}
// Store explicit display choices separately from transient poses, study
// previews, resets and the Workspace camera. Legacy layouts have no entry.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Display {
    style: usize,
    overlay: bool,
    opacity: [f32; 3],
    tones: [u8; 3],
    custom_colors: crate::render::LayerColors,
    tubes: bool,
    wire_radius: f32,
    wire_width: f32,
    wire_extras: bool,
}
impl Default for Display {
    fn default() -> Self {
        let wire = crate::pocket::wire::Wire::default();
        Self {
            style: 1,
            overlay: false,
            opacity: [1.; 3],
            tones: [0; 3],
            custom_colors: [None;4],
            tubes: false,
            wire_radius: wire.radius,
            wire_width: wire.width,
            wire_extras: wire.extras,
        }
    }
}
impl Display {
    pub fn valid(self) -> bool {
        self.style <= 4
            && crate::render::valid_tones(self.tones)
            && (3.0..=10.0).contains(&self.wire_radius)
            && (0.015..=0.14).contains(&self.wire_width)
            && self.opacity.iter().all(|x| (0.0..=1.).contains(x))
    }
    pub fn apply(self, v: &mut View) {
        let p = if self.valid() { self } else { Self::default() };
        v.preferred = p;
        v.style = p.style;
        v.wire_overlay = p.overlay;
        [v.camera.surface, v.camera.ribbons, v.camera.wires] = p.opacity;
        v.camera.tones = p.tones;
        v.camera.custom_colors = p.custom_colors;
        v.camera.tubes = p.tubes;
        v.wire.radius = p.wire_radius;
        v.wire.width = p.wire_width;
        v.wire.extras = p.wire_extras;
    }
}

pub struct View {
    pub preferred:Display,
    pub rect: Option<egui::Rect>,
    pub still: bool,
    pub pivot: Option<Vec3>,
    last_origin: Option<Vec3>,
    glide: Option<(Vec3, egui::Vec2, f64)>,
    pub fit_ligand: bool,
    pub stack: crate::overlays::Stack,
    pub wire:crate::pocket::wire::Wire,
    pub wire_overlay: bool,
    pub(crate) contact_labels:usize,
    pub pick_pose: bool,
    pub pick_site: bool,
    pub box_resize: Option<f32>,
    pub picked: Option<usize>,
    pub stereo: Vec<(Vec3, String)>,
    #[cfg(target_os="macos")]
    pub(crate) site_marker:Option<crate::study::SiteMarker>,
    pub search_box: Option<(Vec3, f32)>,
    field: Option<Draw>,
    field_key: Option<(usize, u64, Vec3, u32)>,
    pub camera: Camera,
    pub style: usize,
    pub layers_open: bool,
    pub reveal_layers: bool,
    pub ligand_depths: Option<(f32, f32)>,
    pub full: bool,
    pub focus: bool,
    pub overlay: bool,
    pub guides: bool,
    pub(crate) renderer: Arc<Renderer>,
    last: Option<Key>,
    tx: mpsc::Sender<Request>,
    rx: mpsc::Receiver<Reply>,
    protein: Option<Draw>,
    envelope: Option<wgpu::BindGroup>,
    ribbon: Option<Draw>,
    ligand: Option<Draw>,
    wire_mesh: Option<Draw>,
    volume: Option<wgpu::BindGroup>,
    cloud_key: Option<u64>,
    stamp: String,
    pub status: String,
    pub revision: u64,
    pub loading: bool,
}
impl View {
    pub fn new(r: Arc<Renderer>) -> Self {
        let (tx, requests) = mpsc::channel::<Request>();
        let (out, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let gpu = Engine::new();
            while let Ok(mut req) = requests.recv() {
                while let Ok(next) = requests.try_recv() {
                    req = next
                }
                let key = req.key;
                let now = std::time::Instant::now();
                let ribbon = if matches!(key.style, 1 | 3) {
                    req.protein.backbone(key.center, key.full, key.tubes)
                } else {
                    Mesh::default()
                };
                let fallback=key.style==1 && ribbon.idx.is_empty();
                let (mesh, envelope, mut label) = if key.style != 1 || fallback {
                    let (mesh, grid, label) =
                        req.protein.surface(key.center, key.full, gpu.as_ref().ok());
                    (mesh, Some(grid), label)
                } else {
                    (Mesh::default(), None, if key.tubes {"Tubes"} else {"Ribbon"}.into())
                };
                if fallback { label = format!("No backbone segments here · surface fallback · {label}"); }
                if key.style != 1 || fallback {
                    if let Err(ref e) = gpu {
                        label += &format!(" · {e}")
                    }
                }
                let detail = format!(
                    "{} · {} triangles · {:.1} ms build",
                    label,
                    (mesh.idx.len() + ribbon.idx.len()) / 3,
                    now.elapsed().as_secs_f64() * 1000.
                );
                if out
                    .send(Reply {
                        key,
                        mesh,
                        envelope,
                        ribbon,
                        detail,
                    })
                    .is_err()
                {
                    break;
                }
            }
        });
        Self {
            stack: Default::default(),
            wire:Default::default(),
            wire_overlay:false,
            field: None,
            #[cfg(target_os="macos")]
            site_marker:None,
            search_box: None,
            contact_labels:0,
            pick_pose: false,
            pick_site: false,
            box_resize: None,
            picked: None,
            stereo: vec![],
            field_key: None,
            rect: None,
            still: false,
            pivot: None,
            last_origin: None,
            glide: None,
            fit_ligand: false,
            camera: Camera::default(),
            preferred:Display::default(),
            style: Display::default().style,
            layers_open: false,
            reveal_layers: false,
            ligand_depths: None,
            full: false,
            focus: false,
            overlay: false,
            guides: true,
            renderer: r,
            last: None,
            tx,
            rx,
            protein: None,
            envelope: None,
            ribbon: None,
            ligand: None,
            wire_mesh: None,
            volume: None,
            cloud_key: None,
            stamp: String::new(),
            status: String::new(),
            revision: 0,
            loading: false,
        }
    }
    pub fn display(&self)->Display {
        Display {style:self.style, overlay:self.wire_overlay,
            wire_radius:self.wire.radius, wire_width:self.wire.width, wire_extras:self.wire.extras,
            opacity:[self.camera.surface,self.camera.ribbons,self.camera.wires],tones:self.camera.tones,custom_colors:self.camera.custom_colors,tubes:self.camera.tubes}
    }
    pub fn backbone_fallback(&self) -> bool {
        self.style == 1 && !self.loading && self.protein.is_some() && self.ribbon.is_none()
            && self.last.is_some_and(|key|key.style==1)
    }
    pub fn wires_enabled(&self) -> bool {
        wire_visible(self.style,self.wire_overlay)
    }
    pub fn wire_controls(&mut self,ui:&mut Ui, pocket:&mut crate::pocket::Pocket) {
        ui.horizontal_wrapped(|ui| {
            if self.style!=4 && ui.checkbox(&mut self.wire_overlay, "Pocket wires").changed() && self.wire_overlay && pocket.residues_hidden() {
                pocket.toggle_residues(&mut self.style);
            }
            if ui.button("Surface + wire").on_hover_text("Show pocket wires through a 30% surface").clicked(){
                self.style=0;
                self.camera.surface=0.30;
                self.wire_overlay=true;
                if self.camera.wires == 0. { self.camera.wires = 1.; }
                pocket.show_protein();
                if pocket.residues_hidden() {pocket.toggle_residues(&mut self.style);}
            }
        });
        if self.wires_enabled() {
            ui.scope(|ui| {
                ui.spacing_mut().slider_width = (ui.available_width() - 92.).clamp(95., 270.);
                ui.label("Wire opacity");
                ui.add(egui::Slider::new(&mut self.camera.wires, 0.0..=1.).fixed_decimals(2));
                self.camera.tone(ui, 2);
            });
            if self.style==4 {
                self.wire.controls(ui,self.stack.comparison.selected_residue().is_some());
            }else{
                ui.collapsing("Wire settings", |ui| self.wire.controls(ui,self.stack.comparison.selected_residue().is_some()));
                small_wire_hint(ui,self.style,self.camera.surface);
            }
        }
    }
    pub fn focus_residue(&mut self) {
        self.full = false;
        self.focus = false;
        self.fit_ligand = false;
        self.glide = self.last_origin.map(|p| (p, self.camera.pan, -1.));
    }
    pub fn reset(&mut self) {
        self.fit_ligand = false;
        self.glide = None;
        self.pivot = None;
        self.full = false;
        self.focus = false;
        self.ligand_depths = None;
        self.camera.reset_view()
    }
    pub fn field(&mut self, grid: &[f32], probe: usize, revision:u64, center: Vec3, cutoff: f32) {
        let key = (grid.len() == 55 * 55 * 55).then_some((probe, revision, center, cutoff.to_bits()));
        if self.field_key != key {
            self.field_key = key;
            self.field = key.and_then(|_| {
                self.renderer
                    .upload(&crate::mesh::probe_mesh(grid, center, cutoff))
            });
        }
    }
    pub fn toolbar(
        &mut self,
        ui: &mut Ui,
        has_focus: bool,
        has_ligand: bool,
        pocket: &mut crate::pocket::Pocket,
        inspector: &mut bool,
    ) {
        if !has_ligand && matches!(self.style,2|4) {
            self.style = 1;
        }
        crate::appearance::tool_strip(ui)
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = egui::vec2(3., 4.);
                    ui.spacing_mut().button_padding = egui::vec2(8., 4.);
                    let changed=if ui.available_width()<614.{
                        let old=self.style;
                        let names=["Surface",if self.camera.tubes {"Tubes"}else{"Ribbons"},"Ligand only","Both","Wireframe"];
                        crate::appearance::dropdown(ui,"render-mode",116.,names[old],|ui|{
                            for i in [0,1,3,4,2] {
                                if has_ligand||!matches!(i,2|4){ui.selectable_value(&mut self.style,i,names[i]);}
                            }
                        });
                        old!=self.style
                    }else{representation(ui,&mut self.style,has_ligand,self.camera.tubes)};
                    if changed {
                        self.preferred = self.display();
                        if self.style==4 {
                            self.full=false;
                            self.fit_ligand=false;
                            if pocket.residues_hidden(){pocket.toggle_residues(&mut self.style);}
                        }
                        if self.style == 2 {
                            self.layers_open = false;
                        } else {
                            pocket.show_protein();
                        }
                    }
                    if self.style == 2
                        && self.stack.count() == 0
                        && !self.overlay
                        && ui.button("Fit ligand").clicked()
                    {
                        self.focus = false;
                        self.full = false;
                        self.fit_ligand = true;
                        self.camera.zoom = 1.;
                        self.camera.pan = egui::Vec2::ZERO;
                        pocket.recenter();
                    }
                    if layer_button(ui, &mut self.layers_open, inspector) {
                        self.reveal_layers = true;
                    }
                    ui.separator();
                    let mut frame = |ui: &mut Ui| {
                    if ui
                        .selectable_label(!self.full && !self.focus && self.style != 2, "Pocket")
                        .clicked()
                    {
                        self.reset();
                        pocket.recenter();
                        if self.style == 2 {
                            self.style = 0;
                            pocket.show_protein();
                        }
                    }
                    if ui.selectable_label(self.full, "Assembly").clicked() {
                        pocket.recenter();
                        pocket.show_protein();
                        self.reset();
                        self.full = true;
                        self.camera.rot = glam::Quat::from_xyzw(-0.5, -0.5, -0.5, 0.5);
                        if matches!(self.style,2|4) {
                            self.style = 1
                        }
                    }
                    if has_focus
                        && self.style != 2
                        && ui.selectable_label(self.focus, "Thr1 close-up").clicked()
                    {
                        self.reset();
                        self.focus = true
                    }
                    if ui.button("Reset view").clicked() {
                        pocket.recenter();
                        self.reset()
                    }
                    };
                    if ui.available_width() < 272. {
                        ui.menu_button("View", |ui| frame(ui));
                    } else {
                        frame(ui);
                    }
                });
            });
    }
    pub fn render(
        &mut self,
        ui: &mut Ui,
        system: usize,
        model: Option<Arc<Protein>>,
        center: Vec3,
        extent: f32,
        focus: Option<Vec3>,
        stamp: String,
        mol: &Molecule,
        overlay: Option<&Molecule>,
        comparison: Option<crate::orientations::Comparison<'_>>,
        pocket: Option<(&mut crate::pocket::Pocket, &crate::pocket::Catalog,bool)>,
    ) {
        // The Workspace shares this camera but does not use the docking toolbar.
        let ligand_only = model.is_some() && self.style == 2;
        let wire = self.wires_enabled() && model.is_some() && !mol.xyz.is_empty();
        let input=pocket.filter(|_|!ligand_only);
        let pocket=input.as_ref().filter(|(_,_,labels)| *labels).map(|(p,c,_)|(&**p,*c));
        let full = self.full && model.is_some();
        let (origin, radius) = if full {
            let p = model.as_ref().unwrap();
            (p.center, p.extent)
        } else if self.focus && focus.is_some() {
            (focus.unwrap(), 4.2)
        } else if self.fit_ligand
            && model.is_some()
            && self.stack.count() == 0
            && comparison.is_none()
            && !self.overlay
            && !mol.xyz.is_empty()
        {
            mol.display_bounds(self.camera.rot)
        } else {
            (center, extent)
        };
        let isolated = pocket.as_ref().is_some_and(|(p, _)| p.isolate);
        let origin = if full || self.focus {
            origin
        } else {
            if model.is_some() {
                self.pivot.unwrap_or(origin)
            } else {
                origin
            }
        };
        let key = model
            .as_ref()
            .filter(|_| !matches!(self.style,2|4) && !isolated)
            .map(|_| Key {
                system,
                tubes: self.camera.tubes && matches!(self.style, 1 | 3),
                style: self.style,
                full,
                center: if full { origin } else { center },
                revision: self.revision,
            });
        if self.last != key {
            self.last = key;
            self.protein = None;
            self.envelope = None;
            self.ribbon = None;
            self.loading = false;
            self.status.clear();
            if let Some(key) = key {
                self.loading = self
                    .tx
                    .send(Request {
                        key,
                        protein: model.as_ref().unwrap().clone(),
                    })
                    .is_ok();
                self.status = if self.loading {
                    "Preparing geometry…"
                } else {
                    "Geometry worker unavailable"
                }
                .into();
            }
        }
        while let Ok(res) = self.rx.try_recv() {
            if Some(res.key) == key {
                self.loading = false;
                self.protein = self.renderer.upload(&res.mesh);
                self.envelope = res
                    .envelope
                    .as_ref()
                    .filter(|_| self.protein.is_some())
                    .map(|grid| self.renderer.upload_envelope(grid));
                self.ribbon = self.renderer.upload(&res.ribbon);
                self.status = res.detail;
                ui.ctx().request_repaint();
            }
        }
        if self.loading {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(16))
        }
        let mut origin = origin;
        if model.is_some() {
            if let Some((start, pan, time)) = self.glide {
                let now = ui.input(|i| i.time);
                let time = if time < 0. { now } else { time };
                let t = ((now - time) / 0.24).clamp(0., 1.) as f32;
                if !self.still && t < 1. && !ui.input(|i| i.pointer.any_down()) {
                    let u = t * t * (3. - 2. * t);
                    origin = start.lerp(origin, u);
                    self.camera.pan = pan * (1. - u);
                    self.glide = Some((start, pan, time));
                    ui.ctx().request_repaint();
                } else {
                    self.glide = None;
                    self.camera.pan = egui::Vec2::ZERO;
                }
            }
            self.last_origin = Some(origin);
        }
        let show_guides = system == 10 || (self.guides && !ligand_only);
        let stamp = format!(
            "{system}/{stamp}/{}/{}/{}/{}/{}",
            self.stack.version,
            self.overlay,
            show_guides,
            self.revision,
            self.stack.comparison.revision
        );
        let stamp = if let Some((p, _)) = &pocket {
            format!("{stamp}/{}", p.contact_stamp())
        } else {
            stamp
        };
        let show_contacts = !ligand_only
            && input.as_ref().is_none_or(|(p, _, _)| {
                p.contact_visible(self.stack.comparison.selected_residue())
            });
        let light = !ui.visuals().dark_mode;
        let stamp = if wire {
            if let Some((p, _, _)) = &input {
                format!("{stamp}/{}", self.wire.stamp(p, light))
            } else {
                format!("{stamp}/wire-empty")
            }
        } else {
            format!("{stamp}/{ligand_only}")
        };
        let stamp = format!("{stamp}/{show_contacts}/{}", self.style);
        if self.stamp != stamp {
            if !wire && self.last.is_none() && self.status.starts_with("Wireframe") {
                self.status.clear();
            }
            let mut mesh = Mesh::default();
            let cloud=comparison.as_ref().filter(|c| c.cloud);
            let cloud_key=cloud.map(|c|c.density_key());
            if self.cloud_key!=cloud_key {
                self.volume=cloud.and_then(|c| c.volume()).map(|v|self.renderer.upload_volume(&v));
                self.cloud_key=cloud_key;
            }
            let tint = comparison
                .as_ref()
                .and_then(|c| c.draw_traces(&mut mesh, mol));
            if comparison.as_ref().is_none_or(|c| c.selected_visible) {
                if system != 10 && self.stack.comparison.active() {
                    mol.draw_pose(&mut mesh,false,crate::pocket::compare::CYAN,show_guides);
                } else if wire && tint.is_none() {
                    crate::pocket::wire::ligand(&mut mesh, mol, show_guides);
                } else {
                    mol.draw_tinted(&mut mesh, false, show_guides, tint);
                }
            }
            if let Some(other) = overlay.filter(|_| self.overlay) {
                other.draw_tinted(
                    &mut mesh,
                    true,
                    show_guides,
                    tint.map(|_| Vec3::new(0.84, 0.30, 0.64)),
                )
            }
            if let Some((p, c)) = &pocket {
                p.draw_contacts(c, mol, &mut mesh);
            }
            self.wire_mesh = None;
            if wire {
                if let Some((p, c, _)) = &input {
                    let mut wires = Mesh::default();
                    self.wire.draw(
                        &mut wires,
                        c,
                        p,
                        mol,
                        self.stack.reference(),
                        self.stack.comparison.selected_residue(),
                        light,
                    );
                    wires.mark_wires();
                    self.wire_mesh = self.renderer.upload(&wires);
                    if self.style==4 { self.status = format!(
                        "Wireframe · {} sites · {:.1} Å{}",
                        self.wire.count,
                        self.wire.radius,
                        if self.wire.limited {
                            " · nearest 240"
                        } else {
                            ""
                        }
                    ); }
                }
            }
            if system != 10 {
                self.stack.paint(&mut mesh, show_contacts);
            }
            self.ligand = self.renderer.upload(&mesh);
            self.stamp = stamp;
        }
        let draws = self
            .field
            .iter()
            .filter(|_| system == 2)
            .chain(self.ligand.iter())
            .cloned()
            .collect();
        let opacity = comparison.as_ref().map_or(0., |c| c.opacity);
        let (rect, clicked) = self.camera.show(
            ui,
            &self.renderer,
            draws,
            self.wire_mesh.clone(),
            self.ribbon.clone(),
            self.protein.clone(),
            self.envelope.as_ref(),
            key.is_some().then_some(full),
            self.volume.clone(),
            opacity,
            origin,
            radius,
        );
        self.rect = Some(rect);
        let mut reserved=Vec::new();
        if show_contacts && system!=10 && comparison.as_ref().is_none_or(|c| c.selected_visible) {
            if let Some(reference) = self.stack.reference() {
                self.stack.comparison.paint_atom_labels(ui,rect,&self.camera,origin,radius,[mol,reference],&mut reserved);
            }
        }
        self.contact_labels=reserved.len();
        self.ligand_depths =
            if key.is_some() && comparison.as_ref().is_none_or(|c| c.selected_visible) {
                self.camera.depths(origin, &mol.xyz)
            } else {
                None
            };
        // The interpolated surface has no unique atom ID. Only labeled anchors
        // may move the center. pick_site still enables the box handles.
        if system == 4 && self.pick_pose && clicked {
            self.picked = ui
                .ctx()
                .pointer_interact_pos()
                .filter(|p| rect.contains(*p))
                .and_then(|cursor| pick_atom(&self.camera, rect, origin, radius, &mol.xyz, cursor));
        }
        if system == 10 {
            use eframe::egui;
            let paint = ui.painter().with_clip_rect(rect);
            if clicked {
                if let Some(cursor) = ui
                    .ctx()
                    .pointer_interact_pos()
                    .filter(|p| rect.contains(*p))
                {
                    self.picked = pick_atom(&self.camera, rect, origin, radius, &mol.xyz, cursor);
                }
            }
            let mut occupied = Vec::new();
            let palette=crate::appearance::colors(ui);
            // Reserve the projected atom centers before trying nearby annotation slots.
            if !self.stereo.is_empty(){
                let scale=self.camera.zoom*rect.width().min(rect.height())/(2.*radius);
                for atom in mol.xyz.iter().take(1024){
                    let p=self.camera.rot*(*atom-origin);
                    let pos=rect.center()+self.camera.pan+egui::vec2(p.x,-p.y)*scale;
                    occupied.push(egui::Rect::from_center_size(pos,egui::vec2(14.,14.)));
                }
            }
            let reserved=occupied.len();
            for (xyz, label) in &self.stereo {
                let p = self.camera.rot * (*xyz - origin);
                let point = rect.center()
                    + self.camera.pan
                    + egui::vec2(p.x, -p.y) * self.camera.zoom * rect.width().min(rect.height())
                        / (2. * radius);
                if !rect.contains(point) {
                    continue;
                }
                let text=paint.layout_no_wrap(label.clone(),egui::FontId::proportional(13.),palette.ink);
                let size=text.size()+egui::vec2(12.,8.);
                if let Some(bounds)=crate::pocket::place_label(rect,&occupied,point,size).or_else(||crate::pocket::place_label(rect,&occupied[reserved..],point,size)){
                    occupied.push(bounds.expand(3.));
                    paint.line_segment([point,bounds.clamp(point)],egui::Stroke::new(1_f32,ui.visuals().text_color()));
                    paint.rect_filled(bounds,7.,palette.raised);
                    paint.rect_stroke(bounds,7.,egui::Stroke::new(1_f32,palette.rule),egui::StrokeKind::Inside);
                    paint.galley(bounds.min+egui::vec2(6.,4.),text,palette.ink);
                }
            }
        }
        if system == 4 {
            #[cfg(target_os="macos")]
            if let Some(marker)=&self.site_marker {marker.paint(ui,rect,&self.camera,origin,radius);}
            if let Some((point, side)) = self.search_box {
                self.box_resize = crate::study::paint_box(ui, rect, &self.camera, origin, radius, point, side, self.pick_site);
            }
        }
        if let Some((p, catalog, true)) = input {
            p.paint(
                ui,
                catalog,
                mol,
                crate::pocket::Viewport {
                    cam: &self.camera,
                    depth: self.camera.displayed_limits(key.is_some()),
                    origin, radius, rect, clicked, reserved: &reserved,
                },
            );
        }
    }
}

fn wire_visible(style:usize,overlay:bool)->bool{
    style==4 || (overlay && matches!(style,0|1|3))
}
fn small_wire_hint(ui:&mut Ui,style:usize,opacity:f32){
    if style!=1 && opacity>=0.99{
        crate::small(ui,"An opaque surface hides buried atoms. Lower surface opacity to see the wires.");
    }
}
#[test]
fn combined_layers_keep_ligand_only_clear(){
    for style in [0,1,3] {
        assert!(wire_visible(style,true));
        assert!(!wire_visible(style,false));
    }
    for overlay in [false,true]{
        assert!(!wire_visible(2,overlay));
        assert!(wire_visible(4,overlay));
    }
}
// Representation changes affect visibility only. Opacity belongs to the inspector.
fn representation(ui: &mut Ui, style: &mut usize, has_ligand: bool, tubes: bool) -> bool {
    let mut clicked = false;
    for (i, name) in [
        (0, "Surface"),
        (1, if tubes { "Tubes" } else { "Ribbons" }),
        (3, "Both"),
        (4, "Wireframe"),
        (2, "Ligand only"),
    ] {
        if !matches!(i,2|4) || has_ligand {
            clicked |= ui.selectable_value(style, i, name).clicked();
        }
    }
    clicked
}

fn layer_button(ui: &mut Ui, open: &mut bool, inspector: &mut bool) -> bool {
    let visible = *open && *inspector;
    if ui
        .selectable_label(visible, "Layers")
        .on_hover_text("Adjust visibility, colors and opacity in the inspector")
        .clicked()
    {
        *open = !visible;
        *inspector = true;
        return *open;
    }
    false
}

pub(crate) fn pick_atom(
    cam: &Camera,
    rect: eframe::egui::Rect,
    center: Vec3,
    radius: f32,
    xyz: &[Vec3],
    cursor: eframe::egui::Pos2,
) -> Option<usize> {
    let scale = cam.zoom * rect.width().min(rect.height()) / (2. * radius.max(0.01));
    let r = 0.17 * 1.34 * scale;
    let mut hit = None;
    let mut best = f32::NEG_INFINITY;
    for (i, pos) in xyz.iter().enumerate() {
        let v = cam.rot * (*pos - center);
        let screen = rect.center() + cam.pan + eframe::egui::vec2(v.x, -v.y) * scale;
        let d = screen.distance(cursor);
        if d > r.max(6.) {
            continue;
        }
        let z = if d <= r {
            v.z * scale + (r * r - d * d).sqrt()
        } else {
            -1e6 - d
        };
        if z > best {
            best = z;
            hit = Some(i)
        }
    }
    hit
}

#[test]
fn pick_front_atom_after_pan_zoom_and_rotation() {
    use eframe::egui::{pos2, vec2, Rect};
    let rect = Rect::from_min_size(pos2(40., 20.), vec2(600., 360.));
    let cam = Camera {
        rot: glam::Quat::from_rotation_z(std::f32::consts::FRAC_PI_2),
        pan: vec2(15., 7.),
        zoom: 2.,
        ..Default::default()
    };
    let c = Vec3::new(1., 2., 3.);
    let atoms = [c + Vec3::X, c + Vec3::X + Vec3::Z, c - Vec3::X];
    assert_eq!(
        pick_atom(
            &cam,
            rect,
            c,
            4.,
            &atoms,
            rect.center() + cam.pan - vec2(0., 90.)
        ),
        Some(1)
    );
    assert_eq!(
        pick_atom(
            &cam,
            rect,
            c,
            4.,
            &atoms,
            rect.center() + cam.pan + vec2(0., 90.)
        ),
        Some(2)
    );
    assert_eq!(pick_atom(&cam, rect, c, 4., &atoms, rect.center()), None);
}

#[test]
fn layers_reopen_hidden_inspector_and_style_round_trip_preserves_opacity() {
    let mut panel = crate::ui_test::Panel::new(470.);
    let (mut open, mut inspector) = (false, false);
    for want in [true, false, true] {
        panel.click("Layers", |ui| {
            layer_button(ui, &mut open, &mut inspector);
        });
        assert_eq!((open, inspector), (want, true));
    }
    inspector = false;
    panel.click("Layers", |ui| {
        layer_button(ui, &mut open, &mut inspector);
    });
    assert!(open && inspector);
    let mut style = 3;
    let mut camera = Camera::default();
    for (surface, ribbons) in [(0., 1.), (0.37, 0.72), (1., 0.)] {
        camera.surface = surface;
        camera.ribbons = ribbons;
        for (label, expected) in [("Surface", 0), ("Both", 3), ("Ribbons", 1), ("Wireframe",4), ("Both", 3)] {
            panel.click(label, |ui| {
                ui.horizontal(|ui| {
                    representation(ui, &mut style, true, false);
                });
                camera.layers(ui, style, false, None);
            });
            assert_eq!(style, expected);
            assert_eq!((camera.surface, camera.ribbons), (surface, ribbons));
        }
        camera.reset_view();
        assert_eq!((camera.surface, camera.ribbons), (surface, ribbons));
    }
    panel.click("Translucent surface · 35%", |ui| {
        camera.layers(ui, 3, false, None)
    });
    assert_eq!((camera.surface, camera.ribbons), (0.35, 0.));
}
