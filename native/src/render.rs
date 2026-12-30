use crate::mesh::{Mesh, Vertex};
use eframe::{
    egui,
    egui_wgpu::{self, CallbackResources, CallbackTrait, RenderState, ScreenDescriptor},
};
use glam::{Mat4, Quat, Vec3};
use std::sync::Arc;
use wgpu::{self as w, util::DeviceExt};

#[derive(Clone)]
pub struct Draw {
    vertex: w::Buffer,
    index: w::Buffer,
    count: u32,
}
pub struct Renderer {
    pipeline: w::RenderPipeline,
    depth_pipeline: w::RenderPipeline,
    depth_bindings: w::BindGroup,
    volume_pipeline: w::RenderPipeline,
    section_pipeline: w::RenderPipeline,
    queue: w::Queue,
    camera: w::Buffer,
    bindings: w::BindGroup,
    device: w::Device,
}
impl Renderer {
    pub fn new(state: &RenderState) -> Arc<Self> {
        let d = &state.device;
        let shader = d.create_shader_module(w::include_wgsl!("scene.wgsl"));
        let make_pipeline = |write_mask, depth_compare| {
            d.create_render_pipeline(&w::RenderPipelineDescriptor{
       label:Some("Oxiranyl molecular scene"),layout:None,
       vertex:w::VertexState{module:&shader,entry_point:Some("vs"),compilation_options:Default::default(),buffers:&[w::VertexBufferLayout{
       array_stride:std::mem::size_of::<Vertex>() as u64,step_mode:w::VertexStepMode::Vertex,
       attributes:&w::vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x3,3=>Float32,4=>Float32]}]},
       fragment:Some(w::FragmentState{module:&shader,entry_point:Some("fs"),compilation_options:Default::default(),
           targets:&[Some(w::ColorTargetState { format:state.target_format, blend:Some(w::BlendState::ALPHA_BLENDING),write_mask })]}),
       primitive:Default::default(),depth_stencil:Some(w::DepthStencilState{format:w::TextureFormat::Depth24Plus,
           depth_write_enabled:true,depth_compare,stencil:Default::default(),bias:Default::default()}),
       multisample:w::MultisampleState{count:4,..Default::default()},multiview:None,cache:None})
        };
        let pipeline = make_pipeline(w::ColorWrites::ALL, w::CompareFunction::LessEqual);
        let depth_pipeline = make_pipeline(w::ColorWrites::empty(), w::CompareFunction::Less);
        let plane_pipeline = |label, module: &w::ShaderModule, blend, write_depth| {
            d.create_render_pipeline(&w::RenderPipelineDescriptor {
                label: Some(label),
                layout: None,
                vertex: w::VertexState {
                    module,
                    entry_point: Some("vs"),
                    compilation_options: Default::default(),
                    buffers: &[],
                },
                fragment: Some(w::FragmentState {
                    module,
                    entry_point: Some("fs"),
                    compilation_options: Default::default(),
                    targets: &[Some(w::ColorTargetState {
                        format: state.target_format,
                        blend: Some(blend),
                        write_mask: w::ColorWrites::ALL,
                    })],
                }),
                primitive: Default::default(),
                depth_stencil: Some(w::DepthStencilState {
                    format: w::TextureFormat::Depth24Plus,
                    depth_write_enabled: write_depth,
                    depth_compare: w::CompareFunction::Less,
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: w::MultisampleState {
                    count: 4,
                    ..Default::default()
                },
                multiview: None,
                cache: None,
            })
        };
        let volume_pipeline = plane_pipeline(
            "Pose density",
            &d.create_shader_module(w::include_wgsl!("density.wgsl")),
            w::BlendState::PREMULTIPLIED_ALPHA_BLENDING,
            false,
        );
        let section_pipeline = plane_pipeline(
            "Protein cut face",
            &d.create_shader_module(w::include_wgsl!("section.wgsl")),
            w::BlendState::ALPHA_BLENDING,
            true,
        );
        Self::with_camera(d, &state.queue, pipeline, depth_pipeline, volume_pipeline, section_pipeline)
    }

    // egui prepares every callback before painting. Split panes must never
    // overwrite each other's camera uniform, even with linked rotations.
    pub(crate) fn second_view(&self) -> Arc<Self> {
        Self::with_camera(&self.device, &self.queue, self.pipeline.clone(),
            self.depth_pipeline.clone(), self.volume_pipeline.clone(), self.section_pipeline.clone())
    }
    fn with_camera(d: &w::Device, queue: &w::Queue, pipeline: w::RenderPipeline,
                   depth_pipeline: w::RenderPipeline, volume_pipeline: w::RenderPipeline,
                   section_pipeline: w::RenderPipeline) -> Arc<Self> {
        let camera = d.create_buffer(&w::BufferDescriptor {
            label: Some("Camera"),
            size: std::mem::size_of::<CameraUniform>() as u64,
            usage: w::BufferUsages::UNIFORM | w::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bindings = d.create_bind_group(&w::BindGroupDescriptor {
            label: None,
            layout: &pipeline.get_bind_group_layout(0),
            entries: &[w::BindGroupEntry {
                binding: 0,
                resource: camera.as_entire_binding(),
            }],
        });
        let depth_bindings = d.create_bind_group(&w::BindGroupDescriptor {
            label: None,
            layout: &depth_pipeline.get_bind_group_layout(0),
            entries: &[w::BindGroupEntry {
                binding: 0,
                resource: camera.as_entire_binding(),
            }],
        });
        Arc::new(Self {
            pipeline,
            depth_pipeline,
            depth_bindings,
            volume_pipeline,
            section_pipeline,
            queue: queue.clone(),
            camera,
            bindings,
            device: d.clone(),
        })
    }
    pub fn upload_volume(&self, v: &crate::density::Volume) -> w::BindGroup {
        self.upload_grid(
            &self.volume_pipeline,
            w::TextureFormat::Rgba8Unorm,
            v.n as u32,
            v.center.extend(v.side).to_array(),
            &v.texels(),
        )
    }
    pub fn upload_envelope(&self, v: &crate::mesh::Envelope) -> w::BindGroup {
        self.upload_grid(
            &self.section_pipeline,
            w::TextureFormat::R8Unorm,
            v.n as u32,
            v.center.extend(v.side).to_array(),
            &v.texels,
        )
    }
    fn upload_grid(
        &self,
        pipeline: &w::RenderPipeline,
        format: w::TextureFormat,
        n: u32,
        bounds: [f32; 4],
        data: &[u8],
    ) -> w::BindGroup {
        let texture = self.device.create_texture_with_data(
            &self.queue,
            &w::TextureDescriptor {
                label: Some("Viewer grid"),
                size: w::Extent3d {
                    width: n,
                    height: n,
                    depth_or_array_layers: n,
                },
                mip_level_count: 1,
                sample_count: 1,
                dimension: w::TextureDimension::D3,
                format,
                usage: w::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            w::util::TextureDataOrder::LayerMajor,
            data,
        );
        let view = texture.create_view(&Default::default());
        let sampler = self.device.create_sampler(&w::SamplerDescriptor {
            min_filter: w::FilterMode::Linear,
            mag_filter: w::FilterMode::Linear,
            ..Default::default()
        });
        let bounds = self
            .device
            .create_buffer_init(&w::util::BufferInitDescriptor {
                label: Some("Viewer grid bounds"),
                contents: bytemuck::bytes_of(&bounds),
                usage: w::BufferUsages::UNIFORM,
            });
        self.device.create_bind_group(&w::BindGroupDescriptor {
            label: Some("Viewer grid"),
            layout: &pipeline.get_bind_group_layout(0),
            entries: &[
                w::BindGroupEntry {
                    binding: 0,
                    resource: self.camera.as_entire_binding(),
                },
                w::BindGroupEntry {
                    binding: 1,
                    resource: bounds.as_entire_binding(),
                },
                w::BindGroupEntry {
                    binding: 2,
                    resource: w::BindingResource::TextureView(&view),
                },
                w::BindGroupEntry {
                    binding: 3,
                    resource: w::BindingResource::Sampler(&sampler),
                },
            ],
        })
    }
    // The editor owns this draw exclusively. Reuse storage when geometry size is unchanged.
    pub fn update_dynamic(&self, slot: &mut Option<Draw>, m:&Mesh) {
        let vertex:&[u8]=bytemuck::cast_slice(&m.v);
        let index:&[u8]=bytemuck::cast_slice(&m.idx);
        if index.is_empty(){ *slot=None;return }
        if let Some(d)=slot {
            if d.vertex.size()>=vertex.len() as u64 && d.index.size()>=index.len() as u64 {
                self.queue.write_buffer(&d.vertex,0,vertex);
                self.queue.write_buffer(&d.index,0,index);
                d.count=m.idx.len() as u32;
                return
            }
        }
        let buffer=|contents:&[u8],usage|self.device.create_buffer_init(&w::util::BufferInitDescriptor{
            label:Some("Refinement"),contents,usage:usage|w::BufferUsages::COPY_DST});
        *slot=Some(Draw{vertex:buffer(vertex,w::BufferUsages::VERTEX),index:buffer(index,w::BufferUsages::INDEX),count:m.idx.len() as u32});
    }
    pub fn upload(&self, m: &Mesh) -> Option<Draw> {
        if m.idx.is_empty() {
            return None;
        }
        let buffer = |contents: &[u8], usage| {
            self.device
                .create_buffer_init(&w::util::BufferInitDescriptor {
                    label: None,
                    usage,
                    contents,
                })
        };
        Some(Draw {
            vertex: buffer(bytemuck::cast_slice(&m.v), w::BufferUsages::VERTEX),
            index: buffer(bytemuck::cast_slice(&m.idx), w::BufferUsages::INDEX),
            count: m.idx.len() as u32,
        })
    }
}
mod colors;
// The first ten rows are shared with existing camera readers.
type CameraUniform = [[f32; 4]; 14];
pub(crate) type LayerColors = [Option<[u8; 3]>; 4];
fn opaque() -> f32 { 1. }
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Camera {
    pub rot: Quat,
    pub zoom: f32,
    #[serde(with = "pan")]
    pub pan: egui::Vec2,
    pub section: usize,
    pub clip: f32,
    pub thickness: f32,
    pub surface: f32,
    pub ribbons: f32,
    #[serde(default = "opaque")]
    pub wires: f32,
    #[serde(default)]
    pub tones: [u8; 3],
    #[serde(default)]
    pub custom_colors: LayerColors,
    #[serde(default)]
    pub tubes: bool,
    pub strength: f32,
    pub fill_cut: bool,
    pub light: f32,
    pub shadow: f32,
    pub cloud_focus: bool,
}
mod pan {
    use super::egui;
    use serde::{Deserialize, Serialize};
    pub fn serialize<S: serde::Serializer>(v: &egui::Vec2, s: S) -> Result<S::Ok, S::Error> {
        [v.x, v.y].serialize(s)
    }
    pub fn deserialize<'de, D: serde::Deserializer<'de>>(d: D) -> Result<egui::Vec2, D::Error> {
        let [x, y] = <[f32; 2]>::deserialize(d)?;
        Ok(egui::vec2(x, y))
    }
}
const PROTEIN_TONES: [&str;8] = ["Original", "Graphite", "Sage", "Sand", "Ice", "Plum", "Coral", "Sea glass"];
pub(super) fn valid_tones(tones:[u8;3]) -> bool {
    tones[2] < 4 && tones[..2].iter().all(|&n| usize::from(n)<PROTEIN_TONES.len())
}
impl Camera {
    pub fn valid(&self) -> bool {
        self.rot.is_normalized()
            && self.pan.is_finite()
            && self.pan.length() < 1e6
            && (0.1..=40.).contains(&self.zoom)
            && self.section <= 2
            && valid_tones(self.tones)
            && self.clip.abs() <= 150.
            && (0.5..=40.).contains(&self.thickness)
            && self.light.abs() <= 180.
            && [self.surface, self.ribbons, self.wires, self.strength, self.shadow]
                .iter()
                .all(|x| (0.0..=1.).contains(x))
    }
}
impl Default for Camera {
    fn default() -> Self {
        Self {
            rot: Quat::from_xyzw(0.5, 0.5, 0.5, 0.5),
            zoom: 1.,
            pan: egui::Vec2::ZERO,
            section: 0,
            clip: 0.,
            thickness: 6.,
            surface: 1.,
            ribbons: 1.,
            wires: 1.,
            tones: [0; 3],
            custom_colors: [None; 4],
            tubes: false,
            strength: 0.85,
            fill_cut: true,
            light: -34.,
            shadow: 0.56,
            cloud_focus: false,
        }
    }
}
// Display transfer only. Per-pose weights and score colors remain unchanged.
fn cloud_gain(x: f32) -> f32 {
    let x = x.clamp(0., 1.);
    x * (1. + 5. * x.powi(3))
}
impl Camera {
    fn display_opacities(&self, cloud: bool) -> (f32, f32) {
        if cloud && self.cloud_focus {
            (self.surface.min(0.12), self.ribbons.min(0.25))
        } else {
            (self.surface, self.ribbons)
        }
    }
    pub fn cloud_controls(&mut self, ui: &mut egui::Ui, opacity: &mut f32) {
        ui.label("Cloud opacity");
        ui.add(egui::Slider::new(opacity, 0.0..=1.).fixed_decimals(2));
        ui.toggle_value(&mut self.cloud_focus, "Focus cloud")
            .on_hover_text(
                "Temporarily dim the protein to reveal the cloud. Click again to restore it.",
            );
        if self.cloud_focus && *opacity > 0. {
            crate::small(
                ui,
                "Cloud focus caps surface at 12% and backbone at 25%. Layer settings are preserved.",
            );
        }
        crate::small(ui,"Cyan to gold shows lower to higher local mean scores. Shading emphasizes overlap and saturates at high opacity.");
    }
    pub fn displayed_limits(&self, section_active:bool) -> (f32,f32) {
        if section_active {self.limits()} else {(-1e6,1e6)}
    }
    pub fn limits(&self) -> (f32, f32) {
        match self.section {
            1 => (-1e6, self.clip),
            2 => (
                self.clip - self.thickness / 2.,
                self.clip + self.thickness / 2.,
            ),
            _ => (-1e6, 1e6),
        }
    }

    // Reframing a structure must never change the layer appearance.
    pub fn reset_view(&mut self) {
        *self = Self {
            surface: self.surface,
            ribbons: self.ribbons,
            wires: self.wires,
            tones: self.tones,
            custom_colors: self.custom_colors,
            tubes: self.tubes,
            strength: self.strength,
            fill_cut: self.fill_cut,
            light: self.light,
            shadow: self.shadow,
            cloud_focus: self.cloud_focus,
            ..Self::default()
        };
    }

    fn span(full: bool) -> f32 {
        if full {
            150.
        } else {
            24.
        }
    }

    pub fn gesture_hint(&self, protein: bool) -> String {
        match (protein, self.section) {
            (true, 1) => format!("Cutaway {:+.1} Å   ·   Scroll to move cut   ·   Pinch to zoom", self.clip),
            (true, 2) => format!("Slice {:+.1} Å   ·   Width {:.1} Å   ·   Scroll to resize   ·   Shift-scroll to move   ·   Pinch to zoom", self.clip, self.thickness),
            _ => "Drag to rotate   ·   Right-drag to pan   ·   Scroll or pinch to zoom".into(),
        }
    }

    pub fn depths(&self, origin: Vec3, atoms: &[Vec3]) -> Option<(f32, f32)> {
        atoms
            .iter()
            .map(|p| (self.rot * (*p - origin)).z)
            .filter(|z| z.is_finite())
            .map(|z| (z, z))
            .reduce(|(lo, hi), (z, _)| (lo.min(z), hi.max(z)))
    }

    pub fn tone(&mut self, ui: &mut egui::Ui, layer: usize) {
        let label = ["Surface", if self.tubes { "Tubes" } else { "Ribbons" }, "Wire carbon", "Ligand carbon"][layer];
        let names = match layer { 2 => &PROTEIN_TONES[..4], 3 => &PROTEIN_TONES[..1], _ => &PROTEIN_TONES[..] };
        ui.push_id(("layer-color", layer), |ui| {
            colors::editor(ui, label, names, self.tones.get_mut(layer), &mut self.custom_colors[layer], layer);
        });
    }
    pub fn layers(
        &mut self,
        ui: &mut egui::Ui,
        style: usize,
        full: bool,
        ligand: Option<(f32, f32)>,
    ) {
        ui.scope(|ui| {
            ui.spacing_mut().slider_width = (ui.available_width() - 92.).clamp(95., 270.);
            if style != 1 {
                ui.label("Surface opacity");
                ui.add(
                    egui::Slider::new(&mut self.surface, 0.0..=1.)
                        .clamping(egui::SliderClamping::Edits)
                        .fixed_decimals(2),
                );
                self.tone(ui, 0);
            }
            if style != 0 {
                use crate::appearance::{Pane,views};
                if let Some(next) = views(ui, "backbone-style", "Backbone", usize::from(self.tubes), &[
                    Pane::new(0,"Ribbons","Show the backbone as a ribbon"),
                    Pane::new(1,"Tubes","Show the Cα path with gaps between segments"),
                ]) { self.tubes=next==1; }
                ui.label(if self.tubes { "Tube opacity" } else { "Ribbon opacity" });
                ui.add(
                    egui::Slider::new(&mut self.ribbons, 0.0..=1.)
                        .clamping(egui::SliderClamping::Edits)
                        .fixed_decimals(2),
                );
                self.tone(ui, 1);
            }

            if style == 3 && ui.button("Translucent surface · 35%").clicked() {
                self.surface = 0.35;
            }
            ui.collapsing("Lighting and shadows", |ui| {
                ui.label("Light direction");
                ui.add(
                    egui::Slider::new(&mut self.light, -180.0..=180.)
                        .suffix("°")
                        .fixed_decimals(0),
                );
                if style != 1 {
                    ui.label("Ambient occlusion");
                    ui.add(egui::Slider::new(&mut self.shadow, 0.0..=1.).fixed_decimals(2));
                }
                if ui.button("Reset lighting").clicked() {
                    let defaults = Self::default();
                    self.light = defaults.light;
                    self.shadow = defaults.shadow;
                    self.strength = defaults.strength;
                }
            });
            ui.label("Contrast");
            ui.add(
                egui::Slider::new(&mut self.strength, 0.1..=1.)
                    .clamping(egui::SliderClamping::Edits)
                    .fixed_decimals(2),
            );
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                for (i, label) in ["Whole", "Cutaway", "Slice"].iter().enumerate() {
                    ui.selectable_value(&mut self.section, i, *label);
                }
            });
            if self.section != 0 {
                let span = Self::span(full);
                let slice = self.section == 2;
                ui.horizontal_wrapped(|ui| {
                    ui.label(if slice { "Slice center" } else { "Cut depth" });
                    if ui.button("Center").clicked() {
                        self.clip = 0.;
                    }
                });
                ui.add(
                    egui::Slider::new(&mut self.clip, -span..=span)
                        .clamping(egui::SliderClamping::Edits)
                        .fixed_decimals(1)
                        .suffix(" Å"),
                );
                if slice {
                    ui.label("Slice width");
                    ui.add(
                        egui::Slider::new(&mut self.thickness, 0.5..=40.)
                            .clamping(egui::SliderClamping::Edits)
                            .fixed_decimals(1)
                            .suffix(" Å"),
                    );
                    let (back, front) = self.limits();
                    ui.small(format!("Back {back:+.1} Å     Front {front:+.1} Å"));
                }
                if let Some((lo, hi)) = ligand {
                    ui.small(format!("Ligand atoms {lo:+.1} to {hi:+.1} Å"));
                    // A display margin around atom centers, independent of the zoom factor.
                    let depth = if slice { (lo + hi) * 0.5 } else { lo - 0.5 };
                    let width = hi - lo + 1.;
                    let fits = depth.abs() <= span && (!slice || width <= 40.);
                    let label = if slice {
                        "Fit slice to ligand"
                    } else {
                        "Cut behind ligand"
                    };
                    let hint = if slice {
                        "Include the selected ligand's depth range plus 0.5 Å on each side."
                    } else {
                        "Move the plane 0.5 Å behind the deepest selected ligand atom."
                    };
                    if ui
                        .add_enabled(fits, egui::Button::new(label))
                        .on_hover_text(hint)
                        .on_disabled_hover_text(
                            "Outside the depth limits. Try another view or orientation.",
                        )
                        .clicked()
                    {
                        self.clip = depth;
                        if slice {
                            self.thickness = width;
                        }
                    }
                }
                if style != 1 {
                    ui.checkbox(&mut self.fill_cut, "Fill cut face")
                        .on_hover_text("Gray marks the protein envelope at the front plane.");
                }
                ui.small(if slice {
                    "Scroll over the model to change width. Shift-scroll moves the slice."
                } else {
                    "Scroll over the model to move the cut. Positive depth is toward you."
                });
                ui.small(if cfg!(target_os = "macos") {
                    "Pinch or Option-scroll to zoom. The ligand stays whole."
                } else {
                    "Alt-scroll to zoom. The ligand stays whole."
                });
            }
            if ui.button("Restore opaque view").clicked() {
                self.surface = 1.;
                self.ribbons = 1.;
                self.wires = 1.;
                self.section = 0;
                self.strength = 0.85;
                self.clip = 0.;
                self.thickness = 6.;
                self.fill_cut = true;
            }
        });
    }

    // Use each event's own modifiers. A released Shift must not turn the tail
    // of an egui-smoothed slab translation into a width change.
    fn gestures(&mut self, events: &[egui::Event], protein: Option<bool>) {
        for event in events {
            match event {
                egui::Event::Zoom(factor) => self.zoom = (self.zoom * factor).clamp(0.1, 40.),
                egui::Event::MouseWheel {
                    unit,
                    delta,
                    modifiers,
                } => {
                    let points = match unit {
                        egui::MouseWheelUnit::Point => 1.,
                        egui::MouseWheelUnit::Line => 30.,
                        egui::MouseWheelUnit::Page => 120.,
                    };
                    // macOS may send Shift-wheel as a horizontal event.
                    let dy = if modifiers.shift && delta.x.abs() > delta.y.abs() {
                        delta.x
                    } else {
                        delta.y
                    } * points;
                    if let Some(full) = protein.filter(|_| {
                        self.section != 0 && !(modifiers.alt || modifiers.ctrl || modifiers.command)
                    }) {
                        if self.section == 2 && !modifiers.shift {
                            self.thickness = (self.thickness + dy * 0.025).clamp(0.5, 40.);
                        } else {
                            let span = Self::span(full);
                            self.clip = (self.clip + dy * span / 960.).clamp(-span, span);
                        }
                    } else {
                        self.zoom = (self.zoom * (dy * 0.0025).exp()).clamp(0.1, 40.);
                    }
                }
                _ => {}
            }
        }
    }

    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        renderer: &Arc<Renderer>,
        draws: Vec<Draw>,
        wire: Option<Draw>,
        ribbon: Option<Draw>,
        surface: Option<Draw>,
        envelope: Option<&w::BindGroup>,
        protein: Option<bool>,
        volume: Option<w::BindGroup>,
        opacity: f32,
        center: Vec3,
        extent: f32,
    ) -> (egui::Rect, bool) {
        self.interactive(ui,renderer,draws,wire,ribbon,surface,envelope,protein,volume,opacity,center,extent,true)
    }
    pub fn interactive(
        &mut self,
        ui: &mut egui::Ui,
        renderer: &Arc<Renderer>,
        draws: Vec<Draw>,
        wire: Option<Draw>,
        ribbon: Option<Draw>,
        surface: Option<Draw>,
        envelope: Option<&w::BindGroup>,
        protein: Option<bool>,
        volume: Option<w::BindGroup>,
        opacity: f32,
        center: Vec3,
        extent: f32,
        orbit: bool,
    ) -> (egui::Rect, bool) {
        let (rect, r) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        if rect.width() < 1. || rect.height() < 1. {
            return (rect, false);
        }
        let delta = r.drag_delta();
        if r.dragged_by(egui::PointerButton::Secondary)
            || (r.dragged() && ui.input(|i| i.modifiers.shift))
        {
            self.pan += delta
        } else if orbit && r.dragged() {
            self.rot = (Quat::from_rotation_y(delta.x * 0.009)
                * Quat::from_rotation_x(delta.y * 0.009)
                * self.rot)
                .normalize()
        }
        if r.hovered() {
            ui.input(|i| self.gestures(&i.events, protein));
        }
        if orbit && r.double_clicked() {
            self.reset_view()
        }
        let w = rect.width();
        let h = rect.height();
        let scale = self.zoom * w.min(h) / extent.max(0.01);
        let mut uniform = CameraUniform::default();
        uniform[..4].copy_from_slice(&Mat4::from_quat(self.rot).to_cols_array_2d());
        uniform[4] = center.extend(0.45 / extent.max(64.)).to_array();
        uniform[5] = [
            scale / w,
            scale / h,
            2. * self.pan.x / w,
            -2. * self.pan.y / h,
        ];
        // Standalone wireframe has no section controls. Keep a saved cut inactive there.
        let (back, front) = self.displayed_limits(protein.is_some());
        let (alpha, ribbons) = self.display_opacities(volume.is_some() && opacity > 0.);
        uniform[6] = [front, self.strength, cloud_gain(opacity), alpha];
        uniform[7] = [back, ribbons, self.light.to_radians(), self.shadow];
        let [surface_tint, ribbon_tint, carbon_tint] = self.tones.map(f32::from);
        uniform[8] = [self.wires, surface_tint, ribbon_tint, carbon_tint];
        // Separate display-only rim shading. Keep the view/projection, opacity and all base colors fixed.
        uniform[9][0]=if ui.visuals().dark_mode{0.}else{1.};
        colors::write_uniform(&mut uniform, self.custom_colors);
        ui.painter().add(egui_wgpu::Callback::new_paint_callback(
            rect,
            Frame {
                renderer: renderer.clone(),
                draws,
                wire,
                ribbon,
                surface,
                cut: envelope
                    .filter(|_| self.section != 0 && self.fill_cut && self.surface > 0.)
                    .cloned(),
                volume,
                uniform,
            },
        ));
        let clicked = r.clicked();
        r.on_hover_cursor(egui::CursorIcon::Grab);
        (rect, clicked)
    }
}
struct Frame {
    renderer: Arc<Renderer>,
    draws: Vec<Draw>,
    wire: Option<Draw>,
    ribbon: Option<Draw>,
    surface: Option<Draw>,
    cut: Option<w::BindGroup>,
    volume: Option<w::BindGroup>,
    uniform: CameraUniform,
}
impl CallbackTrait for Frame {
    fn prepare(
        &self,
        _: &w::Device,
        q: &w::Queue,
        _: &ScreenDescriptor,
        _: &mut w::CommandEncoder,
        _: &mut CallbackResources,
    ) -> Vec<w::CommandBuffer> {
        q.write_buffer(&self.renderer.camera, 0, bytemuck::bytes_of(&self.uniform));
        vec![]
    }
    fn paint(
        &self,
        _: egui::PaintCallbackInfo,
        p: &mut w::RenderPass<'static>,
        _: &CallbackResources,
    ) {
        // Opaque ligand and guides establish the initial depth.
        p.set_pipeline(&self.renderer.pipeline);
        p.set_bind_group(0, &self.renderer.bindings, &[]);
        for d in &self.draws {
            p.set_vertex_buffer(0, d.vertex.slice(..));
            p.set_index_buffer(d.index.slice(..), w::IndexFormat::Uint32);
            p.draw_indexed(0..d.count, 0, 0..1);
        }
        if let Some(volume) = &self.volume {
            p.set_pipeline(&self.renderer.volume_pipeline);
            p.set_bind_group(0, volume, &[]);
            p.draw(0..3, 0..1);
        }
        // Composite the nearest fragment of each layer, ribbons inside the shell.
        // The depth prepass discards clipped/zero-alpha fragments in the same shader.
        let draw_layer = |p: &mut w::RenderPass<'static>, layer: &Draw| {
            p.set_vertex_buffer(0, layer.vertex.slice(..));
            p.set_index_buffer(layer.index.slice(..), w::IndexFormat::Uint32);
            p.set_pipeline(&self.renderer.depth_pipeline);
            p.set_bind_group(0, &self.renderer.depth_bindings, &[]);
            p.draw_indexed(0..layer.count, 0, 0..1);
            p.set_pipeline(&self.renderer.pipeline);
            p.set_bind_group(0, &self.renderer.bindings, &[]);
            p.draw_indexed(0..layer.count, 0, 0..1);
        };
        if let Some(layer) = &self.wire {
            draw_layer(p, layer);
        }
        if let Some(layer) = &self.ribbon {
            draw_layer(p, layer);
        }
        // The cut face writes front-plane depth before the remaining shell,
        // so two sides of a translucent surface never blend at the same pixel.
        if let Some(cut) = &self.cut {
            p.set_pipeline(&self.renderer.section_pipeline);
            p.set_bind_group(0, cut, &[]);
            p.draw(0..3, 0..1);
        }
        if let Some(layer) = &self.surface {
            draw_layer(p, layer);
        }
    }
}

#[test]
fn wire_opacity_survives_reframing_and_loads_old_sessions() {
    let mut c = Camera { tones: [1, 3, 2], wires: 0.42, surface: 0.3, ..Default::default() };
    c.reset_view();
    assert_eq!((c.wires, c.surface, c.ribbons), (0.42, 0.3, 1.));
    let mut old = serde_json::to_value(&c).unwrap();
    assert_eq!(c.tones, [1, 3, 2]);
    c.tubes = true;
    c.tones = [7, 6, 2];
    c.reset_view();
    assert!(c.valid() && c.tubes && c.tones == [7,6,2]);
    old.as_object_mut().unwrap().remove("wires");
    old.as_object_mut().unwrap().remove("tones");
    old.as_object_mut().unwrap().remove("tubes");
    let mut restored: Camera = serde_json::from_value(old).unwrap();
    assert!(restored.valid());
    assert_eq!((restored.wires, restored.surface), (1., 0.3));
    assert_eq!(restored.tones, [0;3]);
    assert!(!restored.tubes);
    assert!(!valid_tones([8,0,0]) && !valid_tones([0,8,0]));
    restored.tones[2] = 4;
    assert!(!restored.valid());
    restored.tones[2] = 0;
    restored.wires = 1.01;
    assert!(!restored.valid());
}
#[test]
fn focus_is_reversible_and_gain_preserves_zero_and_order() {
    let mut c = Camera {
        surface: 0.83,
        ribbons: 0.54,
        ..Default::default()
    };
    assert_eq!(cloud_gain(0.), 0.);
    assert_eq!(cloud_gain(1.), 6.);
    for i in 1..=100 {
        assert!(cloud_gain(i as f32 / 100.) > cloud_gain((i - 1) as f32 / 100.));
    }
    assert_eq!(c.display_opacities(true), (0.83, 0.54));
    c.cloud_focus = true;
    assert_eq!(c.display_opacities(true), (0.12, 0.25));
    assert_eq!(c.display_opacities(false), (0.83, 0.54));
    c.cloud_focus = false;
    assert_eq!(c.display_opacities(true), (0.83, 0.54));
}
#[test]
fn changing_backbone_in_layers_keeps_opacity_tints_and_clip() {
    let mut c=Camera { surface:0.,ribbons:0.42,tones:[7,4,2],section:1,..Default::default() };
    let mut p=crate::ui_test::Panel::new(310.);
    for (label,expected) in [("Tubes",true),("Ribbons",false),("Tubes",true)] {
        p.click(label,|ui| c.layers(ui,3,false,None));
        assert_eq!(c.tubes,expected);
        assert_eq!((c.surface,c.ribbons,c.tones,c.section),(0.,0.42,[7,4,2],1));
    }
    p.click("Restore opaque view",|ui| c.layers(ui,0,false,None));
    assert_eq!(c.surface,1.);
    assert!(c.tubes);
}

#[test]
fn limits_and_reset_use_physical_scene_depth() {
    let mut camera = Camera::default();
    assert_eq!(camera.limits(), (-1e6, 1e6));
    let mut p = crate::ui_test::Panel::new(310.);
    p.click("Slice", |ui| camera.layers(ui, 3, false, None));
    assert_eq!(camera.limits(), (-3., 3.));
    assert_eq!(camera.displayed_limits(false),(-1e6,1e6));
    assert_eq!(camera.displayed_limits(true),(-3.,3.));
    camera.clip = 2.;
    camera.thickness = 1.;
    assert_eq!(camera.limits(), (1.5, 2.5));
    p.click("Cutaway", |ui| camera.layers(ui, 3, false, None));
    assert_eq!(camera.limits(), (-1e6, 2.));
    camera.ribbons = 0.3;
    camera.surface = 0.2;
    p.click("Restore opaque view", |ui| {
        camera.layers(ui, 3, false, None)
    });
    assert_eq!(
        (camera.surface, camera.ribbons, camera.section),
        (1., 1., 0)
    );
}

#[test]
fn trackpad_scroll_pinch_and_shift_use_independent_axes() {
    let mut cam = Camera::default();
    let wheel = |x, y, modifiers| egui::Event::MouseWheel {
        unit: egui::MouseWheelUnit::Point,
        delta: egui::vec2(x, y),
        modifiers,
    };
    let vertical = |y| wheel(0., y, egui::Modifiers::NONE);
    cam.gestures(&[vertical(40.)], Some(false));
    assert!(cam.zoom > 1.);
    let zoom = cam.zoom;
    cam.section = 1;
    cam.gestures(&[vertical(-40.)], Some(false));
    assert_eq!((cam.clip, cam.thickness, cam.zoom), (-1., 6., zoom));
    cam.section = 2;
    cam.gestures(&[vertical(40.)], Some(false));
    assert_eq!((cam.clip, cam.thickness, cam.zoom), (-1., 7., zoom));
    for (x, y) in [(40., 0.), (0., 40.)] {
        cam.gestures(&[wheel(x, y, egui::Modifiers::SHIFT)], Some(false));
    }
    assert_eq!((cam.clip, cam.thickness, cam.zoom), (1., 7., zoom));
    cam.gestures(&[egui::Event::Zoom(1.5)], Some(false));
    assert_eq!(cam.zoom, zoom * 1.5);
    cam.gestures(&[wheel(0., 40., egui::Modifiers::ALT)], Some(false));
    assert!(cam.zoom > zoom * 1.5);
    let zoom = cam.zoom;
    cam.gestures(&[vertical(40.)], None); // Workspace and ligand-only views
    assert!(cam.zoom > zoom);
    assert_eq!((cam.clip, cam.thickness), (1., 7.));
    cam.gestures(
        &[vertical(-5000.), wheel(5000., 0., egui::Modifiers::SHIFT)],
        Some(false),
    );
    assert_eq!((cam.clip, cam.thickness), (24., 0.5));
    cam.gestures(
        &[vertical(5000.), wheel(-5000., 0., egui::Modifiers::SHIFT)],
        Some(true),
    );
    assert_eq!((cam.clip, cam.thickness), (-150., 40.));
}

#[test]
fn fine_scroll_survives_inspector_redraw_and_ligand_fit_tracks_rotation() {
    let mut cam = Camera {
        section: 2,
        ..Default::default()
    };
    let origin = Vec3::new(17., 2., 6.);
    let atoms = [
        origin + Vec3::new(-4., 1., 2.),
        origin + Vec3::new(2., -2., 4.),
    ];
    let depths = cam.depths(origin, &atoms);
    assert_eq!(depths, Some((-2., 1.)));
    assert_eq!(cam.depths(origin, &[]), None);
    let mut panel = crate::ui_test::Panel::new(245.);
    for _ in 0..4 {
        cam.gestures(
            &[egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(0., 1.),
                modifiers: egui::Modifiers::NONE,
            }],
            Some(false),
        );
        panel.show(|ui| cam.layers(ui, 3, false, depths));
    }
    assert!((cam.thickness - 6.1).abs() < 0.0001);
    panel.click("Fit slice to ligand", |ui| cam.layers(ui, 3, false, depths));
    assert_eq!(cam.limits(), (-2.5, 1.5));
    cam.rot = glam::Quat::IDENTITY;
    let depths = cam.depths(origin, &atoms);
    panel.click("Cutaway", |ui| cam.layers(ui, 3, false, depths));
    panel.click("Cut behind ligand", |ui| cam.layers(ui, 3, false, depths));
    assert_eq!(cam.limits(), (-1e6, 1.5));
    panel.click("Center", |ui| cam.layers(ui, 3, false, depths));
    assert_eq!(cam.clip, 0.);
    panel.click("Fill cut face", |ui| cam.layers(ui, 3, false, depths));
    assert!(!cam.fill_cut);
    for (text, rect, clip) in &panel.labels {
        assert!(rect.right() <= clip.right() + 1., "clipped {text:?}");
    }
}
