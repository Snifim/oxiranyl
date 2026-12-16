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
       attributes:&w::vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x3,3=>Float32]}]},
       fragment:Some(w::FragmentState{module:&shader,entry_point:Some("fs"),compilation_options:Default::default(),
           targets:&[Some(w::ColorTargetState { format:state.target_format, blend:Some(w::BlendState::ALPHA_BLENDING),write_mask })]}),
       primitive:Default::default(),depth_stencil:Some(w::DepthStencilState{format:w::TextureFormat::Depth24Plus,
           depth_write_enabled:true,depth_compare,stencil:Default::default(),bias:Default::default()}),
       multisample:w::MultisampleState{count:4,..Default::default()},multiview:None,cache:None})
        };
        let pipeline = make_pipeline(w::ColorWrites::ALL, w::CompareFunction::LessEqual);
        let depth_pipeline = make_pipeline(w::ColorWrites::empty(), w::CompareFunction::Less);
        let volume_shader = d.create_shader_module(w::include_wgsl!("density.wgsl"));
        let volume_pipeline = d.create_render_pipeline(&w::RenderPipelineDescriptor {
            label: Some("Pose density"),
            layout: None,
            vertex: w::VertexState {
                module: &volume_shader,
                entry_point: Some("vs"),
                compilation_options: Default::default(),
                buffers: &[],
            },
            fragment: Some(w::FragmentState {
                module: &volume_shader,
                entry_point: Some("fs"),
                compilation_options: Default::default(),
                targets: &[Some(w::ColorTargetState {
                    format: state.target_format,
                    blend: Some(w::BlendState::PREMULTIPLIED_ALPHA_BLENDING),
                    write_mask: w::ColorWrites::ALL,
                })],
            }),
            primitive: Default::default(),
            depth_stencil: Some(w::DepthStencilState {
                format: w::TextureFormat::Depth24Plus,
                depth_write_enabled: false,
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
        });
        let camera = d.create_buffer(&w::BufferDescriptor {
            label: Some("Camera"),
            size: 128,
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
            queue: state.queue.clone(),
            camera,
            bindings,
            device: d.clone(),
        })
    }
    pub fn upload_volume(&self, v: &crate::density::Volume) -> w::BindGroup {
        let n = v.n as u32;
        let texture = self.device.create_texture_with_data(
            &self.queue,
            &w::TextureDescriptor {
                label: Some("Pose occupancy and score"),
                size: w::Extent3d {
                    width: n,
                    height: n,
                    depth_or_array_layers: n,
                },
                mip_level_count: 1,
                sample_count: 1,
                dimension: w::TextureDimension::D3,
                format: w::TextureFormat::Rgba8Unorm,
                usage: w::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            w::util::TextureDataOrder::LayerMajor,
            &v.texels(),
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
                label: Some("Pose grid bounds"),
                contents: bytemuck::bytes_of(&v.center.extend(v.side).to_array()),
                usage: w::BufferUsages::UNIFORM,
            });
        self.device.create_bind_group(&w::BindGroupDescriptor {
            label: Some("Pose volume"),
            layout: &self.volume_pipeline.get_bind_group_layout(0),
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
pub struct Camera {
    pub rot: Quat,
    pub zoom: f32,
    pub pan: egui::Vec2,
    pub section: usize,
    pub clip: f32,
    pub thickness: f32,
    pub surface: f32,
    pub ribbons: f32,
    pub strength: f32,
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
            strength: 0.85,
        }
    }
}
impl Camera {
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

    pub fn layers(&mut self, ui: &mut egui::Ui, style: usize, full: bool) {
        ui.set_min_width(245.);
        ui.heading("Protein layers");
        if style != 1 {
            ui.label("Surface opacity");
            ui.add(egui::Slider::new(&mut self.surface, 0.0..=1.).fixed_decimals(2));
        }
        if style != 0 {
            ui.label("Ribbon opacity");
            ui.add(egui::Slider::new(&mut self.ribbons, 0.0..=1.).fixed_decimals(2));
        }
        ui.add(egui::Slider::new(&mut self.strength, 0.1..=1.).text("Contrast"));
        ui.separator();
        ui.horizontal(|ui| {
            for (i, label) in ["Whole", "Cutaway", "Slice"].iter().enumerate() {
                ui.selectable_value(&mut self.section, i, *label);
            }
        });
        if self.section != 0 {
            let span = if full { 150. } else { 24. };
            ui.add(egui::Slider::new(&mut self.clip, -span..=span).text("Depth · Å"));
            if self.section == 2 {
                ui.add(egui::Slider::new(&mut self.thickness, 0.5..=40.).text("Width · Å"));
            }
            ui.small("Protein only. Rotate to change the plane.");
        }
        if ui.button("Restore opaque view").clicked() {
            self.surface = 1.;
            self.ribbons = 1.;
            self.section = 0;
            self.strength = 0.85;
        }
    }

    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        renderer: &Arc<Renderer>,
        draws: Vec<Draw>,
        layers: Vec<Draw>,
        volume: Option<w::BindGroup>,
        opacity: f32,
        center: Vec3,
        extent: f32,
    ) -> (egui::Rect, bool) {
        let (rect, r) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        if rect.width() < 1. || rect.height() < 1. {
            return (rect, false);
        }
        let delta = r.drag_delta();
        if r.dragged_by(egui::PointerButton::Secondary) || ui.input(|i| i.modifiers.shift) {
            self.pan += delta
        } else if r.dragged() {
            self.rot = (Quat::from_rotation_y(delta.x * 0.009)
                * Quat::from_rotation_x(delta.y * 0.009)
                * self.rot)
                .normalize()
        }
        if r.hovered() {
            self.zoom = (self.zoom * ui.input(|i| (i.smooth_scroll_delta.y * 0.0025).exp()))
                .clamp(0.1, 40.);
        }
        if r.double_clicked() {
            *self = Self::default()
        }
        let w = rect.width();
        let h = rect.height();
        let scale = self.zoom * w.min(h) / extent.max(0.01);
        let mut uniform = [[0.; 4]; 8];
        uniform[..4].copy_from_slice(&Mat4::from_quat(self.rot).to_cols_array_2d());
        uniform[4] = center.extend(0.45 / extent.max(64.)).to_array();
        uniform[5] = [
            scale / w,
            scale / h,
            2. * self.pan.x / w,
            -2. * self.pan.y / h,
        ];
        let (back, front) = self.limits();
        uniform[6] = [front, self.strength, opacity, self.surface];
        uniform[7] = [back, self.ribbons, 0., 0.];
        ui.painter().add(egui_wgpu::Callback::new_paint_callback(
            rect,
            Frame {
                renderer: renderer.clone(),
                draws,
                layers,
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
    layers: Vec<Draw>,
    volume: Option<w::BindGroup>,
    uniform: [[f32; 4]; 8],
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
        for layer in &self.layers {
            p.set_vertex_buffer(0, layer.vertex.slice(..));
            p.set_index_buffer(layer.index.slice(..), w::IndexFormat::Uint32);
            p.set_pipeline(&self.renderer.depth_pipeline);
            p.set_bind_group(0, &self.renderer.depth_bindings, &[]);
            p.draw_indexed(0..layer.count, 0, 0..1);
            p.set_pipeline(&self.renderer.pipeline);
            p.set_bind_group(0, &self.renderer.bindings, &[]);
            p.draw_indexed(0..layer.count, 0, 0..1);
        }
    }
}

#[test]
fn limits_and_reset_use_physical_scene_depth() {
    let mut camera = Camera::default();
    assert_eq!(camera.limits(), (-1e6, 1e6));
    let mut p = crate::ui_test::Panel::new(310.);
    p.click("Slice", |ui| camera.layers(ui, 3, false));
    assert_eq!(camera.limits(), (-3., 3.));
    camera.clip = 2.;
    camera.thickness = 1.;
    assert_eq!(camera.limits(), (1.5, 2.5));
    p.click("Cutaway", |ui| camera.layers(ui, 3, false));
    assert_eq!(camera.limits(), (-1e6, 2.));
    camera.ribbons = 0.3;
    camera.surface = 0.2;
    p.click("Restore opaque view", |ui| camera.layers(ui, 3, false));
    assert_eq!(
        (camera.surface, camera.ribbons, camera.section),
        (1., 1., 0)
    );
}
