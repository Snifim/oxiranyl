//! Capture the application render target only. Never read from the desktop.
use super::*;
#[derive(Default)]
pub struct Export {
    frames: u8,
    pending: Option<(egui::Rect, f32, f64)>,
}
impl Export {
    pub fn request(&mut self) {
        if self.pending.is_none() {
            self.frames = 3;
        }
    }
    pub fn active(&self) -> bool {
        self.frames > 0 || self.pending.is_some()
    }
}

pub fn encode(frame: &egui::ColorImage, rect: egui::Rect, scale: f32) -> Option<Vec<u8>> {
    let px = rect * scale;
    if !px.is_finite()
        || px.width() < 2.
        || px.height() < 2.
        || px.min.x < 0.
        || px.min.y < 0.
        || px.max.x as usize > frame.width()
        || px.max.y as usize > frame.height()
    {
        return None;
    }
    let image = frame.region(&px, None);
    let mut buf = Vec::new();
    let mut encoder = png::Encoder::new(&mut buf, image.width() as u32, image.height() as u32);
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.set_pixel_dims(Some(png::PixelDimensions {
        xppu: 11811,
        yppu: 11811,
        unit: png::Unit::Meter,
    }));
    let rgb: Vec<u8> = image
        .pixels
        .iter()
        .flat_map(|c| [c.r(), c.g(), c.b()])
        .collect();
    encoder.write_header().ok()?.write_image_data(&rgb).ok()?;
    Some(buf)
}
impl App {
    pub fn capture_picture(&mut self, ctx: &egui::Context) {
        if self.shell.export.frames == 0 {
            return;
        }
        if self.v.rect.is_none()
            || !self.has_model()
            || self.guide
            || self.studies_open
            || self.shell.info
        {
            self.jobs.status = "Close other panels and choose a 3D study to export.".into();
            self.shell.export = Export::default();
            return;
        }
        if !self.v.loading && !ctx.memory(|m| m.any_popup_open()) {
            self.shell.export.frames -= 1;
            if self.shell.export.frames == 0 {
                self.shell.export.pending = Some((
                    self.v.rect.unwrap(),
                    ctx.pixels_per_point(),
                    ctx.input(|i| i.time),
                ));
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
            }
        }
        ctx.request_repaint();
    }
    pub fn receive_picture(&mut self, ctx: &egui::Context) {
        let Some((rect, scale, start)) = self.shell.export.pending else {
            return;
        };
        let image = ctx.input(|i| {
            i.events.iter().find_map(|event| match event {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        });
        if image.is_none() && ctx.input(|i| i.time - start < 5.) {
            ctx.request_repaint();
            return;
        }
        self.shell.export.pending = None;
        self.jobs.status = match image.and_then(|i| encode(&i, rect, scale)) {
            Some(bytes) => save("Oxiranyl-view.png", &bytes),
            None => "View unavailable or resized during export. Please retry.".into(),
        };
    }
}
#[test]
fn retina_export_crops_chrome_and_rejects_out_of_bounds() {
    let frame = egui::ColorImage::new([8, 10], Color32::WHITE);
    let rect = egui::Rect::from_min_max(egui::pos2(1., 1.), egui::pos2(4., 3.));
    let bytes = encode(&frame, rect, 2.).unwrap();
    let decoded = png::Decoder::new(std::io::Cursor::new(bytes))
        .read_info()
        .unwrap();
    assert_eq!(decoded.info().size(), (6, 4));
    assert_eq!(decoded.info().pixel_dims.unwrap().xppu, 11811);
    assert!(encode(&frame, rect, 3.).is_none());
}
