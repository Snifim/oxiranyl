//! Simulate a pointer on the actual egui controls without a desktop or application data.
use eframe::egui::{self, pos2, vec2, Event, Pos2, Rect, Ui};

pub struct Panel {
    ctx: egui::Context,
    width: f32,
    pub labels: Vec<(String, Rect, Rect)>,
}

impl Panel {
    pub fn new(width: f32) -> Self {
        let ctx = egui::Context::default();
        crate::install_fonts(&ctx);
        ctx.all_styles_mut(|style| {
            style.spacing.button_padding = vec2(9., 6.);
            style.spacing.interact_size.y = 29.;
            style.spacing.item_spacing = vec2(8., 9.);
            for kind in [egui::TextStyle::Body, egui::TextStyle::Button] {
                style.text_styles.get_mut(&kind).unwrap().size = 14.;
            }
        });
        Self {
            ctx,
            width,
            labels: Vec::new(),
        }
    }

    fn frame(&mut self, draw: &mut impl FnMut(&mut Ui), pointer: Option<(Pos2, bool)>) {
        let mut input = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(pos2(0., 0.), vec2(self.width, 2800.))),
            ..Default::default()
        };
        if let Some((pos, pressed)) = pointer {
            input.events.push(Event::PointerMoved(pos));
            input.events.push(Event::PointerButton {
                pos,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: Default::default(),
            });
        }
        let output = self.ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| draw(ui));
        });
        self.labels.clear();
        for shape in output.shapes {
            if let egui::Shape::Text(t) = shape.shape {
                self.labels.push((
                    t.galley.text().into(),
                    t.galley.rect.translate(t.pos.to_vec2()),
                    shape.clip_rect,
                ));
            }
        }
    }

    pub fn label(&self, name: &str) -> Rect {
        self.labels
            .iter()
            .find(|(s, _, _)| s == name)
            .unwrap_or_else(|| {
                panic!(
                    "No {name:?} in {:?}",
                    self.labels.iter().map(|l| &l.0).collect::<Vec<_>>()
                )
            })
            .1
    }

    pub fn show(&mut self, mut draw: impl FnMut(&mut Ui)) {
        self.frame(&mut draw, None);
        self.frame(&mut draw, None);
    }

    pub fn click(&mut self, name: &str, mut draw: impl FnMut(&mut Ui)) {
        self.show(&mut draw);
        self.click_at(self.label(name).center(), draw);
    }

    pub fn click_at(&mut self, pos: Pos2, mut draw: impl FnMut(&mut Ui)) {
        self.frame(&mut draw, Some((pos, true)));
        self.frame(&mut draw, Some((pos, false)));
        self.frame(&mut draw, None);
    }
}

#[test]
fn table_centers_complete_values_and_selects_pose() {
    for w in [310., 580., 1100.] {
        let mut panel = Panel::new(w);
        let mut selection = 0;
        let headers = ["Pose", "Value"];
        let rows = ["43.7 ± 12.3", ">72", "—", "4.29 ± 2.23"]
            .iter()
            .enumerate()
            .map(|(i, x)| vec![format!("Pose {}", i + 1), x.to_string()])
            .collect::<Vec<_>>();
        panel.click("Pose 3", |ui| {
            crate::table::show(ui, "poses", &headers, &rows, Some(&mut selection))
        });
        assert_eq!(selection, 2);
        panel.show(|ui| crate::table::show(ui, "panel", &headers, &rows, None));
        for row in &rows {
            let dx = panel.label(&row[1]).center().x - panel.label("Value").center().x;
            assert!(dx.abs() <= 1., "misaligned value at {w} by {dx}");
        }
    }
}
