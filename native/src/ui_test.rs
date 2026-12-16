//! Simulate a pointer on the actual egui controls without a desktop or application data.
use eframe::egui::{self, pos2, vec2, Event, Pos2, Rect, Ui};

pub struct Panel {
    ctx: egui::Context,
    width: f32,
    fields: Vec<Rect>,
    arrows: Vec<Rect>,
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
            fields: Vec::new(),
            arrows: Vec::new(),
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
        self.arrows.clear();
        self.fields.clear();
        for shape in output.shapes {
            if let egui::Shape::Rect(r) = &shape.shape {
                if r.corner_radius.nw == 11 || r.corner_radius.nw == 16 {
                    self.fields.push(r.rect);
                }
            }
            if let egui::Shape::Path(path) = &shape.shape {
                if path.points.len() == 3 {
                    self.arrows.push(Rect::from_points(&path.points));
                }
            }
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

#[test]
fn study_picker_keeps_text_and_arrow_inside_closed_and_open_controls() {
    for scale in [0.85, 1., 1.2, 1.5] {
        for (index, label) in crate::SYSTEMS.iter().enumerate() {
            let mut panel = Panel::new(470.);
            panel.ctx.set_pixels_per_point(scale);
            panel.ctx.set_theme(if index % 2 == 0 {
                egui::Theme::Dark
            } else {
                egui::Theme::Light
            });
            let mut selected = index;
            let bounds = std::cell::Cell::new(Rect::NOTHING);
            let mut draw = |ui: &mut Ui| {
                ui.spacing_mut().button_padding.x = 0.;
                ui.horizontal(|ui| bounds.set(crate::study_picker(ui, &mut selected).rect));
            };
            panel.show(&mut draw);
            for open in [false, true] {
                if open {
                    panel.click(label, &mut draw);
                    assert!(panel
                        .labels
                        .iter()
                        .any(|(s, _, _)| s != *label && crate::SYSTEMS.contains(&s.as_str())));
                }
                let rect = bounds.get();
                let text = panel.label(label);
                let arrow = panel
                    .arrows
                    .iter()
                    .find(|r| rect.contains_rect(**r))
                    .expect("visible arrow");
                assert!(text.left() - rect.left() >= 8. && rect.right() - arrow.right() >= 8.);
                assert!(arrow.left() - text.right() >= 5.);
                assert!((text.center().y - arrow.center().y).abs() <= 1.5);
            }
        }
    }
}
#[test]
fn entry_padding_and_baseline_match_for_hints_and_text() {
    for scale in [0.85, 1., 1.2, 1.3] {
        for multiline in [false, true] {
            let mut panel = Panel::new(350.);
            panel.ctx.set_pixels_per_point(scale);
            let mut sample = String::new();
            let mut previous = None;
            for value in ["", "Type here"] {
                sample.clear();
                sample.push_str(value);
                panel.show(|ui| {
                    let edit = if multiline {
                        egui::TextEdit::multiline(&mut sample)
                    } else {
                        egui::TextEdit::singleline(&mut sample)
                    };
                    crate::appearance::entry(ui, 215., edit.hint_text("Type here"), multiline);
                });
                let text = panel.label("Type here");
                let field = panel.fields[0];
                assert!((10.0..=12.5).contains(&(text.left() - field.left())));
                if multiline {
                    assert!(text.top() - field.top() >= 8.);
                } else {
                    assert!((text.center().y - field.center().y).abs() <= 1.5);
                }
                if let Some(hint) = previous {
                    assert!(text.min.distance(hint) <= 1.5);
                }
                previous = Some(text.min);
            }
        }
    }
}
