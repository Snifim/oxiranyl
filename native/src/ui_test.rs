//! Simulate a pointer on the actual egui controls without a desktop or application data.
use eframe::egui::{self, pos2, vec2, Event, Pos2, Rect, Ui};

pub struct Panel {
    ctx: egui::Context,
    width: f32,
    fields: Vec<Rect>,
    colors: Vec<egui::Color32>,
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
            colors: Vec::new(),
            arrows: Vec::new(),
            labels: Vec::new(),
        }
    }

    pub fn scale(&self, factor: f32) {
        self.ctx.set_pixels_per_point(factor);
    }
    fn frame(&mut self, draw: &mut impl FnMut(&mut Ui), pointer: Option<(Pos2, bool)>) {
        self.frame_events(draw, pointer, Vec::new());
    }

    fn frame_events(
        &mut self,
        draw: &mut impl FnMut(&mut Ui),
        pointer: Option<(Pos2, bool)>,
        events: Vec<Event>,
    ) {
        let mut input = egui::RawInput {
            events,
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
        self.colors.clear();
        for shape in output.shapes {
            if let egui::Shape::Rect(r) = &shape.shape {
                if [crate::appearance::CONTROL_RADIUS, 10].contains(&r.corner_radius.nw)
                    && r.fill
                        == crate::appearance::palette(self.ctx.style().visuals.dark_mode).field
                {
                    self.fields.push(r.rect);
                }
            }
            if let egui::Shape::Path(path) = &shape.shape {
                if path.points.len() == 3 {
                    self.arrows.push(Rect::from_points(&path.points));
                }
            }
            if let egui::Shape::Text(t) = shape.shape {
                let glyph = t
                    .galley
                    .job
                    .sections
                    .first()
                    .map_or(t.fallback_color, |s| s.format.color);
                let color = if glyph == egui::Color32::PLACEHOLDER {
                    t.fallback_color
                } else {
                    glyph
                };
                self.colors.push(t.override_text_color.unwrap_or(color));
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

    // Click once beneath a column label, then give each character a separate
    // frame and a redraw. A single paste cannot catch a field losing focus.
    pub fn type_in(
        &mut self,
        label: &str,
        index: usize,
        text: &str,
        mut draw: impl FnMut(&mut Ui),
    ) {
        self.show(&mut draw);
        let header = self
            .labels
            .iter()
            .filter(|(s, _, _)| s == label)
            .nth(index)
            .unwrap_or_else(|| panic!("Missing {label} #{index}"))
            .1;
        let field = self
            .fields
            .iter()
            .filter(|r| (r.center().x - header.center().x).abs() < 2. && r.top() > header.bottom())
            .min_by(|a, b| a.top().total_cmp(&b.top()))
            .unwrap_or_else(|| panic!("No input under {label} #{index}"));
        self.click_at(field.center(), &mut draw);
        let focused = self
            .ctx
            .memory(|m| m.focused())
            .expect("input must accept focus");
        for ch in text.chars() {
            self.frame_events(&mut draw, None, vec![Event::Text(ch.to_string())]);
            self.frame(&mut draw, None);
            assert!(
                self.ctx.memory(|m| m.has_focus(focused)),
                "{label} #{index} lost focus after {ch:?} at width {}",
                self.width
            );
        }
    }

    pub fn paste(&mut self, text: &str, mut draw: impl FnMut(&mut Ui)) {
        self.frame_events(&mut draw, None, vec![Event::Paste(text.into())]);
        self.frame(&mut draw, None);
    }

    pub fn key(&mut self, key: egui::Key, mut draw: impl FnMut(&mut Ui)) {
        for pressed in [true, false] {
            self.frame_events(&mut draw, None, vec![Event::Key {
                key, physical_key: None, pressed, repeat: false, modifiers: Default::default(),
            }]);
        }
    }

    pub fn section(&mut self, current:&str, next:&str, mut draw:impl FnMut(&mut Ui)) {
        self.show(&mut draw);
        if !self.labels.iter().any(|(s,_,_)|s==next) {
            self.click(current, &mut draw);
        }
        self.click(next,draw);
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
fn table_right_aligns_complete_values_and_selects_pose() {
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
            let dx = panel.label(&row[1]).right() - panel.label("Value").right();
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
                    panel.click("Switch study", &mut draw);
                    assert!(panel
                        .labels
                        .iter()
                        .any(|(s, _, _)| s != *label && crate::SYSTEMS.contains(&s.as_str())));
                }
                let rect = bounds.get();
                let text = panel.label("Switch study");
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
                    crate::appearance::entry(ui, 215., edit, "Type here", multiline);
                });
                let text = panel.label("Type here");
                let field = panel.fields[0];
                assert!((7.0..=9.5).contains(&(text.left() - field.left())));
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

#[test]
fn placeholder_color_is_distinct_from_entered_text_in_both_themes() {
    for dark in [true, false] {
        for multiline in [true, false] {
            let mut panel = Panel::new(350.);
            let ink = egui::Color32::from_gray(if dark { 237 } else { 33 });
            for empty in [true, false] {
                let mut s = if empty { String::new() } else { "Name".into() };
                panel.show(|ui| {
                    ui.visuals_mut().dark_mode = dark;
                    ui.visuals_mut().override_text_color = Some(ink);
                    let edit = if multiline {
                        egui::TextEdit::multiline(&mut s)
                    } else {
                        egui::TextEdit::singleline(&mut s)
                    };
                    crate::appearance::entry(ui, 190., edit, "Name", multiline);
                });
                let gray = crate::appearance::muted(dark);
                let visible = panel
                    .labels
                    .iter()
                    .position(|(s, _, _)| s == "Name")
                    .unwrap();
                assert_eq!(panel.colors[visible], if empty { gray } else { ink });
            }
        }
    }
}

#[test]
fn heading_has_no_duplicate_label_or_overlapping_actions() {
    for width in [340., 600., 845., 870., 1080., 1420.] {
        for mut system in 0..5 {
            let mut panel = Panel::new(width);
            let draw = |ui: &mut Ui| {
                crate::study_heading(ui, &mut system, true, false);
            };
            panel.show(draw);
            let button = panel.label("Switch study");
            assert!(panel
                .labels
                .iter()
                .all(|(s, _, _)| !crate::SYSTEMS.contains(&s.as_str())));
            for (name, rect, clip) in &panel.labels {
                assert!(
                    clip.expand(1.).contains_rect(*rect),
                    "{width} {name} {rect:?} {clip:?}"
                );
                if name != "Switch study" {
                    assert!(!button.intersects(*rect), "{width} {name}");
                }
            }
        }
    }
}

#[test]
fn sorting_does_not_renumber_pose_selection() {
    let rows = vec![
        vec!["Pose 1".to_string(), "-7.20".to_string()],
        vec!["Pose 2".to_string(), "-9.40".to_string()],
        vec!["Pose 3".to_string(), "-8.10".to_string()],
    ];
    let mut panel = Panel::new(350.);
    let mut selected = 0;
    let mut draw = |ui: &mut Ui| {
        crate::table::show(
            ui,
            "pose-sort",
            &["Pose", "Score"],
            &rows,
            Some(&mut selected),
        )
    };
    panel.click("Score", &mut draw);
    assert!(panel.label("Pose 2").top() < panel.label("Pose 1").top());
    panel.click("Pose 2", &mut draw);
    panel.click("Score", &mut draw);
    assert!(panel.label("Pose 2").top() > panel.label("Pose 1").top());
    panel.click("Score", &mut draw);
    assert!(panel.label("Pose 1").top() < panel.label("Pose 2").top());
    assert_eq!(selected, 1);
}
#[test]
fn lower_panel_reserves_space_and_restores_the_view() {
    for height in [340., 540., 880.] {
        let mut panel = Panel::new(700.);
        let mut layout = crate::analysis_panel::Layout::default();
        let mut bottom = 0.;
        let mut shown = 0.;
        let mut hidden = 0.;
        panel.show(|ui| {
            ui.set_max_height(height);
            layout.expanded = true;
            layout.show(ui, "test", |ui| bottom = ui.max_rect().top());
            shown = ui.available_rect_before_wrap().bottom();
        });
        assert!(shown <= bottom);
        panel.show(|ui| {
            ui.set_max_height(height);
            layout.expanded = false;
            layout.show(ui, "test", |_| panic!("collapsed panel was drawn"));
            hidden = ui.available_rect_before_wrap().bottom();
        });
        assert!(hidden > shown + 72.);
    }
}
