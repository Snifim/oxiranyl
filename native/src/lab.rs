use crate::{jobs::report, mesh::list};
use eframe::egui::{self, Ui};
use serde_json::Value as J;

#[test]
fn calibration_labels_fit_at_desktop_and_compact_widths() {
    let data: J = serde_json::from_str(include_str!("../data/bbb.json")).unwrap();
    for width in [520., 760., 980., 1420.] {
        let ctx = egui::Context::default();
        let output = ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(width, 2400.),
                )),
                ..Default::default()
            },
            |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| assays(ui, true, &data));
            },
        );
        let mut bounds = Vec::new();
        for s in output.shapes {
            if let egui::Shape::Text(t) = s.shape {
                let label = t.galley.text();
                if [
                    "Observed BBB+",
                    "Mean predicted probability",
                    "0.0",
                    "0.2",
                    "0.4",
                    "0.6",
                    "0.8",
                    "1.0",
                    "0%",
                    "20%",
                    "40%",
                    "60%",
                    "80%",
                    "100%",
                ]
                .contains(&label)
                {
                    let r = egui::Rect::from_min_size(t.pos, t.galley.size());
                    assert!(s.clip_rect.contains_rect(r), "{label} clipped at {width}");
                    assert!(
                        !bounds.iter().any(|b| r.intersects(*b)),
                        "{label} overlaps at {width}"
                    );
                    bounds.push(r);
                }
            }
        }
        assert_eq!(bounds.len(), 3 * 14);
    }
}

pub fn assays(ui: &mut Ui, bbb: bool, data: &J) {
    ui.heading(if bbb {
        "Blood–brain barrier"
    } else {
        "Selectivity and cytotoxicity"
    });
    if bbb {
        ui.label("B3DB   ·   1,424 evaluation structures   ·   Binary classification");
        ui.label(data["results"]["limitation"].as_str().unwrap_or_default());
        let mut rows = Vec::new();
        for (name, m) in data["results"]["models"].as_object().unwrap() {
            let mut row = vec![name.clone()];
            for k in ["roc_auc", "average_precision", "brier"] {
                row.push(format!("{:.3}", m[k]["value"].as_f64().unwrap()));
            }
            let count = |s: &str| m["confusion"][s].as_f64().unwrap();
            for (ok, miss) in [("tp", "fn"), ("tn", "fp")] {
                row.push(format!(
                    "{:.1}%",
                    100. * count(ok) / (count(ok) + count(miss))
                ));
            }
            rows.push(row);
        }
        crate::table::show(
            ui,
            "metrics",
            &[
                "Classifier",
                "ROC AUC",
                "Avg. precision",
                "Brier",
                "Sensitivity",
                "Specificity",
            ],
            &rows,
            None,
        );
        ui.add_space(12.);
        ui.heading("Calibration");
        ui.label(
            "The diagonal represents perfect calibration. Points below it indicate overprediction.",
        );
        let available = ui.available_width();
        let gap = ui.spacing().item_spacing.x;
        let columns = ((available + gap) / (242. + gap)).floor().clamp(1., 3.);
        let side = ((available + gap) / columns - gap - 1.).min(352.);
        let models: Vec<_> = data["results"]["models"]
            .as_object()
            .unwrap()
            .iter()
            .collect();
        for row in models.chunks(columns as usize) {
            ui.horizontal_top(|ui| {
                let occupied = (side + gap) * row.len() as f32 - gap;
                ui.add_space(((available - occupied) * 0.5).max(0.));
                for &(name, m) in row {
                    ui.vertical(|ui| {
                        ui.set_width(side);
                        ui.strong(name);
                        let (rect, response) = ui.allocate_exact_size(
                            egui::vec2(side, side + 26.),
                            egui::Sense::hover(),
                        );
                        ui.painter().rect_filled(rect, 8., ui.visuals().panel_fill);
                        let plot = egui::Rect::from_min_max(
                            rect.min + egui::vec2(47., 35.),
                            rect.max - egui::vec2(19., 52.),
                        );
                        let pt = |x: f32, y: f32| {
                            egui::pos2(
                                plot.left() + x * plot.width(),
                                plot.bottom() - y * plot.height(),
                            )
                        };
                        use egui::{vec2, Align2, FontId, Stroke};
                        let ink = ui.visuals().text_color();
                        let paint = ui.painter();
                        paint.text(
                            plot.left_top() - vec2(0., 12.),
                            Align2::LEFT_BOTTOM,
                            "Observed BBB+",
                            FontId::proportional(13.),
                            ink,
                        );
                        paint.text(
                            plot.center_bottom() + vec2(0., 29.),
                            Align2::CENTER_TOP,
                            "Mean predicted probability",
                            FontId::proportional(13.),
                            ink,
                        );
                        let line =
                            Stroke::new(1_f32, ui.visuals().widgets.noninteractive.bg_stroke.color);
                        for tick in 0..=5 {
                            let t = tick as f32 / 5.;
                            paint.line_segment([pt(t, 0.), pt(t, 1.)], line);
                            paint.line_segment([pt(0., t), pt(1., t)], line);
                            paint.text(
                                pt(t, 0.) + vec2(0., 10.),
                                Align2::CENTER_TOP,
                                format!("{t:.1}"),
                                FontId::proportional(11.5),
                                ink,
                            );
                            paint.text(
                                pt(0., t) - vec2(10., 0.),
                                Align2::RIGHT_CENTER,
                                format!("{}%", tick * 20),
                                FontId::proportional(11.5),
                                ink,
                            );
                        }
                        paint.extend(egui::Shape::dashed_line(
                            &[pt(0., 0.), pt(1., 1.)],
                            Stroke::new(1.25_f32, crate::chart::ink(ui).second),
                            5.,
                            4.,
                        ));
                        if let Some(q)=response.hover_pos().filter(|q|plot.contains(*q)){
                            let line=(1.,crate::appearance::colors(ui).secondary);
                            paint.vline(q.x,plot.y_range(),line);
                            paint.hline(plot.x_range(),q.y,line);
                        }
                        let mut last = None;
                        for bin in list(&m["calibration"]) {
                            let (Some(x), Some(y)) =
                                (bin["predicted"].as_f64(), bin["observed"].as_f64())
                            else {
                                continue;
                            };
                            let p = pt(x as f32, y as f32);
                            if let Some(prev) = last {
                                ui.painter().line_segment(
                                    [prev, p],
                                    egui::Stroke::new(1.5_f32, crate::chart::ink(ui).primary),
                                );
                            }
                            last = Some(p);
                            ui.painter()
                                .circle_filled(p, 3.4, crate::chart::ink(ui).primary);
                            ui.interact(
                                egui::Rect::from_center_size(p, egui::vec2(13., 13.)),
                                ui.id().with((name, bin["bin"].to_string())),
                                egui::Sense::hover(),
                            )
                            .on_hover_text(format!(
                                "{:.1}% predicted · {:.1}% observed · n = {}",
                                x * 100.,
                                y * 100.,
                                bin["n"]
                            ));
                        }
                    });
                }
            });
        }
        ui.label("Sensitivity and specificity use a threshold of 0.50. Hover over a point for its bin count.");
        for (name, m) in data["results"]["models"].as_object().unwrap() {
            ui.collapsing(format!("{name} · calibration and confusion matrix"), |ui| {
                report(ui, m)
            });
        }
    } else {
        ui.label("Published enzyme assays   ·   Human / Tv IC₅₀ above 1 favors Tv inhibition. No fitted predictor in this panel.");
        for (i, key) in ["panel", "host"].iter().enumerate() {
            ui.add_space(16.);
            let source = &data["sources"][i];
            ui.label(source["assay"].as_str().unwrap_or_default());
            ui.hyperlink(source["link"].as_str().unwrap_or_default());
            let headers: &[&str] = if i == 0 {
                &["Compound", "Tv β5 · nM", "Human β5 · nM", "Selectivity"]
            } else {
                &["Compound", "HEK293T CC₅₀ · µM", "SD"]
            };
            let mut rows = Vec::new();
            for r in list(&data[*key]) {
                let mut row = vec![r["name"].as_str().unwrap_or_default().to_string()];
                if i == 0 {
                    for col in ["tv", "human"] {
                        let v = &r[col];
                        row.push(if v.is_array() {
                            format!("{} ± {}", v[0], v[1])
                        } else {
                            "—".into()
                        });
                    }
                    row.push(
                        r["ratio"]
                            .as_f64()
                            .map(|v| format!("{v:.2}"))
                            .unwrap_or_else(|| r["published"].as_str().unwrap_or("—").into()),
                    );
                } else {
                    row.push(
                        format!("{} {}", r["relation"].as_str().unwrap_or(""), r["value"])
                            .trim()
                            .into(),
                    );
                    row.push(if r["sd"].is_null() {
                        "—".into()
                    } else {
                        r["sd"].to_string()
                    });
                }
                rows.push(row);
            }
            crate::table::show(ui, key, headers, &rows, None);
        }
    }
}
