use crate::{jobs::*, mesh::list};
use base64::{engine::general_purpose::STANDARD, Engine};
use eframe::egui::{self, Ui};
use serde_json::Value as J;

const FORMS: [&str; 4] = ["Solid", "Liquid", "Stock", "Product"];
struct Row {
    name: String,
    form: usize,
    mw: f64,
    eq: f64,
    purity: f64,
    extra: f64,
    svg: String,
}
impl Default for Row {
    fn default() -> Self {
        Self {
            name: String::new(),
            form: 0,
            mw: 0.,
            eq: 1.,
            purity: 100.,
            extra: 0.,
            svg: String::new(),
        }
    }
}
impl Row {
    fn amounts(&self, scale: f64) -> [String; 4] {
        let mut a = std::array::from_fn(|_| "—".to_string());
        let fmt = |x: f64| {
            if x.is_finite() {
                format!("{x:.4}")
            } else {
                "—".into()
            }
        };
        let n = scale * self.eq;
        if n <= 0. || !n.is_finite() {
            return a;
        }
        a[0] = fmt(n);
        if self.form == 2 {
            if self.extra > 0. {
                a[2] = fmt(n / self.extra)
            }
            return a;
        }
        if self.mw <= 0. || self.purity <= 0. || self.purity > 100. {
            return a;
        }
        let pure = n * self.mw;
        if self.form == 3 {
            a[1] = fmt(pure);
            if self.extra > 0. {
                a[3] = fmt(self.extra * self.purity / pure)
            }
        } else {
            let mg = pure * 100. / self.purity;
            a[1] = fmt(mg);
            if self.form == 1 && self.extra > 0. {
                a[2] = fmt(mg / self.extra / 1000.)
            }
        }
        a
    }
}
pub struct Sheet {
    scale: f64,
    rows: Vec<Row>,
}
impl Default for Sheet {
    fn default() -> Self {
        Self {
            scale: 1.,
            rows: vec![Row::default()],
        }
    }
}
fn number(ui: &mut Ui, n: &mut f64) {
    ui.add(
        egui::DragValue::new(n)
            .speed(0.01)
            .range(0.0..=1e9)
            .max_decimals(6),
    );
}
impl Sheet {
    pub fn show(&mut self, ui: &mut Ui, j: &mut Jobs) {
        ui.heading("Stoichiometry");
        ui.label("Enter the amount for one equivalent. Review material form, ratios, purity and units before use.");
        ui.horizontal_wrapped(|ui|{
       ui.label("mmol / eq");number(ui,&mut self.scale);
       if ui.button("Add row").clicked(){self.rows.push(Row::default())}
       if ui.button("Export CSV").clicked(){
         let mut csv=String::from("Substance,Form,Scale mmol,MW,Eq,Purity %,Density or molarity or isolated mg,mmol,mg (theoretical for product),mL,Yield %\r\n");
         for r in &self.rows{
           let mut name=r.name.replace('"',"\"\"");
           if name.trim_start().starts_with(['+','-','@','=']){name.insert(0,'\'')}
           csv+=&format!("\"{}\",{},{},{},{},{},{},{}\r\n",name,FORMS[r.form],self.scale,r.mw,r.eq,r.purity,r.extra,r.amounts(self.scale).join(","));
         }
         j.status=save("stoichiometry.csv",csv.as_bytes())
       }
    });
        ui.add_space(12.);
        egui::ScrollArea::horizontal().show(ui, |ui| {
            egui::Grid::new("stoich")
                .striped(true)
                .spacing([14., 12.])
                .show(ui, |ui| {
                    for h in [
                        "Substance",
                        "Form",
                        "g/mol",
                        "Equiv.",
                        "Purity %",
                        "g/mL · M · mg",
                        "mmol",
                        "mg",
                        "mL",
                        "Yield %",
                        "",
                        "",
                    ] {
                        ui.strong(h);
                    }
                    ui.end_row();
                    let mut remove = None;
                    for (i, r) in self.rows.iter_mut().enumerate() {
                        ui.add(
                            egui::TextEdit::singleline(&mut r.name)
                                .hint_text("Name")
                                .desired_width(136.),
                        );
                        egui::ComboBox::from_id_salt(i)
                            .selected_text(FORMS[r.form])
                            .width(84.)
                            .show_ui(ui, |ui| {
                                for (k, s) in FORMS.iter().enumerate() {
                                    if ui.selectable_value(&mut r.form, k, *s).changed() {
                                        r.extra = 0.
                                    }
                                }
                            });
                        number(ui, &mut r.mw);
                        number(ui, &mut r.eq);
                        number(ui, &mut r.purity);
                        if r.form == 0 {
                            ui.label("—");
                        } else {
                            number(ui, &mut r.extra)
                        }
                        for x in r.amounts(self.scale) {
                            ui.monospace(x);
                        }
                        if !r.svg.is_empty() && ui.button("Save SVG").clicked() {
                            if let Ok(b) = STANDARD.decode(&r.svg) {
                                j.status = save("structure.svg", &b)
                            }
                        } else if r.svg.is_empty() {
                            ui.label("");
                        }
                        if ui.button("Remove").clicked() {
                            remove = Some(i)
                        }
                        ui.end_row();
                    }
                    if let Some(i) = remove {
                        self.rows.remove(i);
                    }
                });
        });
        ui.label("Extra input by form    Liquid · density (g/mL)     Stock · concentration (M)     Product · isolated mass (mg). Product mg is theoretical.");
        ui.add_space(20.);
        ui.heading("Reaction scheme");
        ui.add_enabled_ui(!j.busy(), |ui| {
            ui.horizontal_wrapped(|ui| {
                if ui.button("Open CDXML / RXN / MOL / SDF").clicked() {
                    match pick(&["cdxml", "rxn", "mol", "sdf", "smi", "rsmi"], 2097152) {
                        Ok(Some((n, s))) => {
                            j.scheme = J::Null;
                            j.file("scheme", &n, &s)
                        }
                        Err(e) => j.status = e,
                        _ => (),
                    }
                }
                ui.add(
                    egui::TextEdit::singleline(&mut j.reaction)
                        .hint_text("Reaction SMILES")
                        .desired_width(350.),
                );
                if ui.button("Read reaction").clicked() {
                    j.scheme = J::Null;
                    j.file("scheme", "reaction.smi", &j.reaction.clone())
                }
            })
        });
        if !j.scheme.is_null() {
            let steps = list(&j.scheme["steps"]);
            for w in list(&j.scheme["warnings"]) {
                ui.label(w.to_string());
            }
            ui.horizontal(|ui| {
                for k in 0..steps.len() {
                    ui.selectable_value(&mut j.step, k, format!("Step {}", k + 1));
                }
            });
            if let Some(step) = steps.get(j.step) {
                for r in list(&step["rows"]) {
                    ui.label(format!(
                        "{}   {}   {} g/mol   {} eq",
                        r["role"], r["formula"], r["mw"], r["equiv"]
                    ));
                }
                if ui.button("Append reviewed step").clicked() {
                    if self.rows.len() == 1 && self.rows[0].name.is_empty() && self.rows[0].mw == 0.
                    {
                        self.rows.clear()
                    }
                    for r in list(&step["rows"]) {
                        self.rows.push(Row {
                            name: r["name"].as_str().unwrap_or("").into(),
                            form: if r["role"] == "product" { 3 } else { 0 },
                            mw: r["mw"].as_f64().unwrap_or_default(),
                            eq: r["equiv"].as_f64().unwrap_or_default(),
                            svg: r["svg"].as_str().unwrap_or("").into(),
                            ..Default::default()
                        })
                    }
                }
            }
        }
    }
}
#[test]
fn units() {
    let mut r = Row {
        form: 1,
        extra: 0.8,
        mw: 100.,
        purity: 50.,
        ..Default::default()
    };
    assert_eq!(r.amounts(2.)[2], "0.5000");
    r.form = 2;
    assert_eq!(r.amounts(2.)[2], "2.5000");
    r.form = 3;
    r.extra = 200.;
    assert_eq!(r.amounts(2.)[3], "50.0000");
}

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
                row.push(format!("{:.1}%", 100. * count(ok) / (count(ok) + count(miss))));
            }
            rows.push(row);
        }
        crate::table::show(ui, "metrics", &["Classifier", "ROC AUC", "Avg. precision",
            "Brier", "Sensitivity", "Specificity"], &rows, None);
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
                for &(name, m) in row {
                    ui.vertical(|ui| {
                        ui.set_width(side);
                        ui.strong(name);
                        let (rect, _) = ui.allocate_exact_size(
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
                        use egui::{vec2, Align2, Color32, FontId, Stroke};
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
                        let line = Stroke::new(1_f32, ui.visuals().widgets.noninteractive.bg_stroke.color);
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
                            Stroke::new(1.25_f32, Color32::from_gray(147)),
                            5.,
                            4.,
                        ));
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
                                    egui::Stroke::new(1.5_f32, ui.visuals().hyperlink_color),
                                );
                            }
                            last = Some(p);
                            ui.painter().circle_filled(p, 3.4, ui.visuals().hyperlink_color);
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
            ui.label(source["link"].as_str().unwrap_or_default());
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
                        row.push(if v.is_array() { format!("{} ± {}", v[0],v[1]) } else { "—".into() });
                    }
                    row.push(r["ratio"].as_f64().map(|v|format!("{v:.2}"))
                        .unwrap_or_else(|| r["published"].as_str().unwrap_or("—").into()));
                } else {
                    row.push(format!("{} {}",r["relation"].as_str().unwrap_or(""),r["value"]).trim().into());
                    row.push(if r["sd"].is_null() { "—".into() } else { r["sd"].to_string() });
                }
                rows.push(row);
            }
            crate::table::show(ui, key, headers, &rows, None);
        }
    }
}
