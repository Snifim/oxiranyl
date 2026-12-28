//! Read-only analysis. Controls belong to a selected state and project revision.
use super::*;
use base64::Engine;
use egui::{pos2, vec2, Align2, Color32, FontId, Stroke, TextureHandle};
use std::collections::HashMap;

const DESCRIPTORS: [(&str, &str); 7] = [
    ("clogp", "cLogP"),
    ("tpsa_A2", "TPSA · Å²"),
    ("molar_mass_g_mol", "Molar mass · g/mol"),
    ("hbd", "H-bond donors"),
    ("hba", "H-bond acceptors"),
    ("rotatable_bonds", "Rotatable bonds"),
    ("fractionCSP3", "Fraction C sp³"),
];

#[derive(Default)]
pub(super) struct Analysis {
    reference: String,
    descriptor: usize,
    counter: String,
    counter_construct: String,
    scenario: J,
    confirmed: bool,
    report: J,
    drawings: HashMap<String, TextureHandle>,
    selected: usize,
    only_pairs: bool,
}

fn flag(v: &J) -> &'static str {
    match v.as_bool() {
        Some(true) => "yes",
        Some(false) => "no",
        None => "unknown",
    }
}

fn image(data: &str) -> Option<egui::ColorImage> {
    let bytes = base64::engine::general_purpose::STANDARD
        .decode(data)
        .ok()?;
    let mut reader = png::Decoder::new(std::io::Cursor::new(bytes))
        .read_info()
        .ok()?;
    if reader.info().size() != (420, 240) {
        return None;
    }
    let mut v = vec![0; 420 * 240 * 4];
    let frame = reader.next_frame(&mut v).ok()?;
    Some(match frame.color_type {
        png::ColorType::Rgb => egui::ColorImage::from_rgb([420, 240], &v[..frame.buffer_size()]),
        png::ColorType::Rgba => egui::ColorImage::from_rgba_unmultiplied([420, 240], &v),
        _ => return None,
    })
}

fn picture(ui: &mut Ui, cache: &mut HashMap<String, TextureHandle>, row: &J, kind: &str) {
    let Some(data) = row["png"].as_str() else {
        return;
    };
    let id = format!("{}-{}", kind, val(&row["state"]));
    if !cache.contains_key(&id) {
        let Some(im) = image(data) else {
            ui.weak("Drawing unavailable");
            return;
        };
        cache.insert(
            id.clone(),
            ui.ctx()
                .load_texture(id.clone(), im, egui::TextureOptions::LINEAR),
        );
    }
    let w = ui.available_width().min(238.);
    ui.add(
        egui::Image::new(&cache[&id])
            .fit_to_exact_size(vec2(w, w * 4. / 7.))
            .corner_radius(9),
    );
}

fn chart(
    ui: &mut Ui,
    points: &[J],
    x_label: &str,
    y_label: &str,
    focus: usize,
    curve: bool,
) -> Option<usize> {
    if points.is_empty() || ui.available_width() < 195. {
        return None;
    }
    let (x, y) = if curve { ("ph", "logd") } else { ("x", "y") };
    let n = |v: &J| v.as_f64().unwrap_or(0.) as f32;
    let range = |fields: &[&str]| {
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for p in points {
            for &k in fields {
                lo = lo.min(n(&p[k]));
                hi = hi.max(n(&p[k]));
            }
        }
        if hi - lo < 1e-5 {
            lo -= 0.5;
            hi += 0.5;
        }
        (lo, hi)
    };
    let (xl, xh) = range(&[x]);
    let (yl, yh) = if curve {
        range(&[y, "low", "high"])
    } else {
        range(&[y])
    };
    ui.strong(y_label);
    let (rect, response) =
        ui.allocate_exact_size(vec2(ui.available_width(), 196.), egui::Sense::click());
    let plot = egui::Rect::from_min_max(rect.min + vec2(67., 12.), rect.max - vec2(30., 42.));
    let painter = ui.painter_at(rect);
    let ink = ui.visuals().text_color();
    let dot = if ui.visuals().dark_mode {
        Color32::from_rgb(121, 205, 186)
    } else {
        Color32::from_rgb(15, 111, 106)
    };
    let label = |at, align, text: String| {
        painter.text(at, align, text, FontId::proportional(12.), ink);
    };
    for i in 0..=2 {
        let t = i as f32 / 2.;
        let h = plot.bottom() - plot.height() * t;
        painter.hline(
            plot.x_range(),
            h,
            Stroke::new(1f32, ink.gamma_multiply(0.14)),
        );
        label(
            pos2(plot.left() - 8., h),
            Align2::RIGHT_CENTER,
            format!("{:.2}", yl + (yh - yl) * t),
        );
        label(
            pos2(plot.left() + plot.width() * t, plot.bottom() + 10.),
            Align2::CENTER_TOP,
            format!("{:.2}", xl + (xh - xl) * t),
        );
    }
    label(
        pos2(plot.center().x, rect.bottom()),
        Align2::CENTER_BOTTOM,
        x_label.to_string(),
    );
    let xy = |p: &J, key: &str| {
        pos2(
            plot.left() + (n(&p[x]) - xl) / (xh - xl) * plot.width(),
            plot.bottom() - (n(&p[key]) - yl) / (yh - yl) * plot.height(),
        )
    };
    let mut hover = None;
    let mut best = 15.;
    for (i, p) in points.iter().enumerate() {
        let pt = xy(p, y);
        if curve {
            if i > 0 {
                for key in ["low", "high", y] {
                    painter.line_segment(
                        [xy(&points[i - 1], key), xy(p, key)],
                        if key == y {
                            Stroke::new(2f32, dot)
                        } else {
                            Stroke::new(1f32, ink.gamma_multiply(0.4))
                        },
                    );
                }
            }
        } else {
            painter.circle_filled(pt, 4.5, dot);
        }
        if let Some(cursor) = response.hover_pos() {
            let distance = if curve {
                (cursor.x - pt.x).abs()
            } else {
                cursor.distance(pt)
            };
            if distance < best {
                best = distance;
                hover = Some(i);
            }
        }
    }
    if let Some(p) = points.get(focus) {
        painter.circle_stroke(xy(p, y), 8., Stroke::new(1.5f32, ink));
    }
    if let Some(i) = hover {
        let p = &points[i];
        painter.circle_filled(xy(p, y), 5., ink);
        let clicked = response.clicked();
        response.on_hover_text(format!(
            "{}   {} {}   ·   {} {}",
            val(&p["name"]),
            x_label,
            number(&p[x]),
            y_label,
            number(&p[y])
        ));
        if clicked {
            return Some(i);
        }
    }
    None
}

impl Analysis {
    pub(super) fn reference_id(&self) -> String {
        self.reference.clone()
    }
    pub(super) fn restore_reference(&mut self, id: String) {
        self.reference = id;
    }
    #[cfg(test)]
    pub(super) fn empty(&self) -> bool {
        self.report.is_null() && !self.confirmed
    }
    pub(super) fn sample(&mut self, p: &mut J) {
        let row = json!({"target":"Mock A","endpoint":"IC50","qualifier":"=","value":"10","unit":"nM",
            "scope":"state","assay":"Demo","conditions":"pH 7.4","source":"Fictional","material":"Mock"});
        p["assays"] = json!([{"id":"fixture","row":row}]);
        self.reference = "fixture".into();
        self.confirmed = true;
        self.scenario =
            json!({"mode":"acid","ph":"4","pka":"4","logp":"1","span":"0","source":"Fictional"});
        self.report = json!({"sar":{"context":row,"rows":[{"x":-0.1,"y":8,"name":"Ethanol","row":row},
            {"x":-0.3,"y":7.3,"name":"Methanol","row":row}],"methods":"Display fixture only"},
            "comparison":{"count":0,"deferred":0,"limit":"No calls available · display fixture"},
            "forms":[{"name":"Ethanol","state":"alpha","eligible":true,"canonical":"CCO"}],"selected":"alpha",
            "scenario":{"point":{"ph":4,"neutral":0.5,"logd":0.699,"low":0.699,"high":0.699},"source":"Fictional",
            "curve":[{"ph":0,"logd":1,"low":1,"high":1},{"ph":4,"logd":0.699,"low":0.699,"high":0.699},{"ph":14,"logd":-9,"low":-9,"high":-9}]}});
    }
    pub(super) fn accept(&mut self, report: J) {
        self.report = report;
        self.drawings.clear();
        self.selected = 0;
    }
    pub(super) fn show(&mut self, ui: &mut Ui, p: &J, s: &J, page: usize, job: &mut J) {
        let assays = list(&p["assays"]);
        let mut enabled = true;
        match page {
            5 => {
                ui.strong("Structure–activity series");
                if assays.is_empty() {
                    ui.label("Add measurements with a material, species, construct, conditions and time. Or create a separate SAR practice project above.");
                    return;
                }
                if !assays.iter().any(|a| a["id"] == self.reference) {
                    self.reference = val(&assays[0]["id"]).to_string();
                }
                let desc = |a: &J| {
                    let r = &a["row"];
                    format!(
                        "{} · {} · {} · {} · {}",
                        val(&r["target"]),
                        val(&r["endpoint"]),
                        val(&r["assay"]),
                        val(&r["conditions"]),
                        val(&r["material"])
                    )
                };
                let a = assays
                    .iter()
                    .find(|a| a["id"] == self.reference)
                    .unwrap_or(&assays[0]);
                let before = (
                    self.reference.clone(),
                    self.descriptor,
                    self.counter.clone(),
                    self.counter_construct.clone(),
                );
                ui.weak("Match this observation’s assay context across the project");
                egui::ComboBox::from_id_salt("assay")
                    .width(ui.available_width().min(510.))
                    .selected_text(desc(a))
                    .show_ui(ui, |ui| {
                        for (i, b) in assays.iter().enumerate() {
                            ui.selectable_value(
                                &mut self.reference,
                                val(&b["id"]).to_string(),
                                format!("{}   {}", i + 1, desc(b)),
                            );
                        }
                    });
                if before.0 != self.reference {
                    self.counter.clear();
                    self.counter_construct.clear();
                }
                let a = assays
                    .iter()
                    .find(|a| a["id"] == self.reference)
                    .unwrap_or(a);
                observation(ui, &a["row"]);
                ui.horizontal_wrapped(|ui| {
                    ui.label("X axis");
                    egui::ComboBox::from_id_salt("property")
                        .selected_text(DESCRIPTORS[self.descriptor].1)
                        .show_ui(ui, |ui| {
                            for (i, (_, name)) in DESCRIPTORS.iter().enumerate() {
                                ui.selectable_value(&mut self.descriptor, i, *name);
                            }
                        });
                    if a["row"]["endpoint"] == "IC50" {
                        ui.label("Countertarget");
                        egui::ComboBox::from_id_salt("counter")
                            .selected_text(if self.counter.is_empty() {
                                "None"
                            } else {
                                &self.counter
                            })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(&mut self.counter, String::new(), "None");
                                let mut seen = std::collections::BTreeSet::new();
                                for b in assays {
                                    let name = val(&b["row"]["target"]);
                                    if !name.is_empty() && name.trim() == name
                                        && name.to_lowercase() != val(&a["row"]["target"]).trim().to_lowercase()
                                        && b["row"]["endpoint"] == "IC50"
                                        && seen.insert(name)
                                    {
                                        ui.selectable_value(&mut self.counter, name.into(), name);
                                    }
                                }
                            });
                    }
                });
                if before.2 != self.counter {
                    self.counter_construct.clear();
                }
                if !self.counter.is_empty() {
                    let options = assays.iter().filter(|b| b["row"]["target"] == self.counter
                        && b["row"]["endpoint"] == "IC50")
                        .filter_map(|b| b["row"]["construct"].as_str())
                        .filter(|s| !s.is_empty() && s.trim()==*s)
                        .collect::<std::collections::BTreeSet<_>>();
                    if !options.contains(self.counter_construct.as_str()) {self.counter_construct.clear();}
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Counter construct");
                        egui::ComboBox::from_id_salt("counter construct")
                            .selected_text(if self.counter_construct.is_empty() {"Only if unambiguous"} else {&self.counter_construct})
                            .show_ui(ui,|ui| {
                                ui.selectable_value(&mut self.counter_construct,String::new(),"Only if unambiguous");
                                for name in options {
                                    ui.selectable_value(&mut self.counter_construct,name.to_owned(),name);
                                }
                            });
                    });
                }
                if before
                    != (
                        self.reference.clone(),
                        self.descriptor,
                        self.counter.clone(),
                        self.counter_construct.clone(),
                    )
                {
                    self.accept(J::Null);
                }
            }
            6 => {
                ui.strong("Ionization scenario");
                ui.label("Use a single acidic or basic site. Enter a neutral logP and a pKa from a source or an explicit assumption.");
                let before = self.scenario.clone();
                if self.scenario.is_null() {
                    self.scenario = json!({"mode":"acid","ph":"7.4","span":"0"});
                }
                ui.horizontal_wrapped(|ui| {
                    for (mode, name) in [("acid", "Acid"), ("base", "Base")] {
                        if ui
                            .selectable_label(self.scenario["mode"] == mode, name)
                            .clicked()
                        {
                            self.scenario["mode"] = mode.into();
                        }
                    }
                    ui.weak(format!(
                        "Submitted graph cLogP {}   ·   Formal charge {}",
                        number(&s["properties"]["clogp"]),
                        number(&s["properties"]["formal_charge"])
                    ));
                });
                ui.horizontal_wrapped(|ui| {
                    for (key, label) in [
                        ("ph", "pH"),
                        ("pka", "pKa"),
                        ("span", "pKa ±"),
                        ("logp", "Neutral logP"),
                        ("source", "Source / assumption"),
                    ] {
                        field(ui, &mut self.scenario, key, label, false);
                    }
                });
                let changed = ui
                    .checkbox(
                        &mut self.confirmed,
                        "I assume one ionizable site and negligible partition of the ionized form",
                    )
                    .changed();
                if changed || self.scenario != before {
                    self.accept(J::Null);
                }
                enabled = self.confirmed;
            }
            _ => {
                ui.strong("BBB input sensitivity");
                ui.label("Compare saved reports by chemical form. Relationship suggestions never change your registry.");
                if ui
                    .add_enabled(
                        p["archived"] != true && list(&s["warnings"]).is_empty(),
                        egui::Button::new("Predict & save selected form"),
                    )
                    .clicked()
                {
                    *job = json!({"op":"bbb","state":s["id"]});
                }
            }
        }
        let request = json!({"op":"analysis","state":s["id"],"reference":self.reference,
            "descriptor":DESCRIPTORS[self.descriptor].0,"counter":self.counter,"counterConstruct":self.counter_construct,
            "scenario":if self.confirmed && (page==6 || self.report["scenario"].is_object()) {self.scenario.clone()} else {J::Null}});
        ui.horizontal_wrapped(|ui| {
            let title = match page {
                5 => "Compare series",
                6 => "Calculate scenario",
                _ => "Compare saved forms",
            };
            if ui.add_enabled(enabled, egui::Button::new(title)).clicked() {
                *job = request.clone();
                self.accept(J::Null);
            }
            if self.report.is_object()
                && ui
                    .button("Export research report…")
                    .on_hover_text(
                        "Entire project, measurements, methods and current scenario · HTML",
                    )
                    .clicked()
            {
                *job = request.clone();
                job["op"] = "report".into();
            }
        });
        if self.report.is_null() {
            return;
        }
        ui.separator();
        match page {
            5 => self.sar(ui, job),
            6 => {
                let d = &self.report["scenario"];
                if d.is_null() {
                    return;
                }
                let pt = &d["point"];
                ui.strong(format!(
                    "At pH {}    ·    {:.2}% neutral    ·    logD {}",
                    number(&pt["ph"]),
                    100. * pt["neutral"].as_f64().unwrap_or_default(),
                    number(&pt["logd"])
                ));
                ui.label(format!(
                    "Sensitivity range   {} to {}    ·    {}",
                    number(&pt["low"]),
                    number(&pt["high"]),
                    val(&d["source"])
                ));
                let mut curve = list(&d["curve"]).to_vec();
                let i = curve.partition_point(|p| p["ph"].as_f64() < pt["ph"].as_f64());
                if curve.get(i).is_none_or(|p| p["ph"] != pt["ph"]) {
                    curve.insert(i, pt.clone());
                }
                chart(ui, &curve, "pH", "Estimated logD", i, true);
                ui.weak(val(&d["assumptions"]));
            }
            _ => self.forms(ui, p, job),
        }
    }
    fn forms(&mut self, ui: &mut Ui, p: &J, job: &mut J) {
        ui.strong("Saved chemical forms   ·   0.24 raw scores");
        let c = &self.report["comparison"];
        ui.strong(format!(
            "{} local scores    ·    Range width {}    ·    {} uncertain    ·    Opposing calls {}",
            c["count"],
            number(&c["spread"]),
            c["deferred"],
            flag(&c["disagreement"])
        ));
        ui.weak(val(&c["limit"]));
        for f in list(&self.report["forms"]) {
            ui.push_id(val(&f["state"]), |ui| {
                ui.group(|ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.strong(val(&f["name"]));
                        if f["state"] == self.report["selected"] {
                            ui.label("Selected");
                        }
                        if f["eligible"] != true {
                            ui.label("Outside comparison");
                        }
                        ui.weak(val(&f["suggestion"]));
                        if f["state"] != self.report["selected"]
                            && ui.button("Use this state").clicked()
                        {
                            *job = json!({"select_state":f["state"]});
                        }
                        if f["imported"] == true {
                            ui.label("Imported · unverified");
                        }
                    });
                    picture(ui, &mut self.drawings, f, "form");
                    ui.label(val(&f["canonical"]));
                    let b = &f["bbb"];
                    if !f["result"].is_string() {
                        ui.weak("No saved prediction");
                    } else {
                        ui.strong(format!(
                            "{}   ·   Score {}   ·   Nearest similarity {}",
                            b["label"].as_str().unwrap_or("Withheld"),
                            number(&b["score"]),
                            number(&b["similarity"])
                        ));
                        ui.label(format!(
                            "Source overlap {}    ·    Fit overlap {}",
                            flag(&f["sourceOverlap"]),
                            flag(&b["usedForFit"])
                        ));
                        ui.weak(val(&b["reason"]));
                        let d=&f["logD74"];
                        if d["status"]=="Exploratory" {
                            ui.label(format!("Predicted logD 7.4   {}   ·   Similarity {}   ·   Fit overlap {}",
                                number(&d["estimate"]),number(&d["similarity"]),flag(&d["usedForFit"])));
                        } else if d.is_object() {
                            ui.weak(format!("logD 7.4   ·   {}",val(&d["status"])));
                        }
                    }
                    if f["state"] != self.report["selected"]
                        && f["related"] == true
                        && p["archived"] != true
                        && list(&f["warnings"]).is_empty()
                        && ui.button("Predict & save this form").clicked()
                    {
                        *job = json!({"op":"bbb","state":f["state"]});
                    }
                })
            });
        }
    }
    fn sar(&mut self, ui: &mut Ui, job: &mut J) {
        let d = &self.report["sar"];
        let rows = list(&d["rows"]);
        if let Some(reason) = d["withheld"].as_str() {
            ui.label(format!("SAR withheld · {reason}"));
        }
        ui.strong(format!(
            "{} primary points   ·   {} excluded from point analysis   ·   Spearman ρ {}",
            rows.len(),
            list(&d["exclusions"]).len(),
            number(&d["rho"])
        ));
        ui.collapsing("Methods and inclusion rules", |ui| {
            ui.label(val(&d["methods"]));
        });
        let ready=&d["readiness"];
        if ready.is_object() {
            ui.collapsing(format!("Assay readiness   ·   {} of {} records flagged",ready["flagged"],ready["observations"]), |ui| {
                ui.label(format!("Primary context   ·   {} matched records   ·   {} exact   ·   {} states",
                    ready["primaryRecords"],ready["exactPrimaryRecords"],ready["states"]));
                ui.label(format!("{} nonstereo graphs   ·   {} repeated   ·   {} unresolved states   ·   {} source labels",
                    ready["identifiedParents"],ready["repeatedParents"],ready["unresolvedStates"],ready["sourceLabels"]));
                ui.weak(val(&ready["limits"]));
                ui.strong("Independent structure and series counts unknown");
                ui.label("Planning floors   ·   60 structures in 6 development series and 20 in 3 additional external series. No external panel assessed.");
                let ledger=list(&d["ledger"]).iter().map(|a|(val(&a["id"]),a)).collect::<std::collections::BTreeMap<_,_>>();
                let mut records=list(&ready["records"]).iter().collect::<Vec<_>>();
                records.sort_by_key(|a| list(&a["issues"]).is_empty());
                for a in records {
                    ui.separator();
                    if let Some(row)=ledger.get(val(&a["id"])) {
                        ui.strong(format!("{}   ·   {}   ·   {}",val(&row["name"]),val(&row["target"]),val(&row["reading"])));
                    }
                    let scope=if a["primaryContext"]==true {"Primary context"} else {"Other context"};
                    ui.label(format!("{}   ·   {scope}",val(&a["category"])));
                    ui.weak(format!("Observation {}   ·   state {}",val(&a["id"]),val(&a["state"])));
                    for reason in list(&a["issues"]) {ui.label(val(reason));}
                }
            });
        }
        if d["ambiguousConstruct"]==true {
            ui.label("Ratios withheld. Select one counter construct and compare again.");
        }
        if !list(&d["ratios"]).is_empty() {
            ui.collapsing(format!("Counter / primary IC₅₀   ·   {} pairs",list(&d["ratios"]).len()), |ui| {
                ui.weak("Bounds describe the ratio of reported concentrations. They do not enter point estimates or cliff calculations. No uncertainty propagation.");
                for row in list(&d["ratios"]) {
                    ui.strong(format!("{}    {}",val(&row["name"]),val(&row["display"])));
                    for (i,k,id) in [(0,"primary","primaryID"),(1,"counter","counterID")] {
                        ui.label(format!("{}   ·   {}   ·   {}",k,val(&row["constructs"][i]),val(&row[k])));
                        ui.weak(val(&row[id]));
                    }
                }
            });
        }
        if !list(&d["replicates"]).is_empty() {
            ui.group(|ui| {
                ui.strong("Replicate ranges");
                ui.weak("Observed ranges across labeled records. A record may summarize multiple measurements. No pooling or assumption of independent experiments.");
                for row in list(&d["replicates"]) {
                    ui.push_id(val(&row["observations"][0]["id"]), |ui| ui.collapsing(format!("{} · {} · {}   {} records   ·   pActivity {}–{}",
                        val(&row["name"]), val(&row["target"]), val(&row["construct"]), row["n"],
                        number(&row["low"]), number(&row["high"])), |ui| {
                        for a in list(&row["observations"]) {
                            ui.label(format!("{}   ·   {}   ·   pActivity {}   ·   {}", val(&a["replicate"]), val(&a["reading"]),
                                             number(&a["pActivity"]), val(&a["id"])));
                        }
                    }));
                }
            });
        }
        if let Some(i) = chart(
            ui,
            rows,
            DESCRIPTORS[self.descriptor].1,
            &format!("p{}", val(&d["context"]["endpoint"])),
            self.selected,
            false,
        ) {
            self.selected = i;
        }
        ui.weak(val(&d["structureStatus"]));
        ui.horizontal_wrapped(|ui| {
            for (i, row) in rows.iter().enumerate() {
                ui.selectable_value(
                    &mut self.selected,
                    i,
                    format!("{}  ·  {}", val(&row["name"]), number(&row["y"])),
                );
            }
        });
        if let Some(r) = rows.get(self.selected) {
            ui.group(|ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.strong(format!("Series selection   ·   {}", val(&r["name"])));
                    if r["state"].is_string() && ui.button("Use this state").clicked() {
                        *job = json!({"select_state":r["state"]});
                    }
                });
                picture(ui, &mut self.drawings, r, "core");
                observation(ui, &r["row"]);
                ui.label(format!(
                    "{} {}    ·    pActivity {}    ·    Counter / primary IC₅₀ {}",
                    DESCRIPTORS[self.descriptor].1,
                    number(&r["x"]),
                    number(&r["y"]),
                    number(&r["ratio"])
                ));
            });
        }
        ui.collapsing("Shared core and pair changes", |ui| {
            ui.label(val(&d["core"]));
            ui.checkbox(
                &mut self.only_pairs,
                "Only unique single cuts or candidate cliffs",
            );
            for pair in list(&d["pairs"]) {
                let i = pair["a"].as_u64().unwrap_or_default() as usize;
                let j = pair["b"].as_u64().unwrap_or_default() as usize;
                if i != self.selected && j != self.selected {
                    continue;
                }
                let c = &pair["change"];
                if self.only_pairs && !c.is_array() && pair["cliff"] != true {
                    continue;
                }
                ui.separator();
                ui.strong(format!(
                    "{} → {}    ·    Δp {}    ·    Similarity {}",
                    val(&rows[i]["name"]),
                    val(&rows[j]["name"]),
                    number(&pair["delta"]),
                    number(&pair["tanimoto"])
                ));
                if pair["cliff"] == true {
                    ui.label("Candidate cliff · check assay variability");
                }
                if c.is_array() {
                    ui.label(format!(
                        "R group  {} → {}     ·     Core {}",
                        val(&c[1]),
                        val(&c[2]),
                        val(&c[0])
                    ));
                } else {
                    ui.weak("No unique single-cut change");
                }
            }
        });
        ui.collapsing(format!("Point analysis decisions   ·   {} records",list(&d["ledger"]).len()), |ui| {
            for e in list(&d["ledger"]) {
                ui.strong(format!("{}   ·   {}   ·   {}",val(&e["name"]),val(&e["target"]),val(&e["construct"])));
                ui.label(format!("{}   ·   {}",val(&e["reading"]),val(&e["disposition"])));
                if let Some(note)=e["ratioNote"].as_str().filter(|s|!s.is_empty()) {ui.label(note);}
                ui.weak(format!("{} scope   ·   state {}   ·   observation {}",val(&e["scope"]),val(&e["state"]),val(&e["id"])));
            }
        });
    }
}
