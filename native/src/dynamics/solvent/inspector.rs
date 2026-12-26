//! One read-only analysis per selected residue, computed outside the render loop.
use super::*;

const CLASSES: [(u8, &str); 4] = [
    (1, "Any ≤4 Å"),
    (2, "Polar"),
    (4, "Packing"),
    (8, "H geometry"),
];

fn hits(run: &J, key: &str, bit: u8) -> usize {
    list(&run["fp"][key]["bins"])
        .iter()
        .filter(|v| count(v) as u8 & bit != 0)
        .count()
}
type Ranked<'a> = Vec<(&'a str, Vec<usize>)>;
pub(super) fn ranking<'a>(
    keys: &'a [J],
    runs: &[J],
    bit: u8,
) -> (Ranked<'a>, Vec<usize>, Vec<usize>) {
    let rows: Ranked = keys
        .iter()
        .map(|key| {
            let k = raw(key);
            (k, runs.iter().map(|r| hits(r, k, bit)).collect())
        })
        .collect();
    let mut maxima = vec![];
    let mut cutoffs = vec![];
    for i in 0..runs.len() {
        let mut col: Vec<_> = rows.iter().map(|(_, h)| h[i]).collect();
        col.sort_unstable_by(|a, b| b.cmp(a));
        maxima.push(col.first().copied().unwrap_or(0));
        cutoffs.push(col.get(4).copied().unwrap_or(0).max(1));
    }
    (rows, maxima, cutoffs)
}

fn trace(
    ui: &mut Ui,
    title: &str,
    ts: &[f64],
    a: &J,
    b: Option<&J>,
    focus: usize,
) -> Option<usize> {
    let v = samples(a);
    let other = b.map(samples);
    if ts.is_empty() || v.len() != ts.len() || other.as_ref().is_some_and(|o| o.len() != ts.len()) {
        muted(ui, format!("{title} unavailable"));
        return None;
    }
    ui.strong(title);
    let mut chart = crate::chart::Trace::new(title, &v);
    chart.b = other.as_deref();
    chart.times = Some(ts);
    chart.interactive = true;
    chart.height = 112.;
    chart.focus = Some(focus);
    chart.show(ui)
}
impl Study {
    pub(super) fn open_inspector(&mut self) {
        if self.session.is_some() || self.selected.is_empty() {
            return;
        }
        if self.page == 7 && raw(&self.result["inspector"]["key"]) == self.selected {
            return;
        }
        self.playback.play = false;
        self.explore.sync(&self.result, &self.selected);
        if self.page == 8 {
            self.diagnostic=self.playback.ids[self.explore.tools.lane];
            self.explore.inspected=self.explore.tools.sample;
        } else if self.page==5 {
            self.explore.inspected=self.explore.motion_sample;
        } else if self.page != 7 {
            self.explore.inspected = self.playback.sample[self.playback.frame];
        }
        if raw(&self.result["inspector"]["key"]) == self.selected {
            self.page = 7;
            return;
        }
        self.send(json!({"op":"inspect","key": self.result["key"],"viewRevision":self.result["viewRevision"],"residue":self.selected}));
        if self.session.is_some() {
            self.note = format!(
                "Reading saved samples for {}…",
                named(&self.result, &self.selected)
            );
        }
    }
    pub(super) fn inspector_ui(&mut self, ui: &mut Ui) {
        let d = &self.result;
        let k = self.selected.as_str();
        let inspect = &d["inspector"];
        let runs = list(&d["runs"]);
        if raw(&inspect["key"]) != k || runs.is_empty() {
            self.page = 3;
            return;
        }
        let n = count(&d["plan"]["intervals"]) + 1;
        self.diagnostic = self.diagnostic.min(runs.len() - 1);
        let mut next = k;
        ui.horizontal_wrapped(|ui| {
            egui::ComboBox::from_id_salt("inspect-residue")
                .width(130.)
                .selected_text(RichText::new(named(d, k)).strong())
                .show_ui(ui, |ui| {
                    for item in list(&d["residues"]) {
                        ui.selectable_value(&mut next, raw(item), named(d, raw(item)));
                    }
                });
            ui.separator();
            for (bit, title) in CLASSES {
                ui.selectable_value(&mut self.bit, bit, title);
            }
        });
        if next != k {
            self.selected = next.into();
            self.open_inspector();
            return;
        }
        muted(ui,"Select a run to explore its trace. Each residue counts once per saved sample in each class.");
        let rows: Vec<_> = runs
            .iter()
            .map(|r| {
                let mut cells = vec![label(r)];
                for (bit, _) in CLASSES {
                    cells.push(format!("{:.1}%", 100. * hits(r, k, bit) as f64 / n as f64));
                }
                for i in 0..2 {
                    cells.push(
                        r["pairMeans"][k][i]
                            .as_f64()
                            .map_or("—".to_string(), |v| format!("{v:.2}")),
                    );
                }
                cells
            })
            .collect();
        crate::table::show(
            ui,
            "inspector-runs",
            &[
                "Run",
                "Any ≤4 Å",
                "Polar",
                "Packing",
                "H geometry",
                "Mean Coulomb",
                "Mean LJ",
            ],
            &rows,
            Some(&mut self.diagnostic),
        );
        ui.horizontal_wrapped(|ui| {
            for temp in list(&d["plan"]["temperatures"]) {
                let values: Vec<_> = runs
                    .iter()
                    .filter(|r| r["temperature"] == *temp)
                    .map(|r| hits(r, k, self.bit))
                    .collect();
                if values.len() >= 2 {
                    let lo = *values.iter().min().unwrap() as f64 * 100. / n as f64;
                    let hi = *values.iter().max().unwrap() as f64 * 100. / n as f64;
                    ui.label(format!(
                        "{temp} K   {lo:.1}–{hi:.1}%   ·   {:.1} pp spread across {} runs",
                        hi - lo,
                        values.len()
                    ));
                } else if values.len() == 1 {
                    muted(ui, format!("{temp} K   ·   one run only"));
                }
            }
        });
        muted(ui,"Spread is the range in percentage points for the selected class. Mean energies cover all samples in kJ/mol.");
        ui.separator();
        let idx = self.diagnostic;
        let run = &runs[idx];
        let row = &inspect["rows"][idx];
        let t = &row["traces"];
        let times = samples(&t["ps"]);
        if times.len() != n {
            ui.label("Incomplete time grid. Reopen the study.");
            return;
        }
        let spans = list(&row["episodes"][self.bit.to_string()]);
        let switches = spans
            .iter()
            .map(|s| usize::from(count(&s["first"]) > 0) + usize::from(count(&s["last"]) + 1 < n))
            .sum::<usize>();
        let longest = spans
            .iter()
            .max_by(|a, b| num(&a["spanPs"]).total_cmp(&num(&b["spanPs"])));
        let sample = &mut self.explore.inspected;
        *sample = (*sample).min(n - 1);
        let mut jump = false;
        ui.horizontal_wrapped(|ui| {
            ui.strong(label(run));
            ui.label(format!(
                "{} / {n} samples    ·    {switches} switches    ·    {} stretches",
                hits(run, k, self.bit),
                spans.len()
            ));
            if let Some(s) = longest {
                if ui
                    .button(format!("Longest   {:.3} ps", num(&s["spanPs"])))
                    .clicked()
                {
                    *sample = count(&s["first"]);
                }
            }
        });
        let (rect, response) = ui.allocate_exact_size(
            egui::vec2(ui.available_width(), 17.),
            egui::Sense::click_and_drag(),
        );
        ui.painter()
            .rect_filled(rect, 3., ui.visuals().faint_bg_color);
        let stride = rect.width() / n as f32;
        let x = |i: usize| rect.left() + stride * i as f32;
        for event in spans {
            let mut band = rect;
            band.min.x = x(count(&event["first"]));
            band.max.x = x(count(&event["last"]) + 1);
            ui.painter()
                .rect_filled(band, 1., crate::chart::ink(ui).second);
        }
        if let Some(pos) = response.interact_pointer_pos().or(response.hover_pos()) {
            let i = (((pos.x - rect.left()) / stride) as usize).min(n - 1);
            if response.clicked() || response.dragged() {
                *sample = i;
            }
            let present = count(&run["fp"][k]["bins"][i]) as u8 & self.bit != 0;
            response.on_hover_text(format!(
                "Sample {}    {:.3} ps    {}",
                i + 1,
                times[i],
                if present { "Present" } else { "Absent" }
            ));
        }
        ui.painter().vline(
            x(*sample) + 0.5 * stride,
            rect.y_range(),
            (2., crate::chart::ink(ui).primary),
        );
        if !spans.is_empty() {
            ui.collapsing("Continuous stretches",|ui|{
                muted(ui,"First to last observed sample. A single sample spans 0 ps. An edge may truncate the event. These spans do not establish lifetimes.");
                egui::ScrollArea::vertical().id_salt("events").max_height(145.).show(ui,|ui|{
                    for s in spans{
                        let (a,b)=(count(&s["first"]),count(&s["last"]));
                        ui.horizontal_wrapped(|ui|{
                            if ui.small_button(format!("Start {}",a+1)).clicked(){*sample=a;}
                            if ui.small_button(format!("End {}",b+1)).clicked(){*sample=b;}
                            ui.label(format!("{:.3} – {:.3} ps    ·    {:.3} ps",times[a],times[b],num(&s["spanPs"])));
                            if a==0 || b+1==n{muted(ui,"At recording edge");}
                        });
                    }
                });
            });
        }
        ui.horizontal_wrapped(|ui| {
            let mut one = *sample + 1;
            if ui
                .add(egui::Slider::new(&mut one, 1..=n).text("Sample"))
                .changed()
            {
                *sample = one - 1;
            }
            ui.strong(format!("{:.3} ps", times[*sample]));
            jump = ui.button("View sample in 3D").clicked();
        });
        let s = *sample;
        let pair = &row["nearest"][s];
        let mut center = None;
        ui.horizontal_wrapped(|ui| {
            if pair.is_object() {
                let a = count(&pair["ids"][0]);
                let b = count(&pair["ids"][1]);
                ui.strong(format!(
                    "{} {} ↔ ligand {}    {:.2} Å",
                    raw(&pair["part"]),
                    tag(d, a),
                    tag(d, b),
                    num(&pair["distance"])
                ));
                if pair["image"] == true {
                    muted(ui, "Periodic contact across the box");
                } else if list(&pair["midpoint"]).len() == 3
                    && ui.button("Focus contact in 3D").clicked()
                {
                    center = Some(vec3(&pair["midpoint"]));
                    jump = true;
                }
            } else {
                ui.label("No heavy pair within 4 Å at this sample.");
            }
            muted(
                ui,
                format!(
                    "Closest pair across run    ·    Backbone {}    Side chain {}",
                    count(&row["counts"]["Backbone"]),
                    count(&row["counts"]["Side chain"])
                ),
            );
        });
        let tracks = eligible(d, k);
        if !tracks.is_empty() {
            ui.horizontal_wrapped(|ui| {
                for name in tracks {
                    ui.selectable_value(&mut self.explore.triple, name.clone(), name);
                }
            });
        } else {
            muted(
                ui,
                "No qualifying hydrogen geometry recorded for this residue.",
            );
        }
        let z = &run["geometry"][&self.explore.triple];
        if z["angle"][s].is_number() {
            let hit = list(&z["hits"]).iter().any(|v| count(v) == s);
            ui.label(format!(
                "D–A  {:.2} Å    H–A  {:.2} Å    D–H–A  {:.1}°    ·    {}",
                num(&z["da"][s]),
                num(&z["ha"][s]),
                num(&z["angle"][s]),
                if hit {
                    "Meets geometry"
                } else {
                    "Outside geometry"
                }
            ));
        } else if !self.explore.triple.is_empty() {
            muted(ui, "Geometry unavailable in this image.");
        }
        ui.add_space(4.);
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 23.;
            for (key, title) in [
                ("coulomb", "Coulomb"),
                ("lj", "Lennard-Jones"),
                ("main", "Backbone"),
                ("side", "Side chain"),
            ] {
                metric(ui, title, format!("{:.2}", num(&t[key][s])));
            }
            if let Some(chi) = t["chi1"][s].as_f64() {
                metric(ui, "χ1", format!("{chi:.1}°"));
            }
        });
        muted(ui,"Direct ligand–residue terms in kJ/mol omit solvent, periodic images, PME and entropy. They cannot establish affinity.");
        muted(ui,"Click a trace to choose the exact sample. Solid and dashed lines follow the order shown.");
        let mut plots = vec![
            ("Coulomb / LJ · kJ/mol", &t["coulomb"], Some(&t["lj"])),
            (
                "Backbone / side chain · kJ/mol",
                &t["main"],
                Some(&t["side"]),
            ),
        ];
        if z["angle"][s].is_number() {
            plots.push(("D–A / H–A · Å", &z["da"], Some(&z["ha"])));
            plots.push(("D–H–A · degrees", &z["angle"], None));
        }
        for chunk in plots.chunks(if ui.available_width() > 620. { 2 } else { 1 }) {
            ui.columns(chunk.len(), |cols| {
                for (col, (title, a, b)) in cols.iter_mut().zip(chunk) {
                    if let Some(i) = trace(col, title, &times, a, *b, s) {
                        *sample = i;
                    }
                }
            });
        }
        if t["chi1"][s].is_number() {
            let names = list(&inspect["chiAtoms"])
                .iter()
                .map(|i| tag(d, count(i)))
                .collect::<Vec<_>>()
                .join("–");
            if let Some(i) = trace(
                ui,
                &format!("χ1 · {names} · degrees, wraps at ±180°"),
                &times,
                &t["chi1"],
                None,
                s,
            ) {
                *sample = i;
            }
        } else {
            muted(ui, "χ1 is undefined or unavailable for this residue.");
        }
        if jump {
            report::choose_run(&mut self.playback, idx);
            self.explore.cursor = Some(*sample);
            self.explore.show_near = true;
            self.explore.pin = None;
            self.explore.labels = true;
            self.explore.show_bond = true;
            self.playback.play = false;
            self.playback.focus = center;
            self.playback.framing = playback::Framing::Protein;
            self.playback.full = center.is_none();
            for camera in [&mut self.playback.cam, &mut self.playback.other_cam] {
                camera.pan = egui::Vec2::ZERO;
                camera.zoom = 1.;
            }
            if self.bit == 8 && !self.explore.triple.is_empty() {
                self.explore.graph = Graph::Geometry;
            }
            self.page = 4;
        }
    }
}

#[test]
fn top_five_keep_ties_exclude_absences_and_use_active_class() {
    let keys = json!(["a", "b", "c", "d", "e", "f", "g"]);
    let mut a = json!({});
    for (key, n) in [
        ("a", 6),
        ("b", 6),
        ("c", 4),
        ("d", 3),
        ("e", 2),
        ("f", 2),
        ("g", 1),
    ] {
        a["fp"][key]["bins"] = json!(vec![3; n]);
    }
    let runs = json!([a, {}]);
    let (rows, peaks, cutoffs) = ranking(list(&keys), list(&runs), 2);
    assert_eq!(peaks, [6, 0]);
    assert_eq!(cutoffs, [2, 1]);
    assert_eq!(rows.iter().filter(|(_, r)| r[0] >= cutoffs[0]).count(), 6);
    assert_eq!(ranking(list(&keys), list(&runs), 8).1, [0, 0]);
}
