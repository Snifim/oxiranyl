//! Playback of explicit-H contacts already classified by the local worker.
//! The renderer never applies a second threshold to rounded display coordinates.
use super::*;
use egui::{Color32, RichText, Stroke};
use glam::DVec3;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

pub(super) const EXAMPLE_HASH: &str =
    "803cb8193f9b41e2900cb9bdd22bc9bfbb4af0d3060693fb0251d78ea5f6fb2f";
const TINTS: [Vec3; 4] = [
    Vec3::new(0.13, 0.83, 0.72),
    Vec3::new(1., 0.66, 0.18),
    Vec3::new(0.9, 0.52, 0.83),
    Vec3::new(0.54, 0.78, 1.),
];

fn ink(slot: usize, dark: bool) -> Color32 {
    let [r, g, b] = if dark {
        [
            [87, 217, 197],
            [255, 187, 91],
            [244, 160, 208],
            [140, 206, 255],
        ]
    } else {
        [[0, 109, 97], [148, 80, 0], [145, 51, 115], [21, 95, 153]]
    }[slot % 4];
    Color32::from_rgb(r, g, b)
}
fn label(record: &J, i: usize) -> &str {
    record["atoms"][i][0].as_str().unwrap_or("?")
}
fn short(record: &J, i: usize) -> &str {
    label(record, i).rsplit(" · ").next().unwrap_or("?")
}
fn pos(frame: &J, id: usize) -> DVec3 {
    DVec3::from_array(std::array::from_fn(|i| num(&frame[id][i])))
}

#[derive(Default)]
struct Track {
    id: usize,
    hits: Vec<usize>,
}
impl Track {
    fn active(&self, f: usize) -> bool {
        self.hits.binary_search(&f).is_ok()
    }
}

pub(super) struct Pair {
    donor: usize,
    acceptor: usize,
    tracks: Vec<Track>,
}
impl Pair {
    fn name(&self, r: &J) -> String {
        format!("{}  →  {}", label(r, self.donor), label(r, self.acceptor))
    }
    fn occupied(&self, index: usize) -> bool {
        self.tracks.iter().any(|t| t.active(index))
    }
    fn occupancy(&self, n: usize) -> usize {
        (0..n).filter(|&f| self.occupied(f)).count()
    }
    fn transitions(&self, n: usize) -> Vec<usize> {
        (1..n)
            .filter(|&f| self.tracks.iter().any(|t| t.active(f) != t.active(f - 1)))
            .collect()
    }
    fn metrics(&self, frame: &J, h: usize) -> (f64, f64, Option<f64>) {
        let hydrogen = pos(frame, h);
        let u = pos(frame, self.donor) - hydrogen;
        let v = pos(frame, self.acceptor) - hydrogen;
        let angle = u
            .try_normalize()
            .zip(v.try_normalize())
            .map(|(a, b)| a.dot(b).clamp(-1., 1.).acos().to_degrees());
        (u.length(), v.length(), angle)
    }
    fn checkpoints(&self, r: &J, demo: bool) -> Vec<(usize, String)> {
        // Bracket every transition. Keep a single button for a one-frame state.
        let n = list(&r["frames"]).len();
        let mut points = BTreeSet::new();
        let mut start = 0;
        for end in self.transitions(n).into_iter().chain([n]) {
            if start > 0 {
                points.insert(start);
            }
            if end < n {
                points.insert(end - 1);
            }
            if start > 0 && end < n && !self.occupied(start) && end - start > 2 {
                points.insert((start + end - 1) / 2);
            }
            start = end;
        }
        points
            .into_iter()
            .map(|f| {
                let mut names = Vec::new();
                for t in &self.tracks {
                    if t.active(f) {
                        names.push(short(r, t.id));
                    }
                }
                let state = if names.is_empty() {
                    if f > 0 && self.occupied(f - 1) {
                        "Gap begins"
                    } else if f + 1 < n && self.occupied(f + 1) {
                        if demo {
                            "Near cutoff"
                        } else {
                            "Gap ends"
                        }
                    } else if demo {
                        "Mid-turn"
                    } else {
                        "Mid-gap"
                    }
                    .to_owned()
                } else {
                    let joined = names.join(" + ");
                    let enters =
                        f > 0 && self.tracks.iter().any(|t| t.active(f) && !t.active(f - 1));
                    let leaves =
                        f + 1 < n && self.tracks.iter().any(|t| t.active(f) && !t.active(f + 1));
                    match (enters, leaves) {
                        (true, false) => format!("First {joined}"),
                        (false, true) => format!("Last {joined}"),
                        _ => joined,
                    }
                };
                (f, format!("{}  {state}", f + 1))
            })
            .collect()
    }
    fn csv(&self, doc: &J) -> String {
        let r = &doc["record"];
        let mut s=String::from("record_sha256,frame,time_ps,donor_id,hydrogen_id,acceptor_id,dh_A,ha_A,da_A,dha_deg,qualifies,pair_occupied\n");
        for (f, frame) in list(&r["frames"]).iter().enumerate() {
            let time = r["timePs"][f]
                .as_f64()
                .map(|t| t.to_string())
                .unwrap_or_default();
            let da = pos(frame, self.donor).distance(pos(frame, self.acceptor));
            for t in &self.tracks {
                let (dh, ha, angle) = self.metrics(frame, t.id);
                let deg = angle.map(|a| format!("{a:.6}")).unwrap_or_default();
                writeln!(
                    s,
                    "{},{},{},{},{},{},{:.6},{:.6},{:.6},{},{},{}",
                    doc["recordSHA256"].as_str().unwrap_or(""),
                    f + 1,
                    time,
                    self.donor + 1,
                    t.id + 1,
                    self.acceptor + 1,
                    dh,
                    ha,
                    da,
                    deg,
                    t.active(f) as u8,
                    self.occupied(f) as u8
                )
                .unwrap();
            }
        }
        s
    }
}

pub(super) struct Guide {
    pairs: Vec<Pair>,
    index: usize,
    pub active: bool,
    pub example: bool,
    labels: bool,
}
impl Guide {
    pub fn new(doc: &J) -> Self {
        let r = &doc["record"];
        let mut rows = BTreeMap::<(usize, usize), BTreeMap<usize, Vec<usize>>>::new();
        let n = list(&r["frames"]).len();
        if matches!(r["kind"].as_str(), Some("md" | "trajectory")) {
            for hit in list(&doc["analysis"]["hydrogen"]) {
                let Some([d, h, a]) =
                    serde_json::from_value::<[usize; 3]>(hit["atoms"].clone()).ok()
                else {
                    continue;
                };
                let hits: Vec<_> = list(&hit["activeFrames"])
                    .iter()
                    .filter_map(|f| f.as_u64().map(|v| v as usize))
                    .collect();
                if hits.is_empty()
                    || hits.iter().any(|&f| f >= n)
                    || [d, h, a].iter().any(|&i| i >= list(&r["atoms"]).len())
                {
                    continue;
                }
                rows.entry((d, a)).or_default().insert(h, hits);
            }
        }
        // Zero-occupancy siblings matter when comparing a second run.
        let mut attached = BTreeMap::<usize, Vec<usize>>::new();
        let mut degree = vec![0usize; list(&r["atoms"]).len()];
        for edge in list(&r["bonds"]) {
            let (i, j) = (num(&edge[0]) as usize, num(&edge[1]) as usize);
            for (a, b) in [(i, j), (j, i)] {
                degree[b] += 1;
                if r["atoms"][b][1] == "H" {
                    attached.entry(a).or_default().push(b);
                }
            }
        }
        let mut pairs: Vec<_> = rows
            .into_iter()
            .map(|((donor, acceptor), mut tracks)| {
                for &h in attached.get(&donor).into_iter().flatten() {
                    if degree[h] == 1 {
                        tracks.entry(h).or_default();
                    }
                }
                Pair {
                    donor,
                    acceptor,
                    tracks: tracks
                        .into_iter()
                        .map(|(id, hits)| Track { id, hits })
                        .collect(),
                }
            })
            .collect();
        pairs.sort_by_key(|p| {
            std::cmp::Reverse((
                p.tracks.iter().filter(|t| !t.hits.is_empty()).count(),
                p.tracks
                    .iter()
                    .any(|t| !t.hits.is_empty() && t.hits.len() < n),
            ))
        });
        let example = doc["recordSHA256"] == EXAMPLE_HASH && !pairs.is_empty();
        Self {
            pairs,
            index: 0,
            active: example,
            example,
            labels: true,
        }
    }
    pub fn available(&self) -> bool {
        !self.pairs.is_empty()
    }
    fn current(&self) -> &Pair {
        &self.pairs[self.index]
    }
    pub fn select(&mut self, d: usize, a: usize) {
        if let Some(i) = self
            .pairs
            .iter()
            .position(|p| p.donor == d && p.acceptor == a)
        {
            self.index = i;
            self.active = true;
        }
    }
    pub fn changed_at(&self, n: usize) -> Option<usize> {
        self.current().transitions(n).first().map(|f| f - 1)
    }
    pub fn tint(&self, id: usize) -> Option<Vec3> {
        if !self.active {
            return None;
        }
        self.current()
            .tracks
            .iter()
            .position(|t| t.id == id)
            .map(|slot| TINTS[slot % 4])
    }
    pub fn draw(&self, model: &mut mesh::Mesh, x: &[Vec3], f: usize) {
        let pair = self.current();
        for t in &pair.tracks {
            if t.active(f) {
                model.dash(x[t.id], x[pair.acceptor]);
            }
        }
    }
    pub fn labels(
        &self,
        ui: &Ui,
        rect: egui::Rect,
        camera: &render::Camera,
        center: Vec3,
        extent: f32,
        x: &[Vec3],
        r: &J,
    ) {
        if !self.labels {
            return;
        }
        let painter = ui.painter_at(rect);
        let scale = camera.zoom * rect.width().min(rect.height()) / (2. * extent.max(0.01));
        let dark = ui.visuals().dark_mode;
        let mut occupied = Vec::new();
        let mut place = |i: usize, s: &str, color: Color32, sign: f32| {
            let v = camera.rot * (x[i] - center);
            let xy = rect.center() + camera.pan + egui::vec2(v.x, -v.y) * scale;
            if !rect.contains(xy) {
                return;
            }
            let galley = painter.layout_no_wrap(s.into(), egui::FontId::proportional(13.), color);
            let offset = scale * 0.23 + 16.;
            for shift in [
                egui::vec2(0., sign * offset),
                egui::vec2(0., -sign * offset),
                egui::vec2(galley.size().x * 0.5 + offset, 0.),
                egui::vec2(-galley.size().x * 0.5 - offset, 0.),
            ] {
                let area = egui::Rect::from_center_size(xy + shift, galley.size())
                    .expand2(egui::vec2(5., 2.));
                if rect.contains_rect(area)
                    && !occupied.iter().any(|b: &egui::Rect| b.intersects(area))
                {
                    occupied.push(area);
                    painter.rect_filled(area, 5., crate::appearance::colors(ui).inspector);
                    painter.galley(area.min + egui::vec2(5., 2.), galley, color);
                    break;
                }
            }
        };
        let p = self.current();
        for (slot, t) in p.tracks.iter().enumerate() {
            place(t.id, short(r, t.id), ink(slot, dark), -1.);
        }
        for (i, dy) in [(p.donor, 1.), (p.acceptor, -1.)] {
            let name = label(r, i);
            let water = name.starts_with("HOH ").then(|| {
                name.split(" · ")
                    .next()
                    .unwrap_or(name)
                    .replace("HOH", "Water")
            });
            place(
                i,
                water.as_deref().unwrap_or(name),
                ui.visuals().text_color(),
                dy,
            );
        }
    }
    pub fn panel(&mut self, ui: &mut Ui, doc: &J, frame: usize, status: &mut String) -> bool {
        let r = &doc["record"];
        let n = list(&r["frames"]).len();
        let old = self.index;
        ui.heading("Hydrogen bonds");
        egui::ComboBox::from_id_salt("motion_pair")
            .width(ui.available_width())
            .selected_text(self.current().name(r))
            .show_ui(ui, |ui| {
                for (i, p) in self.pairs.iter().enumerate() {
                    ui.selectable_value(&mut self.index, i, p.name(r));
                }
            });
        ui.checkbox(&mut self.labels, "Label atoms");
        let p = self.current();
        let current = &r["frames"][frame];
        let da = pos(current, p.donor).distance(pos(current, p.acceptor));
        let count = p.occupancy(n);
        ui.label(format!(
            "Pair present  {count}/{n} frames  ·  {:.1}%",
            100. * count as f64 / n as f64
        ));
        small(ui, &format!("Donor to acceptor  {da:.3} Å"));
        let dark = ui.visuals().dark_mode;
        for (i, t) in p.tracks.iter().enumerate() {
            let (dh, ha, angle) = p.metrics(current, t.id);
            let deg = angle.map(|v| format!("{v:.1}°")).unwrap_or("—".into());
            egui::Frame::new()
                .fill(crate::appearance::colors(ui).raised)
                .inner_margin(12)
                .corner_radius(10.)
                .show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    ui.horizontal_wrapped(|ui| {
                        let (key,_)=ui.allocate_exact_size(egui::vec2(10.,10.),egui::Sense::hover());
                        ui.painter().rect_filled(key,2,crate::chart::series_color(i,dark));
                        ui.colored_label(ink(i, dark), RichText::new(short(r, t.id)).strong());
                        ui.label(if t.active(frame) {
                            "Meets criteria"
                        } else {
                            "Outside criteria"
                        });
                    });
                    ui.label(format!("H ··· A   {ha:.3} Å       Angle   {deg}"));
                    small(
                        ui,
                        &format!("D–H  {dh:.3} Å    ·    {} of {n} frames", t.hits.len()),
                    );
                });
        }
        small(ui,"D–H 0.7–1.25 Å · H···A ≤2.5 Å · D···A 2–3.5 Å · angle at H ≥120°. Each frame counts once per pair.");
        small(
            ui,
            "Violet dashes show qualifying contacts for this pair. Use ← and → to step one frame.",
        );
        if self.example {
            small(
                ui,
                "Both hydrogens stay on their original oxygen as the water turns.",
            );
        }
        if ui.button("Export pair CSV").clicked() {
            *status = save("hydrogen-pair.csv", p.csv(doc).as_bytes());
        }
        old != self.index
    }
    pub fn timeline(&self, ui: &mut Ui, r: &J, frame: usize) -> Option<usize> {
        let p = self.current();
        let n = list(&r["frames"]).len();
        let changes = p.transitions(n);
        let dark = ui.visuals().dark_mode;
        let mut jump = None;
        let current = p
            .tracks
            .iter()
            .filter(|t| t.active(frame))
            .map(|t| short(r, t.id))
            .collect::<Vec<_>>();
        ui.horizontal_wrapped(|ui| {
            let state = if current.is_empty() {
                "No contact".into()
            } else {
                format!("{} contact", current.join(" + "))
            };
            ui.strong(state);
            ui.label(format!("Frame {} of {n}", frame + 1));
            if let Some(ps) = r["timePs"][frame].as_f64() {
                ui.label(format!("{ps:.3} ps"));
            }
        });
        let (rect, response) = ui.allocate_exact_size(
            egui::vec2(ui.available_width(), 22.),
            egui::Sense::click_and_drag(),
        );
        let paint = ui.painter();
        let strip = rect.shrink2(egui::vec2(1., 5.));
        paint.rect_filled(strip, 4., ui.visuals().extreme_bg_color);
        let width = strip.width() / n as f32;
        let h = strip.height() / p.tracks.len() as f32;
        for (j, t) in p.tracks.iter().enumerate() {
            for &i in &t.hits {
                let pt = egui::pos2(strip.left() + i as f32 * width, strip.top() + j as f32 * h);
                paint.rect_filled(
                    egui::Rect::from_min_size(pt, egui::vec2(width + 0.25, h)),
                    0.,
                    crate::chart::series_color(j, dark),
                );
            }
        }
        paint.vline(
            strip.left() + (frame as f32 + 0.5) * width,
            rect.y_range(),
            Stroke::new(2_f32, ui.visuals().text_color()),
        );
        if (response.clicked() || response.dragged()) && width > 0. {
            if let Some(x) = response.interact_pointer_pos() {
                jump = Some((((x.x - strip.left()) / width) as usize).min(n - 1));
            }
        }
        ui.horizontal_wrapped(|ui| {
            if changes.is_empty() {
                small(ui, "Contact state is constant across saved frames.");
            } else if changes.len() <= 3 {
                for (i, title) in p.checkpoints(r, self.example) {
                    if ui.selectable_label(i == frame, title).clicked() {
                        jump = Some(i);
                    }
                }
            } else {
                let prev = changes.iter().rev().find(|&&i| i < frame);
                let next = changes.iter().find(|&&i| i > frame);
                if ui
                    .add_enabled(prev.is_some(), egui::Button::new("Previous change"))
                    .clicked()
                {
                    jump = prev.copied();
                }
                if ui
                    .add_enabled(next.is_some(), egui::Button::new("Next change"))
                    .clicked()
                {
                    jump = next.copied();
                }
                small(ui, &format!("{} changes", changes.len()));
            }
        });
        jump
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> J {
        let mut doc: J = serde_json::from_str(SAVED_WATER).unwrap();
        // The 0.10.1 archive only stored totals. Supply independently known
        // frame sets here. The worker regression verifies actual reconstruction.
        for row in doc["analysis"]["hydrogen"].as_array_mut().unwrap() {
            let frames = match row["atoms"][1].as_u64().unwrap() {
                1 => 0..32,
                2 => 47..101,
                _ => 0..101,
            };
            row["activeFrames"] = json!(frames.collect::<Vec<_>>());
        }
        doc
    }

    #[test]
    fn recorded_switch_and_csv_share_frame_ids() {
        let d = water();
        let r = &d["record"];
        let mut g = Guide::new(&d);
        assert!(g.example && g.active);
        assert_eq!(g.changed_at(101), Some(31));
        let pair = g.current();
        assert_eq!((pair.donor, pair.acceptor), (0, 3));
        assert_eq!(pair.occupancy(101), 86);
        assert_eq!(pair.transitions(101), vec![32, 47]);
        assert_eq!(
            pair.checkpoints(r, true)
                .into_iter()
                .map(|a| a.0)
                .collect::<Vec<_>>(),
            vec![31, 32, 39, 46, 47]
        );
        for (f, h, distance, present) in [
            (31, 1, 2.475, true),
            (32, 1, 2.556, false),
            (46, 2, 2.503, false),
            (47, 2, 2.450, true),
        ] {
            let frame = &r["frames"][f];
            assert!((pair.metrics(frame, h).1 - distance).abs() < 0.0006);
            let x: Vec<_> = list(frame).iter().map(vec3).collect();
            let mut model = mesh::Mesh::default();
            g.draw(&mut model, &x, f);
            assert_eq!(!model.idx.is_empty(), present);
        }
        let csv = pair.csv(&d);
        assert_eq!(csv.lines().count(), 203);
        let row = csv.lines().nth(2 * 47 + 2).unwrap();
        assert!(row.contains(",48,0.235,1,3,4,") && row.ends_with(",1,1"));
        g.select(3, 6);
        assert!(g.current().transitions(101).is_empty());
        assert_eq!(g.current().occupancy(101), 101);
        assert_eq!(g.current().tracks[1].hits.len(), 0);
    }

    #[test]
    fn donor_order_and_simultaneous_hits_do_not_double_count() {
        let mut d = json!({"record":{"kind":"trajectory","atoms":[["O","O","A"],["H2","H","B"],
             ["H1","H","B"],["D","N","B"]],"bonds":[[1,3],[3,2]],"frames":[[],[],[],[],[]]},
             "analysis":{"hydrogen":[{"atoms":[3,2,0],"activeFrames":[0,1,2]},
                                    {"atoms":[3,1,0],"activeFrames":[2,4]}]}});
        let g = Guide::new(&d);
        assert!(!g.example && !g.active);
        let p = g.current();
        assert_eq!(p.occupancy(5), 4);
        assert_eq!(p.transitions(5), vec![2, 3, 4]);
        assert_eq!(p.tracks[0].id, 1);
        for kind in ["poses", "mode"] {
            d["record"]["kind"] = json!(kind);
            assert!(!Guide::new(&d).available());
        }
        d["record"]["kind"] = json!("trajectory");
        d["analysis"]["hydrogen"] = json!([]);
        assert!(!Guide::new(&d).available());
    }
}
