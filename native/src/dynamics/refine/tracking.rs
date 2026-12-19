//! Atom identities stay fixed when the nearest contact changes. No fitting or rescoring.
use super::*;
use complex::{atom_name, key, Hit};

type Pair = (usize, usize);

#[derive(Default)]
pub(super) struct Tracker {
    pub locked: Option<Pair>,
    result: Option<usize>,
    distances: Vec<f32>,
    switches: usize,
    manual: Vec<(f32, f32)>,
    last: Option<Vec3>,
}

fn pairs(atoms: &[J], n: usize, residue: &str) -> Vec<Pair> {
    let mut out = Vec::new();
    for (i, a) in atoms[..n].iter().enumerate() {
        if key(a) != residue || a["element"] == "H" {
            continue;
        }
        for (j, b) in atoms.iter().enumerate().skip(n) {
            if b["element"] != "H" {
                out.push((i, j));
            }
            if out.len() > 50000 {
                return vec![];
            }
        }
    }
    out
}
fn dist(x: &[Vec3], p: Pair) -> f32 {
    x[p.0].distance(x[p.1])
}
fn nearest(x: &[Vec3], ids: &[Pair]) -> Option<Pair> {
    ids.iter()
        .copied()
        .filter(|p| dist(x, *p) <= 4.)
        .min_by(|a, b| dist(x, *a).total_cmp(&dist(x, *b)))
}
fn summary(series: &[f32]) -> (f32, f32, f32, f32) {
    let mean = series.iter().sum::<f32>() / series.len() as f32;
    let sd = (series.iter().map(|v| (v - mean).powi(2)).sum::<f32>() / series.len() as f32).sqrt();
    (
        mean,
        sd,
        series.iter().copied().fold(f32::INFINITY, f32::min),
        series.iter().copied().fold(f32::NEG_INFINITY, f32::max),
    )
}
fn spark(ui: &mut Ui, values: &[f32], cursor: usize) {
    if values.len() > 1 {
        trace(ui, &json!(values), 1., cursor.min(values.len() - 1),"Distance · Å")
    }
}
fn histogram(ui: &mut Ui, data: &J) {
    let bins = list(&data["counts"]);
    if bins.len() != 10 {
        return;
    }
    let (rect, _) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 38.), egui::Sense::hover());
    let peak = bins.iter().map(|v| num(v) as f32).fold(1., f32::max);
    let w = rect.width() / 10.;
    for (i, v) in bins.iter().enumerate() {
        let left = rect.left() + i as f32 * w;
        let top = rect.bottom() - rect.height() * num(v) as f32 / peak;
        let bar = egui::Rect::from_min_max(
            egui::pos2(left, top),
            egui::pos2(left + (w - 2.).max(0.), rect.bottom()),
        );
        ui.painter()
            .rect_filled(bar, 2., crate::chart::ink(ui).primary);
        ui.interact(bar, ui.id().with(("energy", i)), egui::Sense::hover())
            .on_hover_text(format!(
                "{:.2} to {:.2} kJ/mol · {} samples",
                num(&data["edges"][i]),
                num(&data["edges"][i + 1]),
                v
            ));
    }
}

impl Workspace {
    pub(super) fn view_pair(&self) -> J {
        let atoms = list(&self.doc["topology"]["atoms"]);
        match self.tracking.locked {
            Some((i, j)) if i < atoms.len() && j < atoms.len() => {
                json!([atoms[i]["id"], atoms[j]["id"]])
            }
            _ => J::Null,
        }
    }
    pub(super) fn restore_view_pair(&mut self) {
        let pair = self.pending_pair.take();
        if list(&pair).len() != 2 {
            return;
        }
        let a = list(&self.doc["topology"]["atoms"]);
        let n = split(&self.doc);
        let locate = |id: &J| {
            a.iter()
                .position(|atom| atom["id"] == *id && atom["element"] != "H")
        };
        if let (Some(i), Some(j)) = (locate(&pair[0]), locate(&pair[1])) {
            if i < n && j >= n {
                self.model.pin = Some(key(&a[i]).to_string());
                self.tracking.locked = Some((i, j));
            }
        }
    }

    pub(super) fn track_residue(
        &mut self,
        ui: &mut Ui,
        k: &str,
        orig: &[Vec3],
        x: &[Vec3],
        start: Option<&Hit>,
        now: Option<&Hit>,
    ) {
        let a = list(&self.doc["topology"]["atoms"]);
        let ids = pairs(a, split(&self.doc), k);
        if ids.is_empty() {
            return;
        }
        let fallback = start.or(now).map(|h| (h.i, h.j)).unwrap_or(ids[0]);
        let mut pair = self.tracking.locked.unwrap_or(fallback);
        let name = |(i, j): Pair| format!("{} ↔ {}", atom_name(&a[i]), atom_name(&a[j]));
        ui.separator();
        ui.strong(format!(
            "{} {} · fixed pair",
            a[pair.0]["residue"].as_str().unwrap_or(""),
            k
        ));
        let mut available = ids
            .iter()
            .copied()
            .filter(|&p| p == pair || dist(orig, p) <= 4. || dist(x, p) <= 4.)
            .collect::<Vec<_>>();
        available.sort_by(|p, q| dist(x, *p).total_cmp(&dist(x, *q)));
        ui.collapsing(
            format!("{} atom pairs · choose a pair", available.len()),
            |ui| {
                small(ui, "Within 4 Å initially or now, plus the tracked pair.");
                egui::ScrollArea::vertical()
                    .id_salt(("pairs", k))
                    .max_height(155.)
                    .show(ui, |ui| {
                        for &p in available.iter().take(120) {
                            if ui
                                .selectable_label(
                                    p == pair,
                                    format!(
                                        "{}    {:.2} → {:.2} Å",
                                        name(p),
                                        dist(orig, p),
                                        dist(x, p)
                                    ),
                                )
                                .clicked()
                            {
                                pair = p;
                            }
                        }
                        if available.len() > 120 {
                            small(ui, "Showing the closest 120 pairs.")
                        }
                    });
            },
        );
        if self.tracking.locked != Some(pair) {
            self.tracking = Tracker {
                locked: Some(pair),
                ..Default::default()
            };
            self.dirty = true;
        }
        ui.label(format!(
            "{}    {:.2} → {:.2} Å",
            name(pair),
            dist(orig, pair),
            dist(x, pair)
        ));
        match now.map(|h| (h.i, h.j)) {
            Some(p) if p != pair => small(
                ui,
                &format!(
                    "Nearest now · {} · {:.2} Å. Gold tracks your pair.",
                    name(p),
                    dist(x, p)
                ),
            ),
            Some(_) => small(ui, "Tracked pair is currently nearest."),
            None => small(
                ui,
                "Residue outside 4 Å. The gold line still measures this pair.",
            ),
        }
        let md = self.result()["method"] == "LangevinMiddle";
        if self.tracking.result != Some(self.index) {
            let rows = list(&self.result()["samples"]);
            let mut series = Vec::new();
            let mut last = None;
            let mut switches = 0;
            for row in rows {
                if let Ok(frame) = timeline::decode(row, x.len()) {
                    let close = nearest(&frame, &ids);
                    if close.is_some() && last.is_some() && close != last {
                        switches += 1;
                    }
                    last = close;
                    series.push(dist(&frame, pair));
                }
            }
            self.tracking.result = Some(self.index);
            self.tracking.distances = series;
            self.tracking.switches = switches;
            self.tracking.manual.clear();
            self.tracking.last = None;
        }
        if self.changed() && !self.busy() {
            let base = self.points();
            let parent = dist(&base, pair);
            let t = &mut self.tracking;
            let delta = x[pair.1] - x[pair.0];
            if t.last != Some(delta) {
                if t.manual.is_empty() {
                    t.manual.push((0., parent));
                }
                if t.manual.len() >= 240 {
                    t.manual.remove(0);
                }
                t.manual
                    .push((base[pair.1].distance(x[pair.1]), dist(x, pair)));
                t.last = Some(delta);
            }
            let samples = &self.tracking.manual;
            let max = samples.iter().map(|s| s.0).fold(0.001, f32::max);
            let lo = samples.iter().map(|s| s.1).fold(f32::INFINITY, f32::min);
            let hi = samples.iter().map(|s| s.1).fold(0., f32::max);
            small(
                ui,
                &format!("Distance {lo:.2}–{hi:.2} Å vs atom shift 0–{max:.2} Å"),
            );
            let (bounds, _) =
                ui.allocate_exact_size(egui::vec2(ui.available_width(), 52.), egui::Sense::hover());
            let rect = bounds.shrink(6.);
            let plot = |p: (f32, f32)| {
                egui::pos2(
                    rect.left() + p.0 / max * rect.width(),
                    rect.bottom() - (p.1 - lo) / (hi - lo).max(0.001) * rect.height(),
                )
            };
            let paint = ui.painter();
            paint.hline(rect.x_range(),rect.bottom(),(1.,crate::appearance::colors(ui).rule));
            for w in samples.windows(2) {
                paint.line_segment(
                    [plot(w[0]), plot(w[1])],
                    (1.8, crate::chart::ink(ui).primary),
                );
            }
            if let Some(point) = samples.last() {
                paint.circle_filled(plot(*point), 3., ui.visuals().text_color());
            }
        } else if !self.busy() {
            self.tracking.manual.clear();
            self.tracking.last = None;
            let t = &self.tracking;
            let s = &t.distances;
            if s.len() > 1 {
                let count = s.iter().filter(|&&d| d <= 4.).count();
                let (_, _, lo, hi) = summary(s);
                small(
                    ui,
                    &format!(
                        "Distance {:.2}–{:.2} Å · {} samples",
                        lo,
                        hi,
                        if md { "MD" } else { "optimizer" }
                    ),
                );
                spark(ui, s, self.player.cursor);
                small(
                    ui,
                    &format!(
                        "Fixed pair ≤4 Å   {count}/{} · nearest switches {}",
                        s.len(),
                        t.switches
                    ),
                );
            }
            if md {
                let r = self.result();
                let total = list(&r["samples"]).len();
                let contacts = list(&r["occupancy"]["contacts"])
                    .iter()
                    .find(|c| c["residue"] == k);
                let hits = contacts.map(|c| num(&c["count"]) as usize).unwrap_or(0);
                small(
                    ui,
                    &format!("Any heavy pair in residue ≤4 Å   {hits}/{total}"),
                );
                let terms = list(&r["statistics"]["pairSeries"][k]);
                if !terms.is_empty() {
                    ui.collapsing("Residue energies · kJ/mol", |ui| {
                        small(
                            ui,
                            "Direct residue–ligand terms · mean ± SD across all samples.",
                        );
                        for (i, label) in ["Coulomb", "LJ"].iter().enumerate() {
                            let v = terms.iter().map(|p| num(&p[i]) as f32).collect::<Vec<_>>();
                            let (mean, sd, _, _) = summary(&v);
                            ui.label(format!("{label}   {mean:.2} ± {sd:.2}"));
                            trace(ui,&json!(v),1.,self.player.cursor,&format!("{label} · kJ/mol"));
                        }
                        small(
                            ui,
                            "Vacuum pair terms only. No solvent, entropy or binding estimate.",
                        );
                    });
                }
            }
        }
    }

    pub(super) fn trajectory_report(&self, ui: &mut Ui) {
        if self.busy() || self.changed() {
            return;
        }
        let r = self.result();
        let stats = &r["statistics"];
        if r["method"] != "LangevinMiddle" || !stats.is_object() {
            return;
        }
        let atoms = list(&self.doc["topology"]["atoms"]);
        let n = split(&self.doc);
        ui.separator();
        ui.strong("Trajectory · sampled frames");
        let potential = &stats["potential"];
        small(
            ui,
            &format!(
                "Potential · {:.2} ± {:.2} kJ/mol (mean ± SD)",
                num(&potential["mean"]),
                num(&potential["sd"])
            ),
        );
        histogram(ui, potential);
        small(
            ui,
            &format!(
                "Minimum {:.2} · maximum {:.2} kJ/mol",
                num(&potential["low"]),
                num(&potential["high"])
            ),
        );
        let rmsd = list(&stats["ligandRMSD"]);
        small(
            ui,
            &format!(
                "Ligand RMSD from MD start · {:.3} Å",
                rmsd.get(self.player.cursor).map(num).unwrap_or_default()
            ),
        );
        trace(ui, &stats["ligandRMSD"], 1., self.player.cursor,"Ligand RMSD · Å");
        small(ui,"Fixed frame · no fitting. Equal weight per stored sample. These short runs cannot establish equilibrium.");
        if stats["limited"] == true {
            small(ui, "Per-frame energy series exceed the analysis limit.");
        }
        ui.collapsing("Atomic RMSF · Å", |ui| {
            small(
                ui,
                "Fluctuation about each atom’s time-average position. Includes overall motion.",
            );
            egui::ScrollArea::vertical()
                .id_salt("rmsf")
                .max_height(160.)
                .show(ui, |ui| {
                    for i in (n..atoms.len()).chain(0..n) {
                        if i < n && Some(key(&atoms[i])) != self.model.pin.as_deref() {
                            continue;
                        }
                        if !self.hydrogens && atoms[i]["element"] == "H" {
                            continue;
                        }
                        small(
                            ui,
                            &format!(
                                "{}    {:.3}",
                                atoms[i]["id"].as_str().unwrap_or(""),
                                num(&stats["atomicRMSF"][i])
                            ),
                        );
                    }
                });
        });
        ui.collapsing("Compare runs from this starting frame",|ui|{
            small(ui,"Same release, flexibility and length. Change the seed at the released parent to make a replicate.");
            for (idx,row) in self.history.iter().enumerate(){
                if row["method"]!="LangevinMiddle" || row["command"]["base"]!=r["command"]["base"] ||
                    row["steps"]!=r["steps"] || row["command"]["mode"]!=r["command"]["mode"] ||
                    row["command"]["mobile"]!=r["command"]["mobile"] || !row["statistics"].is_object(){continue;}
                ui.label(format!("Result {} · {} K · seed {}",idx+1,row["temperature"],row["seed"]));
                let p=&row["statistics"]["potential"];
                let v=list(&row["statistics"]["ligandRMSD"]).iter().map(|v|num(v) as f32).collect::<Vec<_>>();
                if !v.is_empty(){small(ui,&format!("Potential {:.2} ± {:.2} kJ/mol · mean RMSD {:.3} Å",num(&p["mean"]),num(&p["sd"]),summary(&v).0));}
                if let Some(k)=&self.model.pin{
                    let c=list(&row["occupancy"]["contacts"]).iter().find(|e|e["residue"]==*k);
                    small(ui,&format!("{k} contact   {} / {}",c.map(|e|num(&e["count"]) as usize).unwrap_or(0),list(&row["samples"]).len()));
                    let terms=list(&row["statistics"]["pairSeries"][k]);
                    if !terms.is_empty(){
                        let mean=|i:usize| terms.iter().map(|v|num(&v[i])).sum::<f64>()/terms.len() as f64;
                        small(ui,&format!("Mean Coulomb {:.2} · LJ {:.2} kJ/mol",mean(0),mean(1)));
                    }
                }
            }
        });
    }
}

#[test]
fn switch_does_not_replace_the_locked_pair() {
    let initial = [Vec3::ZERO, Vec3::X * 5., Vec3::X * 2.];
    let displaced = [initial[0], initial[1], Vec3::X * 3.];
    let pairs = [(0, 2), (1, 2)];
    let fixed = nearest(&initial, &pairs).unwrap();
    assert_eq!(nearest(&displaced, &pairs), Some((1, 2)));
    assert_eq!(dist(&displaced, fixed), 3.);
    assert_eq!(
        nearest(&[initial[0], initial[1], Vec3::X * 10.], &pairs),
        None
    );
}

#[test]
fn restores_by_atom_identity_and_rejects_swapped_sides() {
    let mut w = Workspace::default();
    w.doc = json!({"topology":{"split":2,"atoms":[
        {"id":"A:318:H","element":"H"},{"id":"A:318:N","element":"N"},
        {"id":"Lig:1:N35","element":"N"}]}});
    w.pending_pair = json!(["A:318:N", "Lig:1:N35"]);
    w.restore_view_pair();
    assert_eq!(w.tracking.locked, Some((1, 2)));
    assert_eq!(w.view_pair(), json!(["A:318:N", "Lig:1:N35"]));
    for ids in [
        ["Lig:1:N35", "A:318:N"],
        ["A:318:H", "Lig:1:N35"],
        ["A:318:N", "Lig:1:N99"],
    ] {
        w.tracking = Tracker::default();
        w.pending_pair = json!(ids);
        w.restore_view_pair();
        assert_eq!(w.tracking.locked, None);
    }
}
