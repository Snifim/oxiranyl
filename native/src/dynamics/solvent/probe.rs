//! One checked analysis tied to a residue, explicit atoms and a saved baseline.
use super::*;

#[derive(Default)]
pub(super) struct Tools {
    pub tab: usize,
    pub lane: usize,
    pub sample: usize,
    pub path: Vec<usize>,
    pub find: String,
    pub filter: String,
    pub class: usize,
    pub hydrogen: Option<usize>,
    pub show_h: bool,
    pub vectors: usize,
    pub picking: bool,
}

pub(super) fn ids(v: &J) -> Vec<usize> {
    list(v).iter().map(count).collect()
}
pub(super) fn atom(d: &J, i: usize) -> &str {
    raw(&d["atoms"][i][1])
}
pub(super) fn neighbors(d: &J, path: &[usize]) -> Vec<usize> {
    let Some(&i) = path.last() else {
        return (0..list(&d["atoms"]).len()).collect();
    };
    list(&d["bonds"])
        .iter()
        .filter_map(|b| {
            let (a, b) = (count(&b[0]), count(&b[1]));
            if a == i {
                Some(b)
            } else if b == i {
                Some(a)
            } else {
                None
            }
        })
        .filter(|j| !path.contains(j))
        .collect()
}
pub(super) fn same(d: &J, key: &str, triple: &str) -> bool {
    let q = &d["probe"];
    q.is_object()
        && q["residue"] == key
        && q["triple"] == triple
        && q["sample"] == d["motion"]["sample"]
}
fn value(v: &J, unit: &str) -> String {
    match v.as_f64() {
        None => "—".into(),
        Some(x) if unit == "°" => format!("{x:.1}°"),
        Some(x) => format!("{x:.3}{unit}"),
    }
}
pub(super) fn change(x: &J) -> String {
    x.as_f64()
        .map_or_else(|| "—".into(), |v| format!("{v:+.1}°"))
}
fn track_name(d: &J, q: &J) -> String {
    ids(&q["ids"])
        .into_iter()
        .map(|i| atom(d, i))
        .collect::<Vec<_>>()
        .join("  –  ")
}
fn first_key(d: &J) -> String {
    list(&d["atoms"])
        .first()
        .and_then(|a| raw(&a[1]).rsplit_once(':'))
        .map_or("", |v| v.0)
        .into()
}
fn editor(ui: &mut Ui, d: &J, t: &mut Tools) -> Option<Vec<usize>> {
    let q = &d["probe"];
    let mut apply = None;
    ui.horizontal_wrapped(|ui| {
        for preset in list(&q["presets"]) {
            let path = ids(&preset["ids"]);
            if ui
                .selectable_label(path == t.path, raw(&preset["label"]))
                .clicked()
            {
                apply = Some(path);
            }
        }
        if ui.button("Clear selection").clicked() {
            t.path.clear();
            t.find.clear();
        }
        if ui
            .add_enabled(!t.path.is_empty(), egui::Button::new("Undo atom"))
            .clicked()
        {
            t.path.pop();
        }
        if ui
            .add_enabled(
                t.path.len() == 4 && t.path != ids(&q["ids"]),
                egui::Button::new("Plot angle"),
            )
            .clicked()
        {
            apply = Some(t.path.clone());
        }
    });
    ui.horizontal_wrapped(|ui| {
        for k in 0..4 {
            if k > t.path.len() {
                break;
            }
            let current = t.path.get(k).copied();
            let title =
                current.map_or_else(|| format!("Atom {}…", k + 1), |i| atom(d, i).to_string());
            egui::ComboBox::from_id_salt(("bond-path", k))
                .width(143.)
                .selected_text(title)
                .show_ui(ui, |ui| {
                    ui.set_min_width(220.);
                    if k == 0 {
                        ui.add(
                            egui::TextEdit::singleline(&mut t.find)
                                .hint_text("Search atom or residue"),
                        );
                    }
                    let filter = if k == 0 {
                        t.find.to_uppercase()
                    } else {
                        String::new()
                    };
                    let mut shown = 0;
                    for i in neighbors(d, &t.path[..k]) {
                        let label = format!("{}   {}", atom(d, i), raw(&d["atoms"][i][2]));
                        if !label.to_uppercase().contains(&filter) {
                            continue;
                        }
                        if ui.selectable_label(current == Some(i), label).clicked() {
                            t.path.truncate(k);
                            t.path.push(i);
                        }
                        shown += 1;
                    }
                    if shown == 0 {
                        muted(ui, "No matches. Change the preceding atom or search.");
                    }
                });
        }
    });
    muted(ui,"Pick four consecutive bonded atoms, then Plot angle. The middle bond is the rotation axis.");
    apply
}

const CLASSES: [(&str, &str); 5] = [
    ("pair", "Selected D–H–A"),
    ("8", "Any H geometry"),
    ("1", "Contact"),
    ("2", "Polar"),
    ("4", "Packing"),
];
fn present(row: &J, class: usize, j: usize) -> bool {
    if class == 0 {
        list(&row["hits"]).iter().any(|v| count(v) == j)
    } else {
        count(&row["mask"][j]) & [0, 8, 1, 2, 4][class] != 0
    }
}
pub(super) fn flagged(row: &J, reference: Option<usize>, s: usize) -> bool {
    let r = reference.unwrap_or(0);
    list(&row["image"])
        .iter()
        .any(|v| count(v) == s || reference == Some(count(v)))
        || list(&row["jumps"])
            .iter()
            .any(|v| count(v) > r.min(s) && count(v) <= r.max(s))
}
fn transitions(ui: &mut Ui, d: &J, t: &mut Tools, legs: [usize; 2]) -> Option<usize> {
    let mut pin = None;
    let q = &d["probe"];
    ui.horizontal_wrapped(|ui| {
        for (i, (_, label)) in CLASSES.iter().enumerate() {
            if i != 0 || !list(&q["trio"]).is_empty() {
                ui.selectable_value(&mut t.class, i, *label);
            }
        }
    });
    let k = CLASSES[t.class].0;
    ui.horizontal_wrapped(|ui| {
        for (i, id) in legs.iter().enumerate() {
            let n = list(&q["rows"][*id]["events"][k]).len();
            ui.selectable_value(
                &mut t.lane,
                i,
                format!(
                    "{}   {}   ·   {n} changes",
                    ["A", "B"][i],
                    label(&d["runs"][*id])
                ),
            );
        }
    });
    let id = legs[t.lane];
    let row = &q["rows"][id];
    let events = ids(&row["events"][k]);
    if events.is_empty() {
        muted(
            ui,
            if present(row, t.class, 0) {
                "Present in every saved sample."
            } else {
                "Absent in every saved sample."
            },
        );
    } else {
        muted(ui,"Select a transition to pin its preceding sample and compare both runs at the same times.");
        egui::ScrollArea::vertical()
            .id_salt(("changes", id, k))
            .max_height(98.)
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for j in events {
                        let kind = if present(row, t.class, j) {
                            "Gain"
                        } else {
                            "Loss"
                        };
                        if ui
                            .selectable_label(
                                t.sample == j && q["sample"] == j - 1,
                                format!("{kind}   {j} → {}", j + 1),
                            )
                            .clicked()
                        {
                            t.sample = j;
                            pin = Some(j - 1);
                        }
                    }
                });
            });
    }
    pin
}

fn comparison(ui: &mut Ui, d: &J, t: &Tools, legs: [usize; 2]) {
    let q = &d["probe"];
    let reference = q["sample"].as_u64().map(|v| v as usize);
    let s = t.sample;
    let mut rows = Vec::new();
    for (slot, id) in legs.into_iter().enumerate() {
        let row = &q["rows"][id];
        let g = &d["runs"][id]["geometry"][raw(&q["triple"])];
        let leg = ["A", "B"][slot];
        if flagged(row, reference, s) {
            ui.colored_label(crate::chart::ink(ui).threshold,format!("{leg} · Check periodic images. Cross-image motion and vectors are unavailable."));
        }
        match t.tab {
            0 => {
                for j in [reference, Some(s)].into_iter().flatten() {
                    rows.push(vec![
                        format!("{leg}   Sample {}", j + 1),
                        if present(row, t.class, j) {
                            "Present".into()
                        } else {
                            "Absent".into()
                        },
                        value(&g["da"][j], ""),
                        value(&g["ha"][j], ""),
                        value(&g["angle"][j], "°"),
                        value(&row["torsion"][j], "°"),
                    ]);
                }
            }
            1 => rows.push(vec![
                format!("{leg}   {}", label(&d["runs"][id])),
                value(&row["torsionReference"], "°"),
                value(&row["torsion"][s], "°"),
                change(&row["torsionDelta"][s]),
                value(&row["chi1"][s], "°"),
                change(&row["chi1Delta"][s]),
            ]),
            _ => rows.push(vec![
                format!("{leg}   {}", label(&d["runs"][id])),
                value(&row["backbone"][s], ""),
                value(&row["side"][s], ""),
                value(&row["sideLocal"][s], ""),
                value(&row["polarLocal"][s], ""),
                change(&row["chi1Delta"][s]),
            ]),
        }
    }
    let headings = match t.tab {
        0 => [
            "Sample",
            "Event class",
            "D–A · Å",
            "H–A · Å",
            "D–H–A",
            "Torsion",
        ],
        1 => ["Run", "Reference", "Torsion", "Δ torsion", "χ1", "Δ χ1"],
        _ => [
            "Run",
            "Backbone · Å",
            "Side · Å",
            "Local side · Å",
            "Local H · Å",
            "Δ χ1",
        ],
    };
    crate::table::show(ui, "atom-analysis", &headings, &rows, None);
    if t.tab == 0 {
        muted(ui,"Geometry columns follow the named D–H–A only. The event class may include other pairs. A dash means unavailable.");
        if reference.is_none() {
            muted(
                ui,
                "Choose a transition or pin a sample for the before and after readings.",
            );
        }
    } else if t.tab == 1 {
        muted(ui,"Signed degrees. Changes use the shortest turn from the reference. Traces break at ±180°. A dash means no unique measurement.");
    } else {
        muted(ui,"Backbone and side-chain heavy atoms use the protein Cα alignment. Local RMSD removes motion of the residue’s N–CA–C frame. Local H covers its explicit polar hydrogens. These measures are not additive.");
    }
    let atoms = if t.tab == 1 {
        ids(&q["ids"])
    } else {
        ids(&q["trio"])
    };
    if !atoms.is_empty() {
        ui.horizontal_wrapped(|ui| {
            ui.strong("Atom shifts");
            for i in atoms {
                let [a, b] = legs.map(|id| {
                    let row = &q["rows"][id];
                    if flagged(row, reference, s) {
                        "—".to_owned()
                    } else {
                        value(&row["shifts"][i.to_string()][s], "")
                    }
                });
                ui.monospace(format!("{}   {a} / {b} Å", tag(d, i)));
            }
        });
        muted(
            ui,
            "A / B   ·   Distances from the reference in the protein frame.",
        );
    }
}
fn plots(ui: &mut Ui, d: &J, t: &mut Tools, legs: [usize; 2]) {
    let q = &d["probe"];
    let times = samples(&d["runs"][legs[0]]["traces"]["ps"]);
    let geometry = t.tab == 0 && !list(&q["trio"]).is_empty();
    let charts = if geometry {
        [("D–A · Å", "da"), ("H–A · Å", "ha"), ("D–H–A · °", "angle")]
    } else if t.tab == 2 {
        [
            ("Backbone · Å", "backbone"),
            ("Local side · Å", "sideLocal"),
            ("Local polar H · Å", "polarLocal"),
        ]
    } else {
        [
            ("Torsion · °", "torsion"),
            ("Δ torsion · °", "torsionDelta"),
            ("χ1 · °", "chi1"),
        ]
    };
    let columns = if ui.available_width() < 635. { 1 } else { 3 };
    for group in charts.chunks(columns) {
        ui.columns(group.len(), |cols| {
            for (col, (title, key)) in cols.iter_mut().zip(group) {
                col.strong(*title);
                let [a, b] = legs.map(|i| {
                    samples(if geometry {
                        &d["runs"][i]["geometry"][raw(&q["triple"])][*key]
                    } else {
                        &q["rows"][i][*key]
                    })
                });
                if a.len() != times.len() || b.len() != times.len() {
                    muted(col, "Complete traces unavailable");
                    continue;
                }
                let mut plot = crate::chart::Trace::new(title, &a);
                plot.b = Some(&b);
                plot.times = Some(&times);
                plot.height = 115.;
                plot.focus = Some(t.sample);
                plot.wrapped_degrees = !geometry && t.tab != 2;
                plot.interactive = true;
                if let Some(i) = plot.show(col) {
                    t.sample = i;
                    col.ctx().request_repaint();
                }
            }
        });
    }
    muted(
        ui,
        "A solid   ·   B dashed   ·   Click a trace to select a saved sample.",
    );
}

impl Study {
    pub(super) fn request_probe(&mut self, path: Vec<usize>, sample: Option<usize>) {
        self.playback.play = false;
        self.explore.sync(&self.result, &self.selected);
        self.send(
            json!({"op":"probe","key":self.result["key"],"viewRevision":self.result["viewRevision"],
            "residue":self.selected,"triple":self.explore.triple,"sample":sample,"path":path}),
        );
        if self.session.is_some() {
            self.note = "Reading saved atom coordinates…".into();
        }
    }
    pub(super) fn open_probe(&mut self) {
        if self.selected.is_empty() {
            self.selected = first_key(&self.result);
        }
        let t = &mut self.explore.tools;
        t.sample = match self.page {
            5 => self.explore.motion_sample,
            7 => self.explore.inspected,
            8 => t.sample,
            _ => self.playback.sample[self.playback.frame],
        };
        if t.picking {
            t.picking = false;
            t.path = ids(&self.result["probe"]["ids"]);
        }
        self.page = 8;
        self.playback.play = false;
        self.explore.sync(&self.result, &self.selected);
        if !same(&self.result, &self.selected, &self.explore.triple) {
            self.request_probe(
                vec![],
                self.result["motion"]["sample"].as_u64().map(|v| v as usize),
            );
        }
    }
    pub(super) fn accept_probe(&mut self, mut data: J) {
        let q = &data["probe"];
        let size = list(&self.result["runs"]).len();
        if data["viewRevision"] != self.result["viewRevision"]
            || q["residue"] != self.selected
            || q["triple"] != self.explore.triple
            || q["sample"] != data["motion"]["sample"]
            || list(&q["rows"]).len() != size
            || list(&data["motion"]["rows"]).len() != size
        {
            self.note = "Selection changed. Reopen Atom analysis.".into();
            return;
        }
        let t = &mut self.explore.tools;
        t.path = ids(&q["ids"]);
        t.picking = false;
        if self.explore.triple.is_empty() {
            if t.class == 0 {
                t.class = 2;
            }
        } else if self.result["probe"]["triple"] != q["triple"] {
            t.class = 0;
        }
        let polar = ids(&q["polar"]);
        if !self.result["probe"].is_object() {
            t.show_h = true;
        }
        if self.result["probe"]["triple"] != q["triple"]
            || !t.hydrogen.is_some_and(|h| polar.contains(&h))
        {
            t.hydrogen = ids(&q["trio"])
                .get(1)
                .copied()
                .or_else(|| polar.first().copied());
        }
        if (t.vectors == 1 && list(&q["trio"]).is_empty())
            || (t.vectors == 2 && t.path.is_empty())
            || (t.vectors == 5 && t.hydrogen.is_none())
        {
            t.vectors = 0;
        }
        self.result["probe"] = data["probe"].take();
        self.result["motion"] = data["motion"].take();
        self.playback.invalidate_probe();
        self.page = 8;
        self.note.clear();
    }
    pub(super) fn probe_3d(&mut self) {
        let ex = &mut self.explore;
        ex.graph = Graph::Atoms;
        ex.cursor = Some(ex.tools.sample);
        ex.tools.vectors = if ex.tools.tab == 1 && list(&self.result["probe"]["ids"]).len() == 4 {
            2
        } else if ex.tools.tab == 2 || ex.triple.is_empty() {
            3
        } else {
            1
        };
        ex.show_near = false;
        ex.pin = None;
        ex.show_bond = true;
        let p = &mut self.playback;
        p.play = false;
        p.overlay = false;
        p.reference = false;
        p.full = false;
        p.trail = false;
        p.focus = None;
        p.framing = playback::Framing::Atoms;
        p.separate = false;
        p.cam.zoom = 1.;
        p.cam.pan = egui::Vec2::ZERO;
        self.page = 4;
    }
    pub(super) fn probe_ui(&mut self, ui: &mut Ui) {
        let d = &self.result;
        let q = &d["probe"];
        let reference = d["motion"]["sample"].as_u64().map(|v| v as usize);
        if !same(d, &self.selected, &self.explore.triple) {
            if ui.button("Load atom analysis").clicked() {
                self.request_probe(vec![], reference);
            }
            return;
        }
        let p = &mut self.playback;
        let legs = p.ids;
        let runs = list(&d["runs"]);
        let t = &mut self.explore.tools;
        ui.horizontal_wrapped(|ui| {
            for (slot, prefix) in ["A", "B"].iter().enumerate() {
                egui::ComboBox::from_id_salt(("probe-leg", slot))
                    .width(164.)
                    .selected_text(format!("{prefix}   {}", label(&runs[p.choice[slot]])))
                    .show_ui(ui, |ui| {
                        for (i, run) in runs.iter().enumerate() {
                            ui.selectable_value(&mut p.choice[slot], i, label(run));
                        }
                    });
            }
            let mut next = self.selected.clone();
            egui::ComboBox::from_id_salt("probe-site")
                .width(127.)
                .selected_text(named(d, &self.selected))
                .show_ui(ui, |ui| {
                    ui.add(egui::TextEdit::singleline(&mut t.filter).hint_text("Residue or chain"));
                    let filter = t.filter.to_uppercase();
                    for k in list(&d["residues"]).iter().map(raw) {
                        let title = named(d, k);
                        if title.to_uppercase().contains(&filter) {
                            ui.selectable_value(&mut next, k.to_owned(), title);
                        }
                    }
                });
            if next != self.selected {
                self.selected = next;
                t.filter.clear();
            }
            if !self.explore.triple.is_empty() {
                egui::ComboBox::from_id_salt("probe-triple")
                    .width(252.)
                    .selected_text(&self.explore.triple)
                    .show_ui(ui, |ui| {
                        for name in eligible(d, &self.selected) {
                            ui.selectable_value(&mut self.explore.triple, name.clone(), name);
                        }
                    });
            }
        });
        if !same(d, &self.selected, &self.explore.triple) {
            self.request_probe(vec![], reference);
            return;
        }
        if p.ids != p.choice {
            self.swapping = true;
            self.explore.cursor = Some(t.sample);
            let job = json!({"op":"views","key":d["key"],"viewRevision":d["viewRevision"],"left":p.choice[0],"right":p.choice[1],"focus":t.sample});
            self.send(job);
            return;
        }
        let n = list(&runs[legs[0]]["traces"]["ps"]).len();
        let mut one = t.sample.min(n - 1) + 1;
        let mut rebase = None;
        let mut view = false;
        ui.horizontal_wrapped(|ui| {
            if ui.add_enabled(one > 1, egui::Button::new("‹")).clicked() {
                one -= 1;
            }
            if ui.add_enabled(one < n, egui::Button::new("›")).clicked() {
                one += 1;
            }
            ui.add(egui::Slider::new(&mut one, 1..=n).show_value(false));
            ui.add(
                egui::DragValue::new(&mut one)
                    .prefix("Sample ")
                    .range(1..=n),
            );
            ui.monospace(format!(
                "{:.3} ps",
                num(&runs[legs[0]]["traces"]["ps"][one - 1])
            ));
            t.sample = one - 1;
            muted(ui, format!("Reference   {}", breakdown::baseline(q)));
            if ui.button("Pin sample").clicked() {
                rebase = Some(Some(t.sample));
            }
            if ui.button("Input pose").clicked() {
                rebase = Some(None);
            }
            view = ui.button("View vectors in 3D").clicked();
        });
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            for (i, title) in ["Interaction events", "Dihedrals", "Residue motion"]
                .iter()
                .enumerate()
            {
                ui.selectable_value(&mut t.tab, i, *title);
            }
        });
        let mut path = ids(&q["ids"]);
        if t.tab == 0 {
            if let Some(before) = transitions(ui, d, t, legs) {
                rebase = Some(Some(before));
            }
        } else if t.tab == 1 {
            if let Some(new) = editor(ui, d, t) {
                path = new;
                rebase = Some(reference);
            }
        }
        if let Some(r) = rebase {
            self.request_probe(path, r);
            return;
        }
        if !path.is_empty() && t.tab != 2 {
            muted(ui, format!("Plotted torsion    {}", track_name(d, q)));
        }
        comparison(ui, d, t, legs);
        ui.add_space(9.);
        plots(ui, d, t, legs);
        if view {
            self.probe_3d();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn choose_distinct_bonded_atoms_in_either_direction() {
        let d = json!({"atoms":[0,1,2,3,4],"bonds":[[0,1],[1,2],[3,2],[2,4]]});
        assert_eq!(neighbors(&d, &[]), vec![0, 1, 2, 3, 4]);
        assert_eq!(neighbors(&d, &[0, 1, 2]), vec![3, 4]);
        assert_eq!(neighbors(&d, &[4, 2, 1]), vec![0]);
    }

    #[test]
    fn named_hits_are_separate_from_residue_events() {
        let row = json!({"hits":[1],"mask":[11,11,5,0]});
        assert!(!present(&row, 0, 0));
        assert!(present(&row, 0, 1));
        assert!(present(&row, 1, 0));
        assert!(present(&row, 3, 0));
        assert!(present(&row, 4, 2));
        assert!(!present(&row, 2, 3));
    }

    #[test]
    fn block_vectors_across_jumps_in_both_directions() {
        let row = json!({"image":[6],"jumps":[3]});
        assert!(flagged(&row, Some(1), 3));
        assert!(flagged(&row, Some(3), 2));
        assert!(flagged(&row, None, 4));
        assert!(flagged(&row, Some(6), 4));
        assert!(!flagged(&row, Some(3), 5));
        assert!(!flagged(&row, Some(2), 2));
    }

    #[test]
    fn reject_stale_residue_triple_or_reference() {
        let d = json!({"probe":{"residue":"A:1","triple":"abc","sample":2},"motion":{"sample":2}});
        assert!(same(&d, "A:1", "abc"));
        assert!(!same(&d, "A:1", ""));
        assert!(!same(&d, "A:2", "abc"));
        let mut stale = d.clone();
        stale["motion"]["sample"] = J::Null;
        assert!(!same(&stale, "A:1", "abc"));
    }
}
