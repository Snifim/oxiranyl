//! Analysis of a common saved grid. No graph operations modify a study.
use super::*;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Graph {
    #[default]
    Overview,
    Geometry,
    Fragments,
    Environment,
    Migration,
    Breakdown,
    Atoms,
}

pub(super) struct Explore {
    pub graph: Graph,
    pub tools: probe::Tools,
    pub fit: Fit,
    pub atom_shift: bool,
    pub motion_sample: usize,
    pub show_fragments: bool,
    pub fragment: String,
    pub triple: String,
    pub pin: Option<[usize; 2]>,
    pub show_near: bool,
    pub show_bond: bool,
    pub labels: bool,
    pub atom_filter: usize,
    pub cursor: Option<usize>,
    pub search: String,
    pub residue_filter: String,
    pub active_only: bool,
    pub rank: Option<usize>,
    pub ascending: bool,
    pub top_only: bool,
    pub inspected: usize,
}
impl Default for Explore {
    fn default() -> Self {
        Self {
            graph: Graph::Overview,
            tools: probe::Tools::default(),
            fit: Fit::default(),
            atom_shift: true,
            motion_sample: 0,
            show_fragments: false,
            fragment: String::new(),
            triple: String::new(),
            pin: None,
            show_near: false,
            show_bond: true,
            labels: true,
            atom_filter: 0,
            cursor: None,
            search: String::new(),
            residue_filter: String::new(),
            active_only: false,
            rank: None,
            ascending: false,
            top_only: false,
            inspected: 0,
        }
    }
}

pub(super) fn keys(v: &J) -> Vec<String> {
    v.as_object()
        .map(|m| m.keys().cloned().collect())
        .unwrap_or_default()
}
pub(super) fn named(d: &J, k: &str) -> String {
    format!("{} {}", raw(&d["names"][k]), k)
}
pub(super) fn tag(d: &J, i: usize) -> &str {
    raw(&d["atoms"][i][1]).rsplit(':').next().unwrap_or("")
}
pub(super) fn samples(v: &J) -> Vec<f64> {
    list(v).iter().filter_map(J::as_f64).collect()
}
pub(super) fn track_ids(d: &J, ex: &Explore) -> Option<[usize; 3]> {
    let a = list(&d["hydrogenTracks"][&ex.triple]["ids"]);
    if a.len() != 3
        || a.iter()
            .any(|v| v.as_u64().is_none() || count(v) >= list(&d["atoms"]).len())
    {
        return None;
    }
    Some([count(&a[0]), count(&a[1]), count(&a[2])])
}
pub(super) fn eligible(d: &J, key: &str) -> Vec<String> {
    keys(&d["hydrogenTracks"])
        .into_iter()
        .filter(|t| d["hydrogenTracks"][t]["residue"] == key)
        .collect()
}
impl Explore {
    pub fn sync(&mut self, d: &J, key: &str) {
        let names = eligible(d, key);
        if !names.contains(&self.triple) {
            self.triple = names.first().cloned().unwrap_or_default();
        }
        if self
            .pin
            .is_some_and(|[i, _]| raw(&d["atoms"][i][1]).rsplit_once(':').map(|x| x.0) != Some(key))
        {
            self.pin = None;
        }
        if d["fragments"][&self.fragment].is_null() {
            self.fragment = if d["fragments"]["N-methylpiperazine"].is_array() {
                "N-methylpiperazine".to_owned()
            } else {
                keys(&d["fragments"]).first().cloned().unwrap_or_default()
            };
        }
        if self.graph == Graph::Atoms && !probe::same(d,key,&self.triple) {
            self.graph=Graph::Overview;
            self.tools.picking=false;
        }
        if self.triple.is_empty() && self.graph == Graph::Geometry {
            self.graph = Graph::Overview;
        }
    }
    pub fn choose_fragment(&mut self, ui: &mut Ui, d: &J) {
        egui::ComboBox::from_id_salt("fragment-choice")
            .width(178.)
            .selected_text(&self.fragment)
            .show_ui(ui, |ui| {
                for key in keys(&d["fragments"]) {
                    ui.selectable_value(&mut self.fragment, key.clone(), key);
                }
            });
    }
}

fn column(ui: &mut Ui, title: &str, note: &str) {
    ui.heading(title);
    muted(ui, note);
    ui.add_space(8.);
}
impl Study {
    pub(super) fn motion_ui(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.explore.show_fragments, false, "Ligand motion");
            ui.selectable_value(&mut self.explore.show_fragments, true, "Fragments & RMSF");
        });
        if !self.explore.show_fragments {
            self.breakdown_ui(ui);
            return;
        }
        let d = &self.result;
        let ex = &mut self.explore;
        ex.sync(d, &self.selected);
        let runs = list(&d["runs"]);
        let [ia, ib] = self.playback.ids;
        let [a, b] = [&runs[ia], &runs[ib]];
        column(
            ui,
            "Molecular motion",
            "Protein Cα fit   ·   All saved samples   ·   Equal weight per frame",
        );
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("A    {}", label(a)));
            ui.colored_label(crate::chart::ink(ui).second, format!("B    {}", label(b)));
            if ui.button("Choose runs in 3D").clicked() {
                self.page = 4;
            }
        });
        ui.add_space(12.);
        let mut jump = None;
        let mut fragments = |ui: &mut Ui, ex: &mut Explore| {
            heading(ui, "Fragment RMSD");
            ui.horizontal_wrapped(|ui| {
                ex.choose_fragment(ui, d);
                muted(
                    ui,
                    format!("{} heavy atoms", list(&d["fragments"][&ex.fragment]).len()),
                );
            });
            let frag = &ex.fragment;
            let va = samples(&a["fragmentRmsd"][frag]);
            let vb = samples(&b["fragmentRmsd"][frag]);
            let times = samples(&a["traces"]["ps"]);
            let mut t = crate::chart::Trace::new(frag, &va);
            t.times = Some(&times);
            t.b = Some(&vb);
            t.height = 142.;
            t.interactive = true;
            if let Some(i) = t.show(ui) {
                jump = Some(i);
            }
            muted(ui,"Å from the starting pose without fitting the fragment separately. Click a point to inspect it in 3D.");
            let names = keys(&d["fragments"]);
            let rows = names
                .iter()
                .map(|name| {
                    let avg = |r: &J| {
                        let vals = samples(&r["fragmentRmsd"][name]);
                        vals.iter().sum::<f64>() / vals.len() as f64
                    };
                    let (u, v) = (avg(a), avg(b));
                    vec![
                        name.clone(),
                        format!("{u:.3}"),
                        format!("{v:.3}"),
                        format!("{:+.3}", v - u),
                    ]
                })
                .collect::<Vec<_>>();
            let mut idx = names.iter().position(|s| s == frag).unwrap_or_default();
            crate::table::show(
                ui,
                "fragment-means",
                &["Region", "A · Å", "B · Å", "B − A"],
                &rows,
                Some(&mut idx),
            );
            if let Some(n) = names.get(idx) {
                ex.fragment = n.clone();
            }
        };
        let atoms = |ui: &mut Ui, ex: &mut Explore| {
            heading(ui, "Atomic RMSF");
            ui.horizontal_wrapped(|ui| {
                for (i, name) in ["Fragment", "Ligand", "Pocket", "Protein Cα", "All atoms"]
                    .iter()
                    .enumerate()
                {
                    ui.selectable_value(&mut ex.atom_filter, i, *name);
                }
            });
            muted(ui,"Fluctuation about each atom’s own mean position. Sort by a column to compare mobility.");
            ui.add(
                egui::TextEdit::singleline(&mut ex.search)
                    .hint_text("Find an atom or residue")
                    .desired_width(210.),
            );
            let query = ex.search.trim().to_uppercase();
            let frag = list(&d["fragments"][&ex.fragment]);
            let split = count(&d["split"]);
            let mut av = Vec::new();
            let mut bv = Vec::new();
            let rows = list(&d["atoms"])
                .iter()
                .enumerate()
                .filter_map(|(i, atom)| {
                    let name = raw(&atom[1]);
                    let residue = name.rsplit_once(':')?.0;
                    let include = match ex.atom_filter {
                        0 => frag.iter().any(|v| count(v) == i),
                        1 => i >= split && atom[0] != "H",
                        2 => i < split && atom[0] != "H" && d["names"][residue].is_string(),
                        3 => i < split && name.ends_with(":CA"),
                        _ => true,
                    };
                    if !include {
                        return None;
                    }
                    let id = format!("{}  {name}", raw(&atom[2]));
                    if !query.is_empty() && !id.to_uppercase().contains(&query) {
                        return None;
                    }
                    let x = num(&a["rmsf"][i]);
                    let y = num(&b["rmsf"][i]);
                    av.push(x);
                    bv.push(y);
                    Some(vec![
                        id,
                        format!("{x:.3}"),
                        format!("{y:.3}"),
                        format!("{:+.3}", y - x),
                    ])
                })
                .collect::<Vec<_>>();
            if rows.is_empty() {
                ui.label("No matching atoms.");
            } else {
                if rows.len() <= 64 {
                    let labs = rows
                        .iter()
                        .map(|r| {
                            let id = &r[0];
                            if ex.atom_filter <= 1 && d["plan"]["model"] == "1IEP" {
                                id.rsplit(':').next().unwrap_or("").to_owned()
                            } else {
                                id.split_whitespace().last().unwrap_or(id).to_owned()
                            }
                        })
                        .collect::<Vec<_>>();
                    let mut chart = crate::chart::Trace::new("Atomic RMSF · Å", &av);
                    chart.b = Some(&bv);
                    chart.dots = true;
                    chart.labels = Some(&labs);
                    chart.height = 142.;
                    chart.show(ui);
                    muted(
                        ui,
                        "Atoms in topology order   ·   A circles   ·   B squares",
                    );
                }
                egui::ScrollArea::vertical()
                    .id_salt("motion-atoms")
                    .max_height(340.)
                    .show(ui, |ui| {
                        crate::table::show(
                            ui,
                            "atom-rmsf",
                            &["Atom", "A · Å", "B · Å", "B − A"],
                            &rows,
                            None,
                        );
                    });
            }
        };
        if ui.available_width() > 880. {
            ui.columns(2, |col| {
                fragments(&mut col[0], ex);
                atoms(&mut col[1], ex);
            });
        } else {
            fragments(ui, ex);
            ui.separator();
            atoms(ui, ex);
        }
        if let Some(s) = jump {
            ex.cursor = Some(s);
            ex.graph = Graph::Fragments;
            self.page = 4;
            self.playback.play = false;
        }
    }
}

#[test]
fn selected_geometry_stays_with_residue() {
    let d = json!({"hydrogenTracks":{"B":{"residue":"A:2","ids":[0,1,2]},"A":{"residue":"A:1","ids":[2,1,0]}},
        "fragments":{"Ring":[0,2]},"atoms":[["N","A:1:N"],["H","A:1:H"],["O","L:1:O"]]});
    let mut v = Explore::default();
    v.sync(&d, "A:1");
    assert_eq!(v.triple, "A");
    v.pin = Some([0, 2]);
    v.sync(&d, "A:2");
    assert!(v.pin.is_none());
    assert_eq!(track_ids(&d, &v), Some([0, 1, 2]));
    v.sync(&d, "A:3");
    assert!(track_ids(&d, &v).is_none());
}
