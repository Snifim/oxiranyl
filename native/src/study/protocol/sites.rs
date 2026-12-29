//! Display-only index. Filtering never changes the receptor or a reviewed site.
use super::*;
use std::collections::BTreeMap;

#[derive(Default)]
struct Chain {
    residues: usize,
    components: usize,
}

struct Entry {
    index: usize,
    chain: String,
    code: String,
    number: String,
    label: String,
    point: [f32; 3],
    heavy: u64,
}
impl Entry {
    fn matches(&self, query: &str) -> bool {
        // Chain identifiers are case-sensitive. Numbers must match completely.
        if query.is_empty() {
            return true;
        }
        let (prefix, token) = query.split_once(':').unwrap_or(("", query));
        if !prefix.is_empty() && prefix.trim() != self.chain {
            return false;
        }
        let token = token.trim();
        if token.is_empty() {
            return true;
        }
        if let Some((first, rest)) = token.split_once(char::is_whitespace) {
            if first == self.chain && rest.trim().eq_ignore_ascii_case(&self.number) {
                return true;
            }
            if let Some((code, num)) = rest.trim().split_once(char::is_whitespace) {
                return first == self.chain
                    && self.code.eq_ignore_ascii_case(code)
                    && self.number.eq_ignore_ascii_case(num.trim());
            }
            return self.code.eq_ignore_ascii_case(first)
                && self.number.eq_ignore_ascii_case(rest.trim());
        }
        self.code.eq_ignore_ascii_case(token)
            || self.number.eq_ignore_ascii_case(token)
            || (token
                .get(..self.code.len())
                .is_some_and(|head| head.eq_ignore_ascii_case(&self.code))
                && token[self.code.len()..].eq_ignore_ascii_case(&self.number))
    }
}
struct Preview {
    id: String,
    protein: Arc<Protein>,
    // Atom indices in the preview refer to the original, unfiltered row numbers.
    atom_rows: Vec<usize>,
}
impl Preview {
    fn build(m: &J, id: &str) -> Option<Self> {
        let mut rows = Vec::new();
        let mut atom_rows = Vec::new();
        for (i, row) in list(&m["rows"]).iter().enumerate() {
            if row[0] == id {
                rows.push(row.clone());
                atom_rows.extend(std::iter::repeat_n(i, list(&row[2]).len()));
            }
        }
        if atom_rows.is_empty() {
            return None;
        }
        let protein = Arc::new(Protein::read(&J::Array(rows), &m["ranges"]));
        Some(Self {
            id: id.to_owned(),
            protein,
            atom_rows,
        })
    }
}

#[derive(Default)]
pub(super) struct Finder {
    key: Option<(String, usize, J)>,
    chains: BTreeMap<String, Chain>,
    chain: Option<String>,
    residues: Vec<Entry>,
    components: Vec<Entry>,
    use_components: bool,
    hits: Vec<usize>,
    changed: bool,
    previous_query: String,
    preview: Option<Preview>,
}

fn site_xyz(m: &J, site: Site, i: usize) -> Option<[f32; 3]> {
    let v = match site {
        "component" => list(&m["components"][i]["center"]),
        "residue" => list(&m["rows"][i]).get(6..9)?,
        _ => return None,
    };
    if v.len() != 3 || !v.iter().all(|n| n.as_f64().is_some_and(f64::is_finite)) {
        return None;
    }
    let scale = if site == "component" { 1. } else { 0.001 };
    Some(std::array::from_fn(|k| (num(&v[k]) * scale) as f32))
}

impl Finder {
    pub(super) fn filter_residues(&mut self,id:String){
        self.chain=Some(id);
        self.use_components=false;
        self.changed=true;
    }
    pub(super) fn index(&mut self, m: &J) {
        let digest = m["fileSHA256"]
            .as_str()
            .or_else(|| m["sha256"].as_str())
            .unwrap_or("");
        let model = m["modelIndex"].as_u64().unwrap_or(0) as usize;
        if self
            .key
            .as_ref()
            .is_some_and(|(s, n, selection)| s == digest && *n == model
                && selection == &m["receptorScope"]["selection"])
        {
            return;
        }
        *self = Self {
            key: Some((digest.to_owned(), model, m["receptorScope"]["selection"].clone())),
            changed: true,
            ..Self::default()
        };
        for (i, r) in list(&m["rows"]).iter().enumerate() {
            let Some(point) = site_xyz(m, "residue", i) else {
                continue;
            };
            let chain = r[0].as_str().unwrap_or("").to_string();
            let roles=&m["receptorScope"]["selection"]["roles"];
            if roles.is_object() && roles[chain.as_str()] != "retain" {continue}
            self.chains.entry(chain.clone()).or_default().residues += 1;
            self.residues.push(Entry {
                index: i,
                chain,
                code: m["labels"][i][0].as_str().unwrap_or("").into(),
                number: r[1].to_string(),
                label: residue_label(m, i),
                point,
                heavy: 0,
            });
        }
        for (i, c) in list(&m["components"]).iter().enumerate() {
            let heavy = c["heavy"].as_u64().unwrap_or(0);
            if heavy <= 1 {
                continue;
            }
            let Some(point) = site_xyz(m, "component", i) else {
                continue;
            };
            let chain = c["chain"].as_str().unwrap_or("").to_string();
            self.chains.entry(chain.clone()).or_default().components += 1;
            self.components.push(Entry {
                index: i,
                chain,
                code: c["name"].as_str().unwrap_or("").into(),
                number: format!("{}{}", c["number"], c["insertion"].as_str().unwrap_or("")),
                label: format!("{}  ·  {} heavy atoms", component_label(c), heavy),
                point,
                heavy,
            });
        }
        self.components.sort_by_key(|c| std::cmp::Reverse(c.heavy));
        self.use_components = !self.components.is_empty();
    }
    fn refresh(&mut self, query: &str) {
        if !self.changed && self.previous_query == query {
            return;
        }
        self.previous_query = query.to_owned();
        self.changed = false;
        let entries = if self.use_components {
            &self.components
        } else {
            &self.residues
        };
        self.hits = entries
            .iter()
            .enumerate()
            .filter_map(|(i, e)| {
                (self.chain.as_ref().is_none_or(|c| c == &e.chain) && e.matches(query.trim()))
                    .then_some(i)
            })
            .collect();
    }
    fn picked_row(&self, m: &J, mut atom: usize) -> Option<usize> {
        if let Some(preview) = &self.preview {
            return preview.atom_rows.get(atom).copied();
        }
        for (i, row) in list(&m["rows"]).iter().enumerate() {
            let n = list(&row[2]).len();
            if atom < n {
                return Some(i);
            }
            atom -= n;
        }
        None
    }
    fn chain_summary(&self, center: [f32; 3], side: f32) -> String {
        let mut counts = BTreeMap::<&str, usize>::new();
        for r in &self.residues {
            if (0..3).all(|i| (r.point[i] - center[i]).abs() <= side * 0.5) {
                *counts.entry(&r.chain).or_default() += 1;
            }
        }
        let mut sites = counts.into_iter().collect::<Vec<_>>();
        sites.sort_by_key(|(_, n)| std::cmp::Reverse(*n));
        if sites.is_empty() {
            return "No Cα atoms inside the box. Check the center and size.".into();
        }
        let mut text = sites
            .iter()
            .take(5)
            .map(|(chain, n)| format!("{} ({n})", display_chain(chain)))
            .collect::<Vec<_>>()
            .join("  ·  ");
        if sites.len() > 5 {
            text.push_str(&format!("  +{}", sites.len() - 5));
        }
        let roles=self.key.as_ref().and_then(|(_,_,s)|s["roles"].as_object());
        match roles {
            Some(map) => format!("Retained Cα atoms in box   {text} · {} chains excluded from model",map.values().filter(|v| **v=="exclude").count()),
            None => format!("Source Cα atoms in box   {text} · chain roles unverified"),
        }
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        m: &J,
        query: &mut String,
        site: Site,
        anchor: Option<usize>,
    ) -> Option<(Site, usize)> {
        self.index(m);
        let mut chosen = None;
        ui.horizontal_wrapped(|ui| {
            if ui
                .selectable_label(self.use_components, "Ligands & extras")
                .clicked()
            {
                self.use_components = true;
                self.changed = true;
            }
            if ui
                .selectable_label(!self.use_components, "Residues")
                .clicked()
            {
                self.use_components = false;
                self.changed = true;
            }
        });
        if ui.button("Find Thr numbered 1").on_hover_text("Search all chains for THR numbered 1. Confirm mature β1, β2 or β5 from annotation.").clicked() {
            *query = "THR1".into();
            self.chain = None;
            self.use_components = false;
            self.changed = true;
        }
        if query.eq_ignore_ascii_case("THR1") { small(ui,"Numbering alone cannot identify a catalytic subunit. Verify the mature chain and assembly."); }
        let title = self
            .chain
            .as_deref()
            .map(|id| format!("Chain {}", display_chain(id)))
            .unwrap_or_else(|| format!("All chains · {}", self.chains.len()));
        appearance::dropdown(ui, "study chain", ui.available_width(), title, |ui| {
            if ui
                .selectable_label(self.chain.is_none(), "All chains")
                .clicked()
            {
                self.chain = None;
                self.changed = true;
            }
            for (name, group) in &self.chains {
                let title = format!(
                    "{} · {} residues · {} extras",
                    display_chain(name),
                    group.residues,
                    group.components
                );
                if ui
                    .selectable_label(self.chain.as_ref() == Some(name), title)
                    .clicked()
                {
                    self.chain = Some(name.clone());
                    if group.components == 0 {
                        self.use_components = false;
                    }
                    if group.residues == 0 {
                        self.use_components = true;
                    }
                    self.changed = true;
                }
            }
        });
        if self
            .preview
            .as_ref()
            .is_some_and(|p| Some(&p.id) != self.chain.as_ref())
        {
            self.preview = None;
        }
        if let Some(id) = self
            .chain
            .as_deref()
            .filter(|id| self.chains.get(*id).is_some_and(|chain|chain.residues>0))
        {
            if self.preview.is_some() {
                ui.horizontal_wrapped(|ui| {
                    ui.strong(format!("Previewing chain {} only", display_chain(id)));
                    if ui.button("Back to box").clicked() {
                        self.preview = None;
                    }
                });
            } else if ui
                .button(format!("View chain {} in 3D", display_chain(id)))
                .clicked()
            {
                self.preview = Preview::build(m, id);
            }
        }
        appearance::entry(
            ui,
            ui.available_width(),
            egui::TextEdit::singleline(query).char_limit(80),
            if self.use_components {
                "Ligand code or chain:number"
            } else {
                "ASP381, 381 or A:381"
            },
            false,
        );
        self.refresh(query);
        if self.use_components {
            small(ui,"Excluded components with a usable center. Largest first. Verify identity before selecting.");
        }
        if self.hits.is_empty() {
            small(ui, "No matches. Try All chains or another search.");
        }
        if self.chain.is_some() || !query.is_empty() {
            ui.horizontal_wrapped(|ui| {
                small(ui, &format!("{} matches", self.hits.len()));
                if ui.button("Clear filters").clicked() {
                    self.chain = None;
                    query.clear();
                    self.preview = None;
                    self.changed = true;
                    self.refresh(query);
                }
            });
        }
        let kind = if self.use_components {
            "component"
        } else {
            "residue"
        };
        let entries = if self.use_components {
            &self.components
        } else {
            &self.residues
        };
        if !self.hits.is_empty() {
            egui::ScrollArea::vertical()
                .id_salt(("study sites", kind, &self.chain, &self.previous_query))
                .max_height(120.)
                .show_rows(ui, 29., self.hits.len(), |ui, range| {
                    for n in range {
                        let e = &entries[self.hits[n]];
                        let btn = egui::Button::new(&e.label)
                            .selected((site == kind || (site == "atom" && kind == "residue")) && anchor == Some(e.index))
                            .corner_radius(appearance::CONTROL_RADIUS)
                            .stroke(egui::Stroke::NONE)
                            .truncate();
                        if ui
                            .add_sized([ui.available_width(), 29.], btn)
                            .on_hover_text(format!("Center on {}", e.label))
                            .clicked()
                        {
                            chosen = Some((kind, e.index));
                        }
                    }
                });
        }
        chosen
    }
}

fn display_chain(id: &str) -> &str {
    if id.is_empty() {
        "(blank)"
    } else {
        id
    }
}

impl Wizard {
    pub(crate) fn chain_preview(&self) -> Option<&Arc<Protein>> {
        self.protocol
            .finder
            .preview
            .as_ref()
            .filter(|_| self.page == 2)
            .map(|p| &p.protein)
    }
}
impl App {
    pub(in crate::study) fn leave_chain_preview(&mut self) {
        if self.study.protocol.finder.preview.take().is_some() {
            self.v.revision += 1;
            self.v.full = false;
        }
    }
    pub fn pick_study_site(&mut self, atom: usize) {
        if let Some(i) = self
            .study
            .protocol
            .finder
            .picked_row(&self.jobs.custom, atom)
        {
            self.anchor_site("residue", i);
        }
    }
    pub(in crate::study) fn anchor_site(&mut self, site: Site, i: usize) {
        let Some(center) = site_xyz(&self.jobs.custom, site, i) else {
            return;
        };
        self.apply_center(site, Some(i), center);
    }
    pub(in crate::study) fn apply_center(&mut self, site: Site, index: Option<usize>, center: [f32; 3]) {
        self.leave_chain_preview();
        self.jobs.center = center;
        self.study.protocol.site = site;
        self.study.protocol.anchor = index;
        self.select_box_source(site, index, None);
        self.study.invalidate();
        self.study.box_visible = true;
        self.v.focus_residue();
        self.v.camera.zoom = 1.;
        self.v.camera.pan = egui::Vec2::ZERO;
        self.pocket.recenter();
        self.v.pivot = None;
    }
    pub(in crate::study) fn site_controls(&mut self, ui: &mut Ui) {
        let m = &self.jobs.custom;
        let p = &mut self.study.protocol;
        ui.label(site_name(m, p.site, p.anchor));
        small(ui,"Select a site to center the box. Filtering or previewing a chain keeps the full receptor.");
        let before = p.finder.preview.as_ref().map(|p| p.id.clone());
        let chosen = p.finder.show(ui, m, &mut p.query, p.site, p.anchor);
        if before.as_ref() != p.finder.preview.as_ref().map(|p| &p.id) {
            self.v.revision += 1;
            self.v.focus_residue();
            self.v.full = p.finder.preview.is_some();
            self.v.camera.zoom = 1.;
            self.v.camera.pan = egui::Vec2::ZERO;
            self.v.camera.section = 0;
            ui.ctx().request_repaint();
        }
        if let Some((kind, i)) = chosen {
            self.anchor_site(kind, i);
        }
        let [x, y, z] = self.jobs.center;
        ui.label(format!("Center   {x:.2}   {y:.2}   {z:.2} Å"));
        small(
            ui,
            &self
                .study
                .protocol
                .finder
                .chain_summary(self.jobs.center, self.jobs.size),
        );
        ui.horizontal_wrapped(|ui| {
            if ui.button("Model center").clicked() {
                if let Some(model) = self.custom.as_ref() {
                    self.apply_center("model", None, model.center.to_array());
                }
            }
            small(ui, "Or click the protein to use the nearest projected residue’s Cα. Verify the name above.");
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model() -> J {
        let mut m: J = serde_json::from_str(include_str!(
            "../../../../examples/tutorial/04-saved-study.json"
        ))
        .unwrap();
        let mut m = m["model"].take();
        m["rows"][1][0] = json!("a");
        m["rows"][1][1] = json!(1);
        m["labels"][1][0] = json!("ASP");
        m["components"] = json!([
            {"chain":"A","number":4,"name":"HOH","heavy":1,"center":[1,2,3]},
            {"chain":"A","number":5,"name":"ALT","heavy":8,"center":null},
            {"chain":"A","number":6,"name":"EX1","heavy":2,"center":[1,2,3]},
            {"chain":"a","number":6,"name":"EX2","insertion":"B","heavy":4,"center":[4,5,6]}
        ]);
        m
    }
    #[test]
    fn centers_use_original_indices_and_distinct_units() {
        let m = model();
        let mut f = Finder::default();
        f.index(&m);
        f.refresh("");
        assert_eq!(f.hits.len(), 2);
        assert_eq!(f.components[0].index, 3);
        assert_eq!(site_xyz(&m, "component", 3), Some([4., 5., 6.]));
        assert_eq!(site_xyz(&m, "component", 1), None);
        assert_eq!(site_xyz(&m, "residue", 0), Some([-3., 1., 0.]));
        assert_eq!(site_xyz(&m, "residue", 37), None);
        f.refresh("a:6B");
        assert_eq!(f.hits, [0]);
        f.refresh("A:6B");
        assert!(f.hits.is_empty());
        assert!(f.chain_summary([0.; 3], 20.).contains("A (1)"));
        assert!(f.chain_summary([0.; 3], 20.).contains("a (1)"));
        assert!(f.chain_summary([90.; 3], 20.).contains("No Cα"));
        let mut scoped=m.clone();
        scoped["receptorScope"]=J::Null;
        f.index(&scoped);
        assert!(f.chain_summary([0.;3],20.).contains("roles unverified"));
        scoped["receptorScope"]=json!({"selection":{"roles":{"A":"retain","a":"exclude"}}});
        f.index(&scoped);
        let coverage=f.chain_summary([0.;3],20.);
        assert!(coverage.contains("A (1)") && !coverage.contains("a (1)"));
        assert_eq!(f.residues.len(),1);
        scoped["receptorScope"]["selection"]["roles"]=json!({"A":"exclude","a":"retain"});
        f.index(&scoped);
        assert_eq!(f.residues[0].index,1);
    }
    #[test]
    fn subunit_preview_maps_hits_back_to_unfiltered_model() {
        let m = model();
        let original = m.clone();
        let mut f = Finder::default();
        f.index(&m);
        f.use_components = false;
        for q in ["1", "a:1", "ASP1", "a ASP 1", "asp 1"] {
            f.refresh(q);
            assert_eq!(f.hits.len(), if q == "1" { 2 } else { 1 });
            assert_eq!(*f.hits.last().unwrap(), 1);
        }
        f.refresh("11");
        assert!(f.hits.is_empty());
        assert!(Preview::build(&m, "B").is_none());
        assert_eq!(f.picked_row(&m, 0), Some(0));
        f.chain = Some("a".into());
        f.changed = true;
        f.refresh("1");
        assert_eq!(f.hits, [1]);
        let mut p = crate::ui_test::Panel::new(295.);
        let mut q = String::new();
        p.click("View chain a in 3D", |ui| {
            f.show(ui, &m, &mut q, "model", None);
        });
        let n = f.preview.as_ref().unwrap().protein.atoms.len();
        assert_eq!(f.picked_row(&m, 0), Some(1));
        assert_eq!(f.picked_row(&m, n - 1), Some(1));
        assert_eq!(f.picked_row(&m, n), None);
        let mut selected = None;
        p.click("a ASP 1", |ui| {
            selected = f.show(ui, &m, &mut q, "model", None).or(selected);
        });
        assert_eq!(selected, Some(("residue", 1)));
        p.click("Back to box", |ui| {
            f.show(ui, &m, &mut q, "model", None);
        });
        assert!(f.preview.is_none());
        assert_eq!(m, original);
        f.index(&json!({"sha256":"new","rows":[]}));
        assert!(f.residues.is_empty() && f.chain.is_none());
    }
}
