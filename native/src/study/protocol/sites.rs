//! Display-only index. Filtering never changes the receptor or a reviewed site.
use super::*;
use std::collections::BTreeMap;
mod regions;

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
        if let Some((lo, hi)) = token
            .trim_start_matches("residues ")
            .trim_start_matches("Residues ")
            .split_once(['-', '–'])
        {
            if !lo.trim().is_empty() {
                return matches!((lo.trim().parse::<i32>(),hi.trim().parse::<i32>(),self.number.parse::<i32>()),
                    (Ok(a),Ok(b),Ok(n)) if a<=n && n<=b);
            }
        }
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
}
impl Preview {
    fn build(m: &J, id: &str) -> Option<Self> {
        let rows: Vec<_> = list(&m["rows"])
            .iter()
            .filter(|row| row[0] == id)
            .cloned()
            .collect();
        if !rows.iter().any(|r| !list(&r[2]).is_empty()) {
            return None;
        }
        let protein = Arc::new(Protein::read(&J::Array(rows), &m["ranges"]));
        Some(Self {
            id: id.to_owned(),
            protein,
        })
    }
}

#[derive(Clone, PartialEq)]
struct ModelKey {
    digest: String,
    model: usize,
    selection: J,
    annotations: String,
    sites: usize,
    links: usize,
}

#[derive(Default)]
pub(super) struct Finder {
    key: Option<ModelKey>,
    chains: BTreeMap<String, Chain>,
    chain: Option<String>,
    regions: regions::Regions,
    residues: Vec<Entry>,
    components: Vec<Entry>,
    use_components: bool,
    hits: Vec<usize>,
    other_hits: Vec<usize>,
    matched_chains: BTreeMap<String, usize>,
    suggested_fit: bool,
    provisional_thr: bool,
    changed: bool,
    previous_query: String,
    pending: Option<(Site, usize, Option<usize>)>,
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

impl Protocol {
    pub(in crate::study) fn has_proposal(&self) -> bool {
        self.finder.pending.is_some()
    }
    pub(in crate::study) fn propose_component(&mut self, m: &J, i: usize) {
        self.finder.index(m);
        self.finder.propose(("component", i, None), true, false);
    }
    pub(in crate::study) fn clear_proposal(&mut self) {
        self.finder.pending = None;
        self.finder.regions.proposed = None;
    }
    #[cfg(test)]
    fn review_thr(&mut self, m: &J, row: usize, atom: usize) {
        self.clear_proposal();
        let Some(chain) = m["rows"][row][0].as_str() else {
            return;
        };
        self.focus_chain(m, chain.into());
        self.finder.refresh("");
        self.finder.stage_thr(m, row, atom);
    }
}
impl Finder {
    fn stage_thr(&mut self, m: &J, row: usize, atom: usize) {
        if m["labels"][row][0] == "THR"
            && m["labels"][row][atom + 1] == "OG1"
            && box_tools::Source::Atom(row, atom).bounds(m).is_some()
            && self
                .hits
                .first()
                .is_some_and(|&k| self.residues[k].index == row)
        {
            self.propose(("atom", row, Some(atom)), false, true);
        }
    }
    fn propose(&mut self, site: (Site, usize, Option<usize>), fit: bool, provisional: bool) {
        if self.pending.is_none()
            || self.pending.map(|v| v.1) != Some(site.1)
            || site.0 == "component"
        {
            self.regions.proposed = None;
        }
        self.pending = Some(site);
        self.provisional_thr = provisional;
        self.suggested_fit = fit;
    }
    fn source(&self) -> Option<box_tools::Source> {
        let (site, i, atom) = self.pending?;
        box_tools::Source::from_site(site, Some(i), atom)
    }
    fn proposal(&mut self, ui: &mut Ui, m: &J) -> Option<(Site, usize, Option<usize>)> {
        let (kind, i, atom) = self.pending?;
        ui.strong("Proposed center");
        self.regions.context(ui);
        if !self.regions.valid(i, m) {
            self.pending = None;
            self.regions.proposed = None;
            small(ui, "Region changed. Choose the residue again.");
            return None;
        }
        if kind != "component" {
            ui.label(subunits::description(
                m,
                m["rows"][i][0].as_str().unwrap_or(""),
            ));
            let title = self.source()?.label(m);
            appearance::dropdown(ui, "proposal atom", ui.available_width(), title, |ui| {
                if ui
                    .selectable_label(atom.is_none(), "Whole residue · Cα center")
                    .clicked()
                {
                    self.propose(("residue", i, None), false, false);
                }
                for (j, name) in list(&m["labels"][i]).iter().skip(1).enumerate() {
                    if ui
                        .selectable_label(atom == Some(j), name.as_str().unwrap_or("?"))
                        .clicked()
                    {
                        self.propose(
                            ("atom", i, Some(j)),
                            false,
                            self.provisional_thr && atom == Some(j),
                        );
                    }
                }
            });
            if self.provisional_thr {
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    "First observed Thr · verify gaps and the mature terminus.",
                );
            }
        } else {
            ui.label(self.source()?.label(m));
            small(
                ui,
                "Excluded component · verify identity and retained neighbors.",
            );
        }
        let point = self.source()?.bounds(m);
        if let Some(([x, y, z], span)) = point {
            ui.label(format!("{x:.2}   {y:.2}   {z:.2} Å"));
            if self.suggested_fit {
                if let Ok(length) = box_tools::fit(span, 6.) {
                    small(
                        ui,
                        &format!("Fit side {length:.1} Å · resets padding to 6 Å"),
                    );
                }
            }
        } else {
            ui.colored_label(
                ui.visuals().error_fg_color,
                "Unavailable in this selection. Check chain, atom and geometry.",
            );
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(point.is_some(), primary_button(ui, "Apply center"))
                .clicked()
            {
                return self.pending.take();
            }
            if ui.button("Cancel").clicked() {
                self.pending = None;
            }
            None
        })
        .inner
    }

    pub(super) fn filter_residues(&mut self, id: String) {
        self.chain = Some(id);
        self.use_components = false;
        self.changed = true;
    }
    pub(super) fn index(&mut self, m: &J) {
        let digest = m["sha256"]
            .as_str()
            .or_else(|| m["fileSHA256"].as_str())
            .unwrap_or("");
        let model = m["modelIndex"].as_u64().unwrap_or(0) as usize;
        let stamp = m["annotationSHA256"].as_str().unwrap_or("");
        let sites = list(&m["fileSites"]).len();
        let links = list(&m["uniProtMap"]).len();
        if self.key.as_ref().is_some_and(|k| {
            k.digest == digest
                && k.model == model
                && k.selection == m["receptorScope"]["selection"]
                && k.annotations == stamp
                && k.sites == sites
                && k.links == links
        }) {
            return;
        }
        *self = Self {
            key: Some(ModelKey {
                digest: digest.to_owned(),
                model,
                selection: m["receptorScope"]["selection"].clone(),
                annotations: stamp.to_owned(),
                sites,
                links,
            }),
            changed: true,
            ..Self::default()
        };
        for (i, r) in list(&m["rows"]).iter().enumerate() {
            let Some(point) = site_xyz(m, "residue", i) else {
                continue;
            };
            let chain = r[0].as_str().unwrap_or("").to_string();
            let roles = &m["receptorScope"]["selection"]["roles"];
            if roles.is_object() && roles[chain.as_str()] != "retain" {
                continue;
            }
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
            if heavy <= 1 || c["name"] == "X5C" {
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
        self.regions = regions::Regions::build(m, &self.residues);
        self.use_components = !self.components.is_empty();
    }
    fn refresh(&mut self, query: &str) {
        if !self.changed && self.previous_query == query {
            return;
        }
        self.pending = None;
        self.regions.refresh(query, self.chain.as_deref());
        self.previous_query = query.to_owned();
        self.changed = false;
        let (primary, other) = if self.use_components {
            (&self.components, &self.residues)
        } else {
            (&self.residues, &self.components)
        };
        let filter = |entries: &[Entry]| {
            entries
                .iter()
                .enumerate()
                .filter_map(|(i, e)| {
                    (self.chain.as_ref().is_none_or(|c| c == &e.chain) && e.matches(query.trim()))
                        .then_some(i)
                })
                .collect::<Vec<_>>()
        };
        self.hits = filter(primary);
        self.other_hits = if query.trim().is_empty() {
            Vec::new()
        } else {
            filter(other)
        };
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
        let roles = self
            .key
            .as_ref()
            .and_then(|key| key.selection["roles"].as_object());
        match roles {
            Some(map) => format!(
                "Retained Cα atoms in box   {text} · {} chains excluded from model",
                map.values().filter(|v| **v == "exclude").count()
            ),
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
    ) -> Option<(Site, usize, Option<usize>)> {
        self.index(m);
        if self.pending.is_some() {
            return self.proposal(ui, m);
        }
        appearance::entry(
            ui,
            ui.available_width(),
            egui::TextEdit::singleline(query).char_limit(80),
            "Site name, β5, A:318 or ligand code",
            false,
        );
        if query.trim().is_empty() && !self.components.is_empty() && !self.residues.is_empty() {
            use crate::appearance::Pane;
            if let Some(mode) = appearance::views(
                ui,
                "anchor-source",
                "Browse",
                usize::from(self.use_components),
                &[
                    Pane::new(0, "Residues", "Search by residue, chain or range"),
                    Pane::new(1, "Components", "Excluded components by size"),
                ],
            ) {
                if self.use_components != (mode == 1) {
                    self.use_components = mode == 1;
                    self.changed = true;
                }
            }
        }
        if query.eq_ignore_ascii_case("THR1") {
            small(ui, "Numbering alone cannot identify a catalytic subunit.");
        }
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
            .filter(|id| self.chains.get(*id).is_some_and(|chain| chain.residues > 0))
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
        let key = query.trim();
        if self.changed || self.previous_query != *query {
            self.matched_chains = subunits::candidates(m, key);
            if let Some(id) = &self.chain {
                self.matched_chains.retain(|k, _| k == id);
            }
        }
        self.refresh(query);
        if self.region_controls(ui, m, key) {
            return None;
        }
        if !self.matched_chains.is_empty() {
            let mut action = None;
            let adduct = list(&m["components"]).iter().any(|c| c["name"] == "X5C");
            ui.strong(format!("Matching chains · {}", self.matched_chains.len()));
            egui::ScrollArea::vertical()
                .id_salt(("subunit_candidates", key))
                .max_height(184.)
                .show(ui, |ui| {
                    for (id, &i) in &self.matched_chains {
                        ui.push_id(id, |ui| {
                            ui.label(subunits::description(m, id));
                            ui.horizontal_wrapped(|ui| {
                                if ui.button("Browse residues").clicked() {
                                    action = Some((id.clone(), i, None));
                                }
                                let names = list(&m["labels"][i]);
                                if !adduct && names.first().is_some_and(|n| n == "THR") {
                                    if let Some(j) = names.iter().skip(1).position(|n| n == "OG1") {
                                        if ui
                                            .button(format!("Review Thr {} OG1", m["rows"][i][1]))
                                            .clicked()
                                        {
                                            action = Some((id.clone(), i, Some(j)));
                                        }
                                    }
                                }
                            });
                        });
                    }
                });
            if let Some((id, i, atom)) = action {
                self.preview = None;
                query.clear();
                self.filter_residues(id);
                self.refresh("");
                self.matched_chains.clear();
                if let Some(j) = atom {
                    self.stage_thr(m, i, j);
                }
                return None;
            }
        }
        let count = self.hits.len() + self.other_hits.len();
        if count == 0 && self.matched_chains.is_empty() && !self.regions.has_hits() {
            small(
                ui,
                if list(&m["fileSites"]).is_empty() && list(&m["uniProtMap"]).is_empty() {
                    "No named sites in this file. Check the chain, component or residue number."
                } else {
                    "No match in this selection. Check the chain filter or residue range."
                },
            );
        }
        if self.chain.is_some() || !query.is_empty() {
            ui.horizontal_wrapped(|ui| {
                if count > 0 {
                    small(ui, &format!("{count} anchors"));
                }
                if ui.button("Clear filters").clicked() {
                    self.chain = None;
                    query.clear();
                    self.preview = None;
                    self.changed = true;
                    self.matched_chains.clear();
                    self.refresh(query);
                }
            });
        }
        // Clear filters can change both lists in this same frame.
        let count = self.hits.len() + self.other_hits.len();
        if count > 0 {
            egui::ScrollArea::vertical()
                .id_salt((
                    "study sites",
                    self.use_components,
                    &self.chain,
                    &self.previous_query,
                ))
                .max_height(145.)
                .show_rows(ui, 29., count, |ui, range| {
                    for n in range {
                        let primary = n < self.hits.len();
                        let component = self.use_components == primary;
                        let k = if primary {
                            self.hits[n]
                        } else {
                            self.other_hits[n - self.hits.len()]
                        };
                        let (kind, e) = if component {
                            ("component", &self.components[k])
                        } else {
                            ("residue", &self.residues[k])
                        };
                        let btn = egui::Button::new(&e.label)
                            .selected(
                                (site == kind || (site == "atom" && !component))
                                    && anchor == Some(e.index),
                            )
                            .corner_radius(appearance::CONTROL_RADIUS)
                            .stroke(egui::Stroke::NONE)
                            .truncate();
                        if ui
                            .add_sized([ui.available_width(), 29.], btn)
                            .on_hover_text(format!("Review {}", e.label))
                            .clicked()
                        {
                            self.propose((kind, e.index, None), false, false);
                        }
                    }
                });
        }
        None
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
    pub(crate) fn previewing_center(&self) -> bool {
        self.page == 2 && self.protocol.has_proposal()
    }
    pub(crate) fn displayed_box(&self, jobs: &Jobs) -> Option<([f32; 3], f32)> {
        if self.previewing_center() {
            let finder = &self.protocol.finder;
            let (center, span) = finder.source()?.bounds(&jobs.custom)?;
            let settings = if finder.suggested_fit {
                box_tools::BoxTools::default()
            } else {
                self.box_tools
            };
            return Some((center, settings.preview_side(span, jobs.size)?));
        }
        (self.page == 3
            || self
                .box_tools
                .ready(&self.protocol, &jobs.custom, jobs.center))
        .then_some((jobs.center, jobs.size))
    }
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
    // Used solely by the isolated window check. No worker, real study or file dialog.
    pub(crate) fn capture_site_step(&mut self, step: usize) {
        if step == 0 {
            let mut record: J = serde_json::from_str(include_str!(
                "../../../../examples/tutorial/04-saved-study.json"
            ))
            .unwrap();
            let mut model = record["model"].take();
            model["action"] = json!("structure");
            model["receptorScope"] = json!({"selection":{"roles":{"A":"retain"}}});
            self.custom = Some(Arc::new(Protein::read(&model["rows"], &model["ranges"])));
            self.jobs.custom = model;
            self.study = Wizard::default();
            self.study.page = 2;
            self.study.box_visible = true;
            self.study.protocol.query = if std::env::args_os().any(|x| x == "--region-flow") {
                self.jobs.custom["source"] = json!("pdb");
                self.jobs.custom["fileSites"] = json!([{
                    "id":"D1", "description":"Synthetic ATP binding site", "evidence":"AUTHOR",
                    "members":[{"chain":"A","number":2,"name":"GLY"},{"issue":"Excluded component"}]
                }]);
                "ATP pocket".into()
            } else {
                "A:1–2".into()
            };
            self.jobs.center = [0.; 3];
            self.jobs.size = 20.;
            self.v.style = 0;
            self.v.reset();
            self.v.revision += 1;
            assert!(self.study.displayed_box(&self.jobs).is_none());
        } else if step == 1 {
            self.anchor_site("residue", 0);
            self.study.protocol.finder.index(&self.jobs.custom);
            if std::env::args_os().any(|x| x == "--region-flow") {
                let f = &mut self.study.protocol.finder;
                f.refresh("ATP pocket");
                assert!(f.offer_member(&self.jobs.custom, 0, 1));
                assert!(f.regions.valid(1, &self.jobs.custom));
            }
            self.study
                .protocol
                .finder
                .propose(("atom", 1, Some(3)), false, false);
            let shown = self.study.displayed_box(&self.jobs).unwrap();
            assert_ne!(shown.0, self.jobs.center);
            assert!(!self.study.box_tools.ready(
                &self.study.protocol,
                &self.jobs.custom,
                self.jobs.center
            ));
        } else {
            let preview = self.study.displayed_box(&self.jobs).unwrap();
            self.commit_proposal("atom", 1, Some(3));
            assert_eq!(preview, (self.jobs.center, self.jobs.size));
            let payload = self.study.payload(&self.jobs, "study_review");
            assert_eq!(payload["anchor"], 1);
            assert_eq!(payload["atomIndex"], 3);
            assert_eq!(payload["confirmed"], false);
            assert!(self.study.box_tools.ready(
                &self.study.protocol,
                &self.jobs.custom,
                self.jobs.center
            ));
        }
    }
    pub(in crate::study) fn leave_chain_preview(&mut self) {
        if self.study.protocol.finder.preview.take().is_some() {
            self.v.revision += 1;
            self.v.full = false;
        }
    }
    pub(crate) fn anchor_site(&mut self, site: Site, i: usize) {
        let Some(center) = site_xyz(&self.jobs.custom, site, i) else {
            return;
        };
        self.apply_center(site, Some(i), center);
    }
    pub(in crate::study) fn apply_center(
        &mut self,
        site: Site,
        index: Option<usize>,
        center: [f32; 3],
    ) {
        #[cfg(target_os = "macos")]
        if site != "cavity" {
            self.study.clear_site_marker();
        }
        self.study.protocol.clear_proposal();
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
    fn commit_proposal(&mut self, kind: Site, i: usize, atom: Option<usize>) {
        let source = box_tools::Source::from_site(kind, Some(i), atom);
        if let Some((xyz, _)) = source.and_then(|s| s.bounds(&self.jobs.custom)) {
            if self.study.protocol.finder.suggested_fit {
                self.study.box_tools = Default::default();
            }
            self.apply_center(kind, Some(i), xyz);
            if atom.is_some() {
                self.select_box_source(kind, Some(i), atom);
            }
        }
    }
    pub(in crate::study) fn site_controls(&mut self, ui: &mut Ui) {
        let m = &self.jobs.custom;
        let p = &mut self.study.protocol;
        let previous = p.finder.pending;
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
        if let Some((kind, i, atom)) = chosen {
            self.commit_proposal(kind, i, atom);
        } else if previous != p.finder.pending {
            // Focus the proposal without writing it into jobs or the recovery snapshot.
            self.leave_chain_preview();
            #[cfg(target_os = "macos")]
            self.study.clear_site_marker();
            self.v.focus_residue();
            self.v.pivot = None;
            self.v.full = false;
            self.v.camera.zoom = 1.;
            self.v.camera.pan = egui::Vec2::ZERO;
            ui.ctx().request_repaint();
        }
        if self.study.previewing_center() {
            match self.study.displayed_box(&self.jobs) {
                Some((center, side)) => {
                    small(ui, &format!("Preview · {side:.1} Å side"));
                    small(ui, &self.study.protocol.finder.chain_summary(center, side));
                }
                None => small(
                    ui,
                    "Box preview unavailable. Verify site and padding before review.",
                ),
            }
        }
    }
    pub(in crate::study) fn current_site(&mut self, ui: &mut Ui) {
        self.study.protocol.finder.index(&self.jobs.custom);
        let p = &self.study.protocol;
        let m = &self.jobs.custom;
        let active = &self.study.box_tools;
        if p.has_proposal() {
            ui.separator();
        }
        if !active.applied(p, m, self.jobs.center) {
            small(ui, "No applied center");
            return;
        }
        let label = box_tools::Source::from_site(p.site, p.anchor, p.atom)
            .map(|s| s.label(m))
            .unwrap_or_else(|| site_name(m, p.site, p.anchor));
        ui.strong(format!("Applied · {label}"));
        let [x, y, z] = self.jobs.center;
        ui.label(format!("{x:.2}   {y:.2}   {z:.2} Å"));
        if !p.has_proposal() {
            small(
                ui,
                &p.finder.chain_summary(self.jobs.center, self.jobs.size),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub(super) fn model() -> J {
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
        let mut scoped = m.clone();
        scoped["receptorScope"] = J::Null;
        f.index(&scoped);
        assert!(f.chain_summary([0.; 3], 20.).contains("roles unverified"));
        scoped["receptorScope"] = json!({"selection":{"roles":{"A":"retain","a":"exclude"}}});
        f.index(&scoped);
        let coverage = f.chain_summary([0.; 3], 20.);
        assert!(coverage.contains("A (1)") && !coverage.contains("a (1)"));
        assert_eq!(f.residues.len(), 1);
        scoped["receptorScope"]["selection"]["roles"] = json!({"A":"exclude","a":"retain"});
        f.index(&scoped);
        assert_eq!(f.residues[0].index, 1);
    }
    #[test]
    fn thr_proposal_does_not_commit_an_inferred_atom() {
        let mut m = model();
        for i in 0..2 {
            m["labels"][i][0] = json!("THR");
            m["labels"][i][4] = json!("OG1");
        }
        let mut p = Protocol::default();
        let mut ui = crate::ui_test::Panel::new(298.);
        let mut selected = None;
        for action in ["Cancel", "Apply center"] {
            p.review_thr(&m, 1, 3);
            assert_eq!(p.finder.pending, Some(("atom", 1, Some(3))));
            assert_eq!(p.anchor, None);
            ui.click(action, |ui| {
                selected = p
                    .finder
                    .show(ui, &m, &mut p.query, p.site, p.anchor)
                    .or(selected);
            });
            assert!(p.finder.pending.is_none());
            assert_eq!(
                selected,
                if action == "Cancel" {
                    None
                } else {
                    Some(("atom", 1, Some(3)))
                }
            );
        }
        p.review_thr(&m, 1, 3);
        p.focus_chain(&m, "A".into());
        p.finder.refresh("");
        assert!(p.finder.pending.is_none());
        p.review_thr(&m, 1, 2);
        assert!(p.finder.pending.is_none());
    }
    #[test]
    fn typed_search_covers_both_kinds_and_selects_the_exact_retained_copy() {
        let mut m = model();
        let mut f = Finder::default();
        f.index(&m);
        f.refresh("ASP1");
        assert!(f.hits.is_empty() && f.other_hits == [1]);
        f.use_components = false;
        f.refresh("EX2");
        assert!(f.hits.is_empty() && f.other_hits == [0]);
        for (i, id) in ["L", "Z"].iter().enumerate() {
            m["rows"][i][0] = json!(id);
            m["labels"][i][0] = json!("THR");
            m["labels"][i][4] = json!("OG1");
        }
        m["chainAnnotations"] = json!({"L":{"name":"beta 5"},"Z":{"name":"beta 5"}});
        m["receptorScope"] = json!({"selection":{"roles":{"L":"retain","Z":"retain"}}});
        let mut jobs = Jobs::default();
        jobs.custom = m;
        let mut w = Wizard::default();
        w.page = 2;
        w.protocol.query = "chain:Z".into();
        let mut panel = crate::ui_test::Panel::new(285.);
        let mut result = None;
        let draw = |ui: &mut Ui, w: &mut Wizard| {
            let p = &mut w.protocol;
            p.finder
                .show(ui, &jobs.custom, &mut p.query, p.site, p.anchor)
        };
        let original = jobs.center;
        assert!(w.displayed_box(&jobs).is_none());
        panel.click("Review Thr 1 OG1", |ui| assert!(draw(ui, &mut w).is_none()));
        let expected = box_tools::Source::Atom(1, 3)
            .bounds(&jobs.custom)
            .unwrap()
            .0;
        assert_eq!(w.displayed_box(&jobs), Some((expected, 12.)));
        assert_eq!(jobs.center, original);
        assert_eq!(w.protocol.anchor, None);
        panel.click("Apply center", |ui| result = draw(ui, &mut w).or(result));
        assert_eq!(result, Some(("atom", 1, Some(3))));
        w.protocol.review_thr(&jobs.custom, 1, 3);
        jobs.custom["receptorScope"]["selection"]["roles"]["Z"] = json!("exclude");
        assert_eq!(w.displayed_box(&jobs), None);
        w.protocol.finder.index(&jobs.custom);
        assert!(!w.protocol.has_proposal());
    }
    #[test]
    fn clearing_a_mixed_search_reindexes_before_drawing() {
        for components in [true, false] {
            let mut m = model();
            if components {
                m["components"][3]["heavy"] = json!(1);
            } else {
                m["rows"].as_array_mut().unwrap().truncate(1);
                m["components"][3]["insertion"] = json!("");
            }
            let mut f = Finder::default();
            f.index(&m);
            f.use_components = components;
            let mut q = if components { "1" } else { "6" }.to_owned();
            let mut panel = crate::ui_test::Panel::new(283.);
            panel.click("Clear filters", |ui| {
                assert_eq!(f.show(ui, &m, &mut q, "residue", Some(0)), None);
            });
            assert!(q.is_empty() && f.pending.is_none());
            assert_eq!((f.hits.len(), f.other_hits.len()), (1, 0));
        }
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
        assert_eq!(n, list(&m["rows"][1][2]).len());
        let mut selected = None;
        p.click("a ASP 1", |ui| {
            selected = f.show(ui, &m, &mut q, "model", None).or(selected);
        });
        assert_eq!(selected, None);
        p.click("Apply center", |ui| {
            selected = f.show(ui, &m, &mut q, "model", None).or(selected);
        });
        assert_eq!(selected, Some(("residue", 1, None)));
        assert!(f.pending.is_none());
        assert!(f.residues[1].matches("a:1–10"));
        assert!(!f.residues[1].matches("A:1-10"));
        assert!(!f.residues[1].matches("a:10-1"));
        p.click("Back to box", |ui| {
            f.show(ui, &m, &mut q, "model", None);
        });
        assert!(f.preview.is_none());
        assert_eq!(m, original);
        f.index(&json!({"sha256":"new","rows":[]}));
        assert!(f.residues.is_empty() && f.chain.is_none());
    }
}
