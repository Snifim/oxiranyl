//! File annotations are search hints. Only an exact retained residue can become a proposal.
use super::*;
use std::collections::BTreeSet;

#[derive(Default)]
pub(super) struct Regions {
    items: Vec<Region>,
    file_count: usize,
    matches: Vec<usize>,
    lines: Vec<(usize, Line)>,
    page: usize,
    pub(super) proposed: Option<(usize, usize)>,
    imported: Option<String>,
    accessions: String,
}

const PAGE_SIZE: usize = 20;
enum Line {
    Anchor(usize),
    Note(String),
}

struct Region {
    id: String,
    name: String,
    origin: String,
    members: Vec<Member>,
    missing: BTreeMap<String, usize>,
    chains: BTreeSet<String>,
}

struct Member {
    row: usize,
    chain: String,
    number: i64,
    name: String,
    label: String,
}

impl Member {
    fn current(&self, model: &J) -> bool {
        let row = &model["rows"][self.row];
        let roles = &model["receptorScope"]["selection"]["roles"];
        row[0] == self.chain
            && row[1] == self.number
            && model["labels"][self.row][0] == self.name
            && (!roles.is_object() || roles[&self.chain] == "retain")
    }
}

type Index = BTreeMap<(String, i64, String), usize>;

fn index(model: &J, residues: &[Entry]) -> Index {
    let mut map = Index::new();
    for e in residues {
        if let Some(n) = model["rows"][e.index][1].as_i64() {
            let key = (e.chain.clone(), n, e.code.clone());
            // Duplicated identities must never be resolved by list order.
            map.entry(key)
                .and_modify(|v| *v = usize::MAX)
                .or_insert(e.index);
        }
    }
    map
}

fn words(s: &str) -> Vec<String> {
    s.split(|c: char| !c.is_alphanumeric())
        .filter(|s| !s.is_empty())
        .map(|s| match s.to_ascii_lowercase().as_str() {
            "pocket" => "site".to_owned(),
            other => other.to_owned(),
        })
        .collect()
}

impl Region {
    fn new(id: String, name: String, origin: String) -> Self {
        Self {
            id,
            name,
            origin,
            members: Vec::new(),
            missing: BTreeMap::new(),
            chains: BTreeSet::new(),
        }
    }
    fn matches(&self, q: &str, chain: Option<&str>) -> bool {
        if chain.is_some_and(|id| !self.chains.contains(id)) {
            return false;
        }
        if q.is_empty() || q.eq_ignore_ascii_case("sites") || self.id.eq_ignore_ascii_case(q) {
            return true;
        }
        let tokens = words(q);
        let name = words(&self.name);
        !tokens.is_empty() && tokens.iter().all(|w| name.contains(w))
    }
    fn add(&mut self, model: &J, rows: &Index, chain: &str, number: i64, name: &str, label: &str) {
        self.chains.insert(chain.into());
        let key = (chain.to_owned(), number, name.to_owned());
        let row = rows.get(&key).copied().unwrap_or(usize::MAX);
        let member = Member {
            row,
            chain: key.0,
            number,
            name: key.2,
            label: label.into(),
        };
        if row != usize::MAX && member.current(model) {
            self.members.push(member);
        } else {
            let why = if model["receptorScope"]["selection"]["roles"][chain] == "exclude" {
                "Excluded chain"
            } else {
                "Unavailable residue"
            };
            *self
                .missing
                .entry(format!("{why} · {} {name} {number}", display_chain(chain)))
                .or_default() += 1;
        }
    }
    fn heading(&self, ui: &mut Ui) {
        ui.label(&self.name);
        small(ui, &format!("{} · {}", self.origin, self.id));
    }
}

impl Regions {
    pub(super) fn build(model: &J, residues: &[Entry]) -> Self {
        let mut regions = Self::default();
        let acc = list(&model["uniProtMap"])
            .iter()
            .filter_map(|r| r[3].as_str())
            .collect::<BTreeSet<_>>();
        regions.accessions = acc.into_iter().collect::<Vec<_>>().join(", ");
        if list(&model["fileSites"]).is_empty() {
            return regions;
        }
        let rows = index(model, residues);
        let source = if model["source"] == "pdb" {
            "PDB"
        } else {
            "mmCIF"
        };
        for value in list(&model["fileSites"]) {
            let Some(id) = value["id"].as_str() else {
                continue;
            };
            let title = value["description"]
                .as_str()
                .filter(|s| !s.is_empty())
                .unwrap_or("Unnamed site");
            let evidence = match value["evidence"].as_str() {
                Some("AUTHOR") => "author annotation",
                Some("SOFTWARE") => "software assignment",
                _ => "origin unspecified",
            };
            let mut region = Region::new(id.into(), title.into(), format!("{source} · {evidence}"));
            for m in list(&value["members"]) {
                if let (Some(c), Some(n), Some(code)) = (
                    m["chain"].as_str(),
                    m["number"].as_i64(),
                    m["name"].as_str(),
                ) {
                    let label = m["label"]
                        .as_str()
                        .map(|s| format!("Label {s}"))
                        .unwrap_or_default();
                    region.add(model, &rows, c, n, code, &label);
                } else {
                    if let Some(c) = m["sourceChain"].as_str() {
                        region.chains.insert(c.into());
                    }
                    *region
                        .missing
                        .entry(m["issue"].as_str().unwrap_or("Unmapped").into())
                        .or_default() += 1;
                }
            }
            regions.items.push(region);
        }
        regions.file_count = regions.items.len();
        regions
    }

    pub(super) fn refresh(&mut self, query: &str, chain: Option<&str>) {
        self.proposed = None;
        self.matches = self
            .items
            .iter()
            .enumerate()
            .filter_map(|(k, r)| r.matches(query.trim(), chain).then_some(k))
            .collect();
        self.page = 0;
        self.lines.clear();
        // Bound per-frame layout even for annotations spanning entire domains.
        for &k in &self.matches {
            let item = &self.items[k];
            let mut hidden = 0;
            for (i, r) in item.members.iter().enumerate() {
                if chain.is_some_and(|id| id != r.chain) {
                    hidden += 1;
                } else {
                    self.lines.push((k, Line::Anchor(i)));
                }
            }
            for (reason, n) in &item.missing {
                self.lines.push((k, Line::Note(format!("{reason} · {n}"))));
            }
            if hidden > 0 {
                self.lines
                    .push((k, Line::Note(format!("{hidden} on other chains"))));
            }
        }
    }

    pub(super) fn has_hits(&self) -> bool {
        !self.matches.is_empty()
    }

    fn member(&self, site: usize, row: usize, model: &J) -> Option<&Member> {
        self.items
            .get(site)?
            .members
            .iter()
            .find(|r| r.row == row && r.current(model))
    }

    pub(super) fn valid(&self, row: usize, model: &J) -> bool {
        self.proposed
            .is_none_or(|(s, i)| i == row && self.member(s, i, model).is_some())
    }

    pub(super) fn context(&self, ui: &mut Ui) {
        if let Some((s, _)) = self.proposed {
            self.items[s].heading(ui);
        }
    }

    fn panel(
        &mut self,
        ui: &mut Ui,
        query: &str,
        chain: Option<&str>,
        m: &J,
    ) -> Option<(usize, usize)> {
        if !self.has_hits() {
            return None;
        }
        let mut pick = None;
        let total = self.matches.len();
        egui::CollapsingHeader::new(format!("Named regions · {total}"))
            .id_salt(("regions", query.trim().is_empty(), chain))
            .default_open(!query.trim().is_empty())
            .show(ui, |ui| {
                let pages = self.lines.len().div_ceil(PAGE_SIZE);
                if pages > 1 {
                    ui.horizontal_wrapped(|ui| {
                        if ui
                            .add_enabled(self.page > 0, egui::Button::new("Previous"))
                            .clicked()
                        {
                            self.page -= 1;
                        }
                        ui.label(format!("{} / {pages}", self.page + 1));
                        if ui
                            .add_enabled(self.page + 1 < pages, egui::Button::new("Next"))
                            .clicked()
                        {
                            self.page += 1;
                        }
                    });
                }
                egui::ScrollArea::vertical()
                    .id_salt(("site matches", query, chain, self.page))
                    .max_height(218.)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        let mut previous = None;
                        for (k, line) in self
                            .lines
                            .iter()
                            .skip(self.page * PAGE_SIZE)
                            .take(PAGE_SIZE)
                        {
                            let k = *k;
                            let item = &self.items[k];
                            if previous != Some(k) {
                                if previous.is_some() {
                                    ui.separator();
                                }
                                item.heading(ui);
                                previous = Some(k);
                            }
                            match line {
                                Line::Note(note) => small(ui, note),
                                Line::Anchor(i) => {
                                    let r = &item.members[*i];
                                    let title = format!("Review {}", residue_label(m, r.row));
                                    ui.push_id((k, r.row), |ui| {
                                        if ui.button(title).clicked() {
                                            pick = Some((k, r.row));
                                        }
                                        if !r.label.is_empty() {
                                            small(ui, &r.label);
                                        }
                                    });
                                }
                            }
                        }
                    });
            });
        pick
    }
}

impl Finder {
    pub(super) fn offer_member(&mut self, m: &J, site: usize, row: usize) -> bool {
        if !self.regions.matches.contains(&site)
            || !self
                .regions
                .member(site, row, m)
                .is_some_and(|r| self.chain.as_ref().is_none_or(|c| c == &r.chain))
        {
            return false;
        }
        self.preview = None;
        self.propose(("residue", row, None), false, false);
        self.regions.proposed = Some((site, row));
        true
    }

    pub(super) fn region_controls(&mut self, ui: &mut Ui, m: &J, q: &str) -> bool {
        for key in ["siteNotice", "mapNotice"] {
            if let Some(msg) = m[key].as_str() {
                small(ui, msg);
            }
        }
        if let Some((s, row)) = self.regions.panel(ui, q, self.chain.as_deref(), m) {
            return self.offer_member(m, s, row);
        }
        if !list(&m["uniProtMap"]).is_empty() {
            if let Some(info) = &self.regions.imported {
                small(ui, info);
                if ui.button("Remove UniProt features").clicked() {
                    self.regions.items.truncate(self.regions.file_count);
                    self.regions.imported = None;
                    self.regions.refresh(q, self.chain.as_deref());
                }
            } else {
                small(ui, &format!("SIFTS · {}", self.regions.accessions));
                if !ui.button("Load UniProt features…").clicked() {
                    return false;
                }
                let key = self.key.clone();
                pick(&["json"], 4_000_000, move |app, choice| {
                    let model = &app.jobs.custom;
                    let finder = &mut app.study.protocol.finder;
                    finder.index(model);
                    let result = choice.and_then(|(_, text)| {
                        if key != finder.key
                            || key.is_none()
                            || finder.pending.is_some()
                            || finder.regions.imported.is_some()
                        {
                            return Err("Selection changed. Reopen the feature record.".into());
                        }
                        finder.import_features(model, &text)
                    });
                    if let Err(err) = result {
                        app.study.error = err;
                    }
                });
            }
        }
        false
    }
}

// Only exact, localized sequence features can supply member rows. A domain name
// or a segment start alone never implies the positions of its active residues.
#[derive(serde::Deserialize)]
struct EntryRecord {
    #[serde(rename = "primaryAccession")]
    accession: String,
    sequence: Sequence,
    features: Vec<Feature>,
}
#[derive(serde::Deserialize)]
struct Sequence {
    value: String,
}
#[derive(serde::Deserialize)]
struct Feature {
    #[serde(rename = "type")]
    kind: String,
    #[serde(default)]
    description: String,
    ligand: Option<Ligand>,
    location: Option<Location>,
    #[serde(default)]
    evidences: Vec<Evidence>,
}
#[derive(serde::Deserialize)]
struct Evidence {
    #[serde(rename = "evidenceCode")]
    code: String,
}
#[derive(serde::Deserialize)]
struct Ligand {
    name: String,
}
#[derive(serde::Deserialize)]
struct Location {
    sequence: Option<String>,
    start: Option<Position>,
    end: Option<Position>,
}
#[derive(serde::Deserialize)]
struct Position {
    modifier: String,
    value: Option<usize>,
}

impl Feature {
    fn span(&self, length: usize) -> Option<(usize, usize)> {
        if !matches!(
            self.kind.as_str(),
            "Active site" | "Binding site" | "Site" | "DNA binding" | "Motif" | "Domain" | "Region"
        ) {
            return None;
        }
        let loc = self.location.as_ref()?;
        let (a, b) = (loc.start.as_ref()?, loc.end.as_ref()?);
        let (start, end) = (a.value?, b.value?);
        (loc.sequence.is_none()
            && a.modifier == "EXACT"
            && b.modifier == "EXACT"
            && start > 0
            && start <= end
            && end <= length)
            .then_some((start, end))
    }
}

impl Finder {
    fn import_features(&mut self, model: &J, text: &str) -> Result<(), String> {
        let input: EntryRecord = serde_json::from_str(text)
            .map_err(|_| "Choose a single UniProtKB JSON entry with sequence and features.")?;
        let seq = input.sequence.value.as_bytes();
        let acc = input.accession;
        if acc.is_empty() || !seq.iter().all(u8::is_ascii_uppercase) || seq.is_empty() {
            return Err("Invalid UniProt sequence or accession.".into());
        }
        let mut copies = BTreeMap::<&str, BTreeMap<usize, (i64, &str)>>::new();
        let mut identifiers = BTreeSet::new();
        for link in list(&model["uniProtMap"]) {
            if link[3] != acc {
                continue;
            }
            let (Some(chain), Some(number), Some(code), Some(n), Some(aa)) = (
                link[0].as_str(),
                link[1].as_i64(),
                link[2].as_str(),
                link[4].as_u64(),
                link[5].as_str(),
            ) else {
                return Err("Invalid SIFTS row.".into());
            };
            let pos = n as usize;
            if !identifiers.insert((chain, number))
                || pos == 0
                || pos > seq.len()
                || seq[pos - 1..pos] != *aa.as_bytes()
                || copies
                    .entry(chain)
                    .or_default()
                    .insert(pos, (number, code))
                    .is_some()
            {
                return Err(
                    "Ambiguous mapping or sequence mismatch. Check the accession and isoform."
                        .into(),
                );
            }
        }
        if copies.is_empty() {
            return Err("This accession has no verified residue map in the current model.".into());
        }
        let rows = index(model, &self.residues);
        let mut features = Vec::new();
        let mut size = 0usize;
        let mut mapped = 0;
        let mut scans = 0;
        for f in &input.features {
            let Some((a, b)) = f.span(seq.len()) else {
                continue;
            };
            let ligand = f.ligand.as_ref().map(|l| l.name.as_str()).unwrap_or("");
            let name = [&f.kind, ligand, &f.description]
                .into_iter()
                .flat_map(str::split_whitespace)
                .collect::<Vec<_>>()
                .join(" ");
            let codes = f
                .evidences
                .iter()
                .map(|e| e.code.as_str())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>()
                .join(", ");
            if name.len() > 420 || codes.len() > 180 {
                continue;
            }
            let evidence = if codes.is_empty() {
                "evidence unspecified"
            } else {
                codes.as_str()
            };
            let span = if a == b {
                a.to_string()
            } else {
                format!("{a}–{b}")
            };
            let mut used = false;
            for (chain, positions) in &copies {
                scans += 1;
                if scans > 60_000 {
                    return Err("Too many feature and chain combinations.".into());
                }
                let mut selected = positions.range(a..=b).peekable();
                if selected.peek().is_none() {
                    continue;
                }
                let mut region = Region::new(
                    format!("{acc} {span} · chain {}", display_chain(chain)),
                    name.clone(),
                    format!("UniProt · {evidence}"),
                );
                let mut count = 0;
                for (n, (number, code)) in selected {
                    size += 1;
                    if size > 8192 {
                        return Err("Too many feature matches to review in this model.".into());
                    }
                    region.add(model, &rows, chain, *number, code, &format!("UniProt {n}"));
                    count += 1;
                }
                if region.members.is_empty() {
                    continue;
                }
                if count < b - a + 1 {
                    region
                        .missing
                        .insert("Unmapped positions".into(), b - a + 1 - count);
                }
                if features.len() >= 512 {
                    return Err("Too many feature matches to review in this model.".into());
                }
                features.push(region);
                used = true;
            }
            if used {
                mapped += 1;
            }
        }
        if mapped == 0 {
            return Err("No exact supported features map to retained residues.".into());
        }
        let mut note = format!("{acc} · {mapped}/{} features mapped", input.features.len());
        #[cfg(target_os = "macos")]
        note.push_str(&format!(
            " · file {}",
            &crate::document::source_hash(text)[..12]
        ));
        self.regions.items.truncate(self.regions.file_count);
        self.regions.items.extend(features);
        self.regions.imported = Some(note);
        self.changed = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn model() -> J {
        let mut m = super::super::tests::model();
        m["source"] = json!("pdb");
        m["receptorScope"] = json!({"selection":{"roles":{"A":"retain","a":"exclude"}}});
        m["fileSites"] = json!([
            {"id":"AC1","description":"ATP binding site","evidence":"SOFTWARE",
             "members":[{"chain":"A","number":1,"name":"GLY"},{"issue":"Symmetry copy"},
                        {"chain":"a","number":1,"name":"ASP"}]},
            {"id":"AC2","description":"inactive site","evidence":"AUTHOR",
             "members":[{"chain":"A","number":1,"name":"ASP"}]}]);
        m
    }
    fn record() -> J {
        json!({"primaryAccession":"P12345","sequence":{"value":"AGD"},
               "features":[{"type":"Binding site","ligand":{"name":"ATP"},
                 "location":{"start":{"value":2,"modifier":"EXACT"},"end":{"value":3,"modifier":"EXACT"}},
                 "evidences":[{"evidenceCode":"ECO:0000269"}]}]})
    }
    #[test]
    fn name_is_not_identity_or_permission_to_apply() {
        let mut f = Finder::default();
        let mut m = model();
        f.index(&m);
        for query in ["active site", "kinase", "at", "ATPase"] {
            f.refresh(query);
            assert!(!f.regions.has_hits());
        }
        f.refresh("ac1");
        assert_eq!(f.regions.matches, [0]);
        assert_eq!(f.regions.items[0].missing.len(), 2);
        assert!(!f.offer_member(&m, 0, 1));
        assert!(!f.offer_member(&m, 1, 0));
        assert!(f.offer_member(&m, 0, 0));
        f.propose(("atom", 0, Some(3)), false, false);
        assert_eq!(f.regions.proposed, Some((0, 0)));
        assert!(f.regions.valid(0, &m));
        m["labels"][0][0] = json!("SER");
        assert!(!f.regions.valid(0, &m));
        m["receptorScope"]["selection"]["roles"] = json!({"A":"exclude","a":"retain"});
        f.index(&m);
        assert!(f.pending.is_none());
        f.refresh("ATP pocket");
        assert!(!f.offer_member(&m, 0, 0));
        assert!(f.offer_member(&m, 0, 1));
        m["modelIndex"] = json!(2);
        f.index(&m);
        assert!(f.pending.is_none() && f.regions.proposed.is_none());
    }

    #[test]
    fn local_entry_requires_observed_correspondence_and_exact_position() {
        let mut m = model();
        let mut f = Finder::default();
        let input = record();
        f.index(&m);
        assert!(f.import_features(&m, &input.to_string()).is_err());
        m["uniProtMap"] = json!([
            ["A", 1, "GLY", "P12345", 2, "G"],
            ["a", 1, "ASP", "P12345", 3, "D"]
        ]);
        for (path, value) in [
            ("/primaryAccession", json!("P12345-2")),
            ("/features/0/location/start/modifier", json!("UNKNOWN")),
            ("/features/0/location/end/value", json!(300)),
            ("/sequence/value", json!("AAD")),
            ("/features/0/type", json!("Chain")),
        ] {
            let mut bad = input.clone();
            *bad.pointer_mut(path).unwrap() = value;
            assert!(f.import_features(&m, &bad.to_string()).is_err());
            assert!(f.regions.imported.is_none());
        }
        let mut alt = input.clone();
        alt["features"][0]["location"]["sequence"] = json!("P12345-2");
        assert!(f.import_features(&m, &alt.to_string()).is_err());
        f.import_features(&m, &input.to_string()).unwrap();
        f.refresh("ATP-binding pocket");
        assert_eq!(f.regions.matches, [0, 2]);
        let hit = &f.regions.items[2];
        assert_eq!(hit.members.len(), 1);
        assert_eq!(hit.missing["Unmapped positions"], 1);
        assert!(hit.origin.contains("ECO:0000269"));
        assert!(!f.offer_member(&m, 2, 1));
        assert!(f.offer_member(&m, 2, 0));
        m["sha256"] = json!("other");
        f.index(&m);
        assert!(f.regions.imported.is_none() && f.pending.is_none());
    }

    #[test]
    fn mapping_conflicts_and_excluded_work_are_bounded() {
        let mut m = model();
        let mut f = Finder::default();
        f.index(&m);
        f.filter_residues("A".into());
        f.refresh("AC2");
        assert_eq!(f.regions.matches, [1]);
        assert!(!f.offer_member(&m, 1, 0));
        f.refresh("ATP");
        assert!(f.offer_member(&m, 0, 0));
        m["fileSites"] = J::Null;
        f.index(&m);
        assert!(f.pending.is_none() && f.regions.items.is_empty());
        let mut input = record();
        input["sequence"]["value"] = json!("GGD");
        m["uniProtMap"] = json!([
            ["A", 1, "GLY", "P12345", 1, "G"],
            ["A", 1, "GLY", "P12345", 2, "G"]
        ]);
        assert!(f.import_features(&m, &input.to_string()).is_err());
        m["uniProtMap"] = json!([["a", 1, "ASP", "P12345", 3, "D"]]);
        input["features"] = J::Array(vec![input["features"][0].clone(); 8193]);
        assert!(f
            .import_features(&m, &input.to_string())
            .unwrap_err()
            .contains("Too many"));
        assert!(f.regions.imported.is_none());
    }

    #[test]
    fn long_results_keep_their_source_and_reset_on_filter_change() {
        let mut m = model();
        let mut f = Finder::default();
        m["fileSites"] = J::Array(
            (0..45)
                .map(|i| {
                    json!({"id":format!("P{i}"), "description":"active site",
            "members":[{"chain":"A","number":1,"name":"GLY"}]})
                })
                .collect(),
        );
        f.index(&m);
        f.refresh("active");
        assert_eq!(f.regions.lines.len(), 45);
        let mut panel = crate::ui_test::Panel::new(280.);
        panel.click("Next", |ui| {
            f.regions.panel(ui, "active", None, &m);
        });
        assert_eq!(f.regions.page, 1);
        assert_eq!(f.regions.lines[PAGE_SIZE].0, 20);
        f.refresh("P24");
        assert_eq!(f.regions.page, 0);
        assert!(f.offer_member(&m, 24, 0));
        assert_eq!(f.regions.proposed, Some((24, 0)));
    }

    #[test]
    fn narrow_selector_previews_an_exact_member_and_cancels_cleanly() {
        let m = model();
        let mut panel = crate::ui_test::Panel::new(280.);
        panel.scale(1.15);
        let mut f = Finder::default();
        let mut query = "ATP pocket".to_owned();
        let mut selected = None;
        let mut draw = |ui: &mut Ui| {
            selected = f.show(ui, &m, &mut query, "manual", None).or(selected);
        };
        panel.show(&mut draw);
        assert!(!panel
            .labels
            .iter()
            .any(|(s, _, _)| s.starts_with("No match") || s == "Review a ASP 1"));
        panel.click("Review A GLY 1", &mut draw);
        panel.show(&mut draw);
        panel.label("Proposed center");
        panel.label("ATP binding site");
        panel.click("Cancel", &mut draw);
        panel.click("Review A GLY 1", &mut draw);
        panel.click("Apply center", &mut draw);
        assert_eq!(selected, Some(("residue", 0, None)));
        assert!(f.pending.is_none());
    }
}
