//! Preview hints from source metadata. A chain filter never edits the receptor.
use super::*;
use std::collections::BTreeMap;

fn words(s: &str) -> String {
    s.to_lowercase()
        .replace('β', "beta")
        .split(|c: char| !c.is_alphanumeric())
        .filter(|s| !s.is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}
pub(super) fn matches(id: &str, annotation: &J, q: &str) -> bool {
    let q = q.trim();
    if q.is_empty() {
        return true;
    }
    if let Some(name) = q.strip_prefix("chain:").or_else(||q.strip_prefix("chain ")).or_else(||q.strip_prefix("Chain ")) {
        return id == name.trim();
    }
    let text = words(annotation["name"].as_str().unwrap_or_default());
    let query = words(q);
    if matches!(query.as_str(), "b5" | "β5" | "beta5" | "beta 5" | "b 5") {
        let desc = format!(" {text} ");
        return [
            " beta 5 ",
            " beta5 ",
            " beta type 5 ",
            " type beta 5 ",
            " psmb5 ",
        ]
        .iter()
        .any(|s| desc.contains(s));
    }
    id == q || (!query.is_empty() && text.contains(&query))
}
pub(super) fn description(m: &J, id: &str) -> String {
    let row = &m["chainAnnotations"][id];
    let mut text = format!(
        "Author chain {}",
        if id.is_empty() { "(blank)" } else { id }
    );
    if let Some(label) = row["label"].as_str() {
        text.push_str(&format!("   ·   Label {label}"));
    }
    if let Some(name) = row["name"].as_str() {
        text.push_str(&format!("   ·   {name}"));
    }
    text
}
pub(super) fn search(ui: &mut Ui, query: &mut String, m: &J) -> String {
    appearance::entry(
        ui,
        ui.available_width(),
        egui::TextEdit::singleline(query).char_limit(80),
        "Subunit name, β5 or chain:A",
        false,
    );
    ui.horizontal_wrapped(|ui| {
        if ui.button("Find β5").clicked() {
            *query = "β5".into();
        }
        if !query.is_empty() && ui.button("Clear search").clicked() {
            query.clear();
        }
    });
    if !query.is_empty() {
        if !m["chainAnnotations"]
            .as_object()
            .is_some_and(|a| !a.is_empty())
        {
            small(
                ui,
                "No unambiguous subunit names in this file. Check the source and use chain IDs.",
            );
        } else {
            small(
                ui,
                "Names come from the file. Verify each copy, assembly and active site.",
            );
        }
    }
    query.trim().to_owned()
}

fn candidates(m: &J, query: &str) -> BTreeMap<String, usize> {
    let mut hits = BTreeMap::new();
    if query.is_empty() {
        return hits;
    }
    for (index, r) in list(&m["rows"]).iter().enumerate() {
        let Some(id) = r[0].as_str() else { continue };
        let roles=&m["receptorScope"]["selection"]["roles"];
        if roles.is_object() && roles[id] != "retain" {continue}
        hits.entry(id.to_owned()).or_insert(index);
    }
    hits.retain(|id, _| matches(id, &m["chainAnnotations"][id.as_str()], query));
    hits
}
impl App {
    pub(super) fn guided_sites(&mut self, ui: &mut Ui) {
        let m = &self.jobs.custom;
        let previous=self.study.subunit_query.clone();
        let q = search(ui, &mut self.study.subunit_query, m);
        if self.study.subunit_query!=previous {self.study.protocol.clear_proposal();}
        if q.is_empty() {
            return;
        }
        let hits = candidates(m, &q);
        if hits.is_empty() {
            small(
                ui,
                "No retained chain matches. Check the Protein step or choose an anchor below.",
            );
            return;
        }
        ui.strong(format!("Matching chains   {}", hits.len()));
        let adduct = list(&m["components"]).iter().any(|c| c["name"] == "X5C");
        let mut pick = None;
        let mut focus = None;
        egui::ScrollArea::vertical()
            .id_salt("subunit_candidates")
            .max_height(210.)
            .show(ui, |ui| {
                for (id, i) in hits {
                    ui.push_id(&id, |ui| {
                        ui.label(description(m, &id));
                        ui.horizontal_wrapped(|ui| {
                            if ui.button("Browse residues").clicked() {
                                focus = Some(id.clone());
                            }
                            let names = list(&m["labels"][i]);
                            if names.first().is_some_and(|s| s == "THR") && !adduct {
                                if let Some(j) = names.iter().skip(1).position(|a| a == "OG1") {
                                    let title = format!("Review Thr {} OG1", m["rows"][i][1]);
                                    if ui.button(title).clicked() {
                                        pick = Some((i, j));
                                    }
                                }
                            }
                        });
                    });
                }
            });
        if adduct {
            ui.label("X5C adduct present. Free receptor chemistry is unresolved. Use for inspection only.");
        }

        if let Some(id) = focus {
            let p = &mut self.study.protocol;
            p.focus_chain(m, id);
            self.leave_chain_preview();
        } else if let Some((i, j)) = pick {
            self.study.protocol.review_thr(m,i,j);
            self.leave_chain_preview();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn excluded_copy_is_never_an_anchor(){
        let m=json!({"rows":[["L",1],["Z",1]],"chainAnnotations":{"L":{"name":"beta 5"},"Z":{"name":"beta 5"}},
          "receptorScope":{"selection":{"roles":{"L":"retain","Z":"exclude"}}}});
        assert_eq!(candidates(&m,"β5").keys().cloned().collect::<Vec<_>>(),["L"]);
        assert!(candidates(&m,"chain Z").is_empty());
    }
    #[test]
    fn annotation_search_keeps_copies_separate_and_never_guesses_from_number() {
        let m = json!({"rows":[["L",2],["Z",2],["X",1],["A",1]],
            "chainAnnotations":{"L":{"name":"Proteasome subunit beta type-5","label":"DA"},
                                "Z":{"name":"β5","label":"FA"},"X":{"name":"Beta type-50"}}});
        for query in ["b5", "beta5", "β5", "Beta 5"] {
            let h = candidates(&m, query);
            assert_eq!(h.len(), 2);
            assert_eq!(h["L"], 0);
            assert_eq!(h["Z"], 1);
        }
        assert_eq!(candidates(&m, "chain:A")["A"], 3);
        assert!(candidates(&m, "chain:a").is_empty());
        assert!(description(&m, "L").contains("Label DA"));
        assert!(!matches("L", &J::Null, "β5"));
    }
}
