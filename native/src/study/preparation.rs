//! An unaccepted receptor never enters the saved wizard, review or search payload.
use super::*;
use crate::document::source_hash;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};

const METHOD: &str = "oxiranyl-rigid/1";
const MAX: usize = 12_000_000;

#[derive(Default)]
pub(super) struct Preparation {
    source: J,
    histidines: BTreeMap<String, String>,
    pending: Option<Request>,
    draft: Option<(Request, J)>,
    reviewed: bool,
    notice: String,
}

struct Request {
    binding: J,
    previous: String,
    format: String,
}

fn signature(model: &J) -> J {
    json!([
        model["sha256"],
        model["fileSHA256"],
        model["modelIndex"],
        model["receptorScope"]["selection"]
    ])
}

impl Preparation {
    pub(super) fn has_draft(&self) -> bool {
        self.draft.is_some()
    }
    pub(super) fn clear_draft(&mut self) {
        self.pending = None;
        self.draft = None;
        self.reviewed = false;
        self.notice.clear();
    }
    fn sync(&mut self, model: &J) {
        let active = signature(model);
        if active == self.source {
            return;
        }
        *self = Self {
            source: active,
            ..Default::default()
        };
        for (row, names) in list(&model["rows"]).iter().zip(list(&model["labels"])) {
            if names[0] == "HIS" {
                let key = format!("{}:{}", row[0].as_str().unwrap_or_default(), row[1]);
                self.histidines.insert(key, String::new());
            }
        }
    }
    fn complete(&self) -> bool {
        self.histidines
            .values()
            .all(|s| matches!(s.as_str(), "HID" | "HIE" | "HIP"))
    }
    fn choices(&mut self, ui: &mut Ui) {
        if self.histidines.is_empty() {
            return;
        }
        ui.label("Proposed histidine settings");
        small(ui,"HID · H on ND1    HIE · H on NE2    HIP · both (+1). Choose each from the chemical context.");
        let mut changed = false;
        egui::ScrollArea::vertical()
            .id_salt("local_his")
            .max_height(170.)
            .show(ui, |ui| {
                for (key, form) in &mut self.histidines {
                    ui.push_id(key, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(key);
                            for choice in ["HID", "HIE", "HIP"] {
                                changed |= ui
                                    .selectable_value(form, choice.to_owned(), choice)
                                    .changed();
                            }
                        })
                    });
                }
            });
        if changed {
            self.clear_draft();
        }
    }
}

impl Request {
    fn matches(&self, w: &Wizard, m: &J) -> bool {
        let b = &self.binding;
        w.page == 0
            && w.protein == self.format
            && w.local.complete()
            && b["histidines"] == json!(w.local.histidines)
            && b["model"] == m["sha256"]
            && b["index"] == m["modelIndex"]
            && b["file"] == m["fileSHA256"]
            && b["index"] == w.model_index
            && b["selection"].is_object()
            && b["selection"] == w.scope.applied
            && b["selection"] == m["receptorScope"]["selection"]
            && w.scope.proposed(m).as_ref() == Some(&w.scope.applied)
            && self.previous == source_hash(&w.receptor)
            && b["file"] == source_hash(&w.coordinates)
    }

    fn valid(&self, w: &Wizard, m: &J, data: &J) -> bool {
        if !self.matches(w, m)
            || data["method"] != METHOD
            || data["binding"] != self.binding
            || data["heavy"] != m["heavyAtoms"]
            || data["polar"].as_u64().unwrap_or_default() == 0
            || !data["partialChargeSum"]
                .as_f64()
                .is_some_and(f64::is_finite)
        {
            return false;
        }
        let Some(raw) = data["receptor"].as_str() else {
            return false;
        };
        raw.len() <= MAX
            && raw.is_ascii()
            && data["receptorSHA256"] == source_hash(raw)
            && self.check_records(w, m, data, raw).is_some()
    }

    // Independently reconcile the worker response with the displayed model.
    // Failure here keeps the old receptor intact, before export or recovery.
    fn check_records(&self, w: &Wizard, m: &J, d: &J, raw: &str) -> Option<()> {
        use std::collections::{HashMap, HashSet};
        let mut chains: Vec<_> = self.binding["selection"]["roles"]
            .as_object()?
            .iter()
            .filter_map(|(key, v)| (v == "retain").then_some(key.as_str()))
            .collect();
        chains.sort_unstable();
        if chains.is_empty() || json!(chains) != d["chains"] {
            return None;
        }
        let mut lines = raw.lines();
        let header = [
            format!(
                "REMARK {METHOD} Meeko {} RDKit {}",
                d["meeko"].as_str()?,
                d["rdkit"].as_str()?
            ),
            "REMARK template Gasteiger charges, polar H, rigid protein, free charged termini"
                .to_owned(),
            "REMARK ASP- GLU- LYS+ ARG+ neutral CYS, hetero components excluded".to_owned(),
            format!(
                "REMARK model {} file {}",
                w.model_index + 1,
                self.binding["file"].as_str()?
            ),
            format!("REMARK modelSHA256 {}", self.binding["model"].as_str()?),
            format!("REMARK retained {}", chains.join(",")),
        ];
        for field in header.into_iter().chain(
            w.local
                .histidines
                .iter()
                .map(|(k, v)| format!("REMARK histidine {k} {v}")),
        ) {
            if lines.next()? != field {
                return None;
            }
        }
        let rows = m["rows"].as_array()?;
        let labels = m["labels"].as_array()?;
        if rows.len() != labels.len() {
            return None;
        }
        let mut residues = HashMap::new();
        let mut expected = HashMap::new();
        for (row, names) in rows.iter().zip(labels) {
            let chain = row[0].as_str()?;
            let number = row[1].as_u64()?;
            let aa = names[0].as_str()?;
            if !chains.contains(&chain) || residues.insert((chain, number), aa).is_some() {
                return None;
            }
            let elements = row[2].as_array()?;
            if elements.len() + 1 != names.as_array()?.len() {
                return None;
            }
            for (i, el) in elements.iter().enumerate() {
                let xyz = [
                    row[3 + 3 * i].as_i64()?,
                    row[4 + 3 * i].as_i64()?,
                    row[5 + 3 * i].as_i64()?,
                ];
                if expected
                    .insert((chain, number, names[i + 1].as_str()?), (el.as_str()?, xyz))
                    .is_some()
                {
                    return None;
                }
            }
        }
        if expected.len() != d["heavy"].as_u64()? as usize {
            return None;
        }
        let mut seen = HashSet::new();
        let mut charge = 0.;
        let mut polar = 0u64;
        for (i, line) in lines.enumerate() {
            if !(78..=79).contains(&line.len())
                || !line.starts_with("ATOM  ")
                || line[6..11].trim().parse::<usize>().ok()? != i + 1
                || &line[16..17] != " "
                || &line[26..27] != " "
            {
                return None;
            }
            let chain = &line[21..22];
            let n = line[22..26].trim().parse::<u64>().ok()?;
            let aa = &line[17..20];
            let name = line[12..16].trim();
            if name.is_empty()
                || *residues.get(&(chain, n))? != aa
                || !seen.insert((chain, n, name))
            {
                return None;
            }
            let q = line[70..76].trim().parse::<f64>().ok()?;
            if !q.is_finite() || q.abs() > 2. {
                return None;
            }
            charge += q;
            let mut point = [0.; 3];
            for (a, v) in point.iter_mut().enumerate() {
                *v = line[30 + 8 * a..38 + 8 * a].trim().parse::<f64>().ok()?;
                if !v.is_finite() {
                    return None;
                }
            }
            let ty = line[77..].trim();
            let el = match ty {
                "C" | "A" => "C",
                "N" | "NA" => "N",
                "OA" => "O",
                "SA" | "S" => "S",
                "HD" if name.starts_with('H') => {
                    polar += 1;
                    continue;
                }
                _ => return None,
            };
            let (element, xyz) = expected.remove(&(chain, n, name))?;
            if el != element
                || point
                    .into_iter()
                    .zip(xyz)
                    .any(|(v, t)| (v * 1000. - t as f64).abs() > 1.001)
            {
                return None;
            }
            if aa == "HIS" && matches!(name, "ND1" | "NE2") {
                let state = w.local.histidines.get(&format!("{chain}:{n}"))?;
                let donor = state == "HIP"
                    || (state == "HID" && name == "ND1")
                    || (state == "HIE" && name == "NE2");
                if ty != if donor { "N" } else { "NA" } {
                    return None;
                }
            }
        }
        if !expected.is_empty()
            || polar != d["polar"].as_u64()?
            || (charge - d["partialChargeSum"].as_f64()?).abs() > 0.0001
        {
            return None;
        }
        Some(())
    }
}

impl Wizard {
    fn preparation_request(&mut self, m: &J) -> Option<J> {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        self.local.sync(m);
        self.local.clear_draft();
        let request = NEXT.fetch_add(1, Ordering::Relaxed);
        let pending = Request {
            binding: json!({"file":m["fileSHA256"],"model":m["sha256"],"index":m["modelIndex"],
                "selection":self.scope.applied,"request":request,"histidines":self.local.histidines}),
            previous: source_hash(&self.receptor),
            format: self.protein.clone(),
        };
        if !pending.matches(self, m) {
            self.local.notice = "Review the model, chain selection and histidines again.".into();
            return None;
        }
        self.local.pending = Some(pending);
        Some(
            json!({"action":"study_prepare_receptor","protein":self.protein,
            "coordinates":self.coordinates,"modelIndex":self.model_index,"receptorSelection":self.scope.applied,
            "request":request,"histidines":self.local.histidines}),
        )
    }

    pub(super) fn prepared_reply(&mut self, m: &J, data: J, status: &str) {
        let Some(request) = self.local.pending.take() else {
            return;
        };
        self.local.clear_draft();
        if data.is_null() {
            self.local.notice = status.to_owned();
        } else if request.valid(self, m, &data) {
            self.local.draft = Some((request, data));
        } else {
            self.local.notice =
                "Preparation discarded. The model or response no longer matches.".into();
        }
    }

    fn accept_preparation(&mut self, m: &J) {
        if !self.local.reviewed {
            return;
        }
        let Some((request, data)) = self.local.draft.take() else {
            return;
        };
        if !request.valid(self, m, &data) {
            self.local.clear_draft();
            self.local.notice = "Preparation changed. Check the source and prepare again.".into();
            return;
        }
        self.receptor = data["receptor"].as_str().unwrap().to_owned();
        self.prepared = "Local rigid receptor · Meeko".into();
        self.invalidate();
        self.local.clear_draft();
    }

    pub(super) fn preparation_ui(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        let model = &jobs.custom;
        self.local.sync(model);
        let mut start = false;
        let mut accept = false;
        let mut discard = false;
        egui::Frame::group(ui.style()).inner_margin(10).corner_radius(10).show(ui,|ui|{
            ui.set_width(ui.available_width());
            ui.strong("Prepare on this Mac");
            small(ui,"Complete standard protein chains only. Requires OXT and heavy atoms without hydrogens. No repairs or online lookups.");
            if let Some(excluded)=model["excluded"].as_object().filter(|x|!x.is_empty()) {
                ui.label("Excluded components");
                let items=excluded.iter().map(|(k,v)|format!("{k} × {v}")).collect::<Vec<_>>().join("   ");
                ui.add(egui::Label::new(items).wrap());
                small(ui,"If a water, cofactor or linked component matters for the site, stop and review the receptor separately.");
            }
            self.local.choices(ui);
            if let Some((_,d))=&self.local.draft{
                ui.strong("Proposed receptor · awaiting review");
                ui.label(format!("{} retained chains · {} heavy atoms · {} polar H",list(&d["chains"]).len(),d["heavy"],d["polar"]));
                ui.label(format!("Sum of partial charges   {:+.3} e",num(&d["partialChargeSum"])));
                small(ui,"Free charged termini. ASP and GLU negative, LYS and ARG positive, CYS neutral. No pH prediction. Waters and other nonprotein components excluded.");
                ui.collapsing("Templates and provenance",|ui|{
                    ui.label(format!("Meeko {} · RDKit {}",d["meeko"].as_str().unwrap_or("?"),d["rdkit"].as_str().unwrap_or("?")));
                    small(ui,"Gasteiger template charges · original heavy-atom frame");
                    ui.label(format!("Retained chains   {}",list(&d["chains"]).iter().filter_map(|c|c.as_str()).collect::<Vec<_>>().join(", ")));
                    ui.label(format!("Source names restored   {}",d["restoredNames"]));
                    if let Some(templates)=d["templates"].as_object(){
                        ui.label(templates.iter().map(|(k,v)|format!("{k} × {v}")).collect::<Vec<_>>().join("   "));
                    }
                    small(ui,"Receptor SHA-256");
                    ui.add(egui::Label::new(d["receptorSHA256"].as_str().unwrap_or("")).wrap().selectable(true));
                });
                ui.checkbox(&mut self.local.reviewed,"I reviewed the chain roles, termini, protonation and excluded components.");
                if !self.receptor.is_empty(){small(ui,"Accepting replaces the current receptor and clears its search review.");}
                ui.horizontal_wrapped(|ui|{
                    accept=ui.add_enabled(self.local.reviewed,primary_button(ui,"Use receptor")).clicked();
                    discard=ui.button("Discard proposal").clicked();
                });
            }else{
                start=ui.add_enabled(self.local.complete()&&!jobs.busy(),egui::Button::new("Prepare receptor")).clicked();
            }
            if !self.local.notice.is_empty(){
                ui.colored_label(ui.visuals().warn_fg_color,&self.local.notice);
                small(ui,"Existing inputs are unchanged. You can import a separately reviewed PDBQT below.");
            }
        });
        if discard {
            self.local.clear_draft();
        }
        if accept {
            self.accept_preparation(model);
        }
        if start {
            if let Some(job) = self.preparation_request(model) {
                jobs.submit(job);
            }
        }
        if self.receptor.starts_with("REMARK oxiranyl-rigid/1 ") {
            let remarks = self
                .receptor
                .lines()
                .take_while(|l| l.starts_with("REMARK "));
            let active: BTreeMap<_, _> = remarks
                .filter_map(|l| l.strip_prefix("REMARK histidine ")?.split_once(' '))
                .collect();
            if !active.is_empty() {
                ui.strong("Current receptor · histidines");
                for (key, form) in active {
                    let pending = self
                        .local
                        .histidines
                        .get(key)
                        .filter(|v| !v.is_empty() && v.as_str() != form);
                    ui.label(format!(
                        "{key}   {form}{}",
                        pending.map_or(String::new(), |v| format!("  ·  {v} unapplied"))
                    ));
                }
            }
            small(
                ui,
                "These settings come from the current file. Imported remarks may be unverified.",
            );
            ui.collapsing("Current receptor · recorded assumptions", |ui| {
                for line in self
                    .receptor
                    .lines()
                    .take_while(|l| l.starts_with("REMARK "))
                {
                    ui.add(egui::Label::new(&line[7..]).wrap().selectable(true));
                }
                if ui.button("Save current PDBQT…").clicked() {
                    jobs.status = save("rigid-receptor.pdbqt", self.receptor.as_bytes());
                }
            });
        }
    }
}

impl App {
    pub(super) fn load_synthetic_peptide(&mut self) {
        self.choose_model(
            "08-complete-peptide.pdb".into(),
            include_str!("../../../examples/tutorial/08-complete-peptide.pdb").into(),
            String::new(),
        );
    }

    // Explicit app-only check. No saved session, search or external coordinates.
    pub(crate) fn synthetic_preparation_check(&mut self, step: usize) -> bool {
        match step {
            0 => {
                self.tab = 0;
                self.system = 4;
                self.pocket.active = false;
                self.inspect_file("synthetic.pdb".into(),
                    include_str!("../../../examples/tutorial/08-complete-peptide.pdb").into(),
                    String::new(),0);
            }
            1 => {
                let candidate=self.study.inspection.as_mut().expect("Missing inspection");
                self.jobs.submit(candidate.job("study_resolve"));
            }
            2 => {
                self.activate_inspection();
            }
            3 => {
                assert!(self.study.inspection.is_none());
                let m = &self.jobs.custom;
                assert_eq!(m["heavyAtoms"], 30, "{}", self.jobs.status);
                let mut job = self.study.payload(&self.jobs, "study_structure");
                job["receptorSelection"] =
                    json!({"modelSHA256":m["sha256"],"roles":{"A":"retain"}});
                self.jobs.submit(job);
            }
            4 => {
                let m = &self.jobs.custom;
                let w = &mut self.study;
                w.scope.choices =
                    Some(serde_json::from_value(w.scope.applied["roles"].clone()).unwrap());
                w.local.sync(m);
                assert_eq!(w.local.histidines.len(), 1);
                assert!(!w.local.complete());
                *w.local.histidines.get_mut("A:3").unwrap() = "HID".into();
                let job = w.preparation_request(m).unwrap();
                self.jobs.submit(job);
                self.jobs.cancel.store(true, Ordering::Relaxed);
            }
            5 => {
                assert!(!self.study.local.has_draft() && self.study.receptor.is_empty());
                assert!(self.study.local.pending.is_none());
                let job = self.study.preparation_request(&self.jobs.custom).unwrap();
                self.jobs.submit(job);
            }
            6 => {
                let w = &mut self.study;
                assert!(
                    w.local.has_draft(),
                    "{} / {}",
                    self.jobs.status,
                    w.local.notice
                );
                assert!(w.receptor.is_empty());
                w.local.reviewed = true;
                w.accept_preparation(&self.jobs.custom);
                assert!(w.receptor.contains("REMARK histidine A:3 HID"));
                assert_eq!(
                    w.receptor
                        .lines()
                        .filter(|l| l.starts_with("ATOM  "))
                        .count(),
                    39
                );
                assert!(!w.approved && !w.site_confirmed && w.review.is_null());
                w.page = 1;
                w.ligand = "C1CCCCCC1".into();
                w.ligand_file = "ring.smi".into();
                self.jobs.submit(w.survey_job());
            }
            7 => {
                let w = &mut self.study;
                assert_eq!(list(&w.starts.result["selected"]).len(),3,"{}",self.jobs.status);
                assert_eq!(w.starts.result["ringAtoms"],7);
                assert!(w.error.is_empty());
                println!("Ring-start comparison complete · bundled worker");
                return true;
            }
            _ => unreachable!(),
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> (Wizard, Jobs) {
        let pdb = include_str!("../../../examples/tutorial/08-complete-peptide.pdb");
        let sha = source_hash(pdb);
        let mut rows = vec![];
        let mut labels = vec![];
        for n in 1..=5 {
            let mut points = vec![];
            let mut names = vec![];
            let mut elements = vec![];
            for l in pdb
                .lines()
                .filter(|l| l.starts_with("ATOM  ") && l[22..26].trim() == n.to_string())
            {
                if names.is_empty() {
                    names.push(&l[17..20]);
                }
                names.push(l[12..16].trim());
                elements.push(l[76..].trim());
                points.extend((0..3).map(|i| {
                    json!(
                        (l[30 + i * 8..38 + i * 8].trim().parse::<f64>().unwrap() * 1000.).round()
                            as i64
                    )
                }));
            }
            let mut row = vec![json!("A"), json!(n), json!(elements)];
            row.extend(points);
            rows.push(row);
            labels.push(names);
        }
        let mut j = Jobs::default();
        j.custom = json!({"fileSHA256":sha,"sha256":sha,"heavyAtoms":30,"modelIndex":0,
            "labels":labels,"rows":rows,"receptorScope":{
            "selection":{"modelSHA256":sha,"roles":{"A":"retain"}},"chains":[{"chain":"A"}]}});
        let mut w = Wizard {
            protein: "pdb".into(),
            coordinates: pdb.into(),
            receptor: "old".into(),
            review: json!({"review":"old review"}),
            approved: true,
            site_confirmed: true,
            ..Default::default()
        };
        w.scope.sync(&j.custom);
        w.scope.choices = Some(BTreeMap::from([("A".into(), "retain".into())]));
        w.local.sync(&j.custom);
        assert!(!w.local.complete());
        assert!(w.preparation_request(&j.custom).is_none());
        *w.local.histidines.get_mut("A:3").unwrap() = "HID".into();
        (w, j)
    }
    fn reply(w: &mut Wizard, j: &Jobs) -> J {
        let job = w.preparation_request(&j.custom).unwrap();
        assert!(job.get("ligand").is_none() && job.get("receptor").is_none());
        let raw = include_str!("../../../tests/fixtures/rigid-0111.pdbqt");
        json!({"method":METHOD,"binding":w.local.pending.as_ref().unwrap().binding,
            "meeko":"0.8.0","rdkit":"2026.09.3","receptor":raw,"receptorSHA256":source_hash(raw),"heavy":30,"polar":9,"partialChargeSum":0.0,"chains":["A"]})
    }
    #[test]
    fn discard_and_failure_preserve_active_inputs() {
        let (mut w, mut j) = fixture();
        let _ = reply(&mut w, &j);
        w.prepared_reply(&j.custom, J::Null, "Missing OXT");
        assert!(w.local.notice.contains("OXT"));
        let data = reply(&mut w, &j);
        w.prepared_reply(&j.custom, data, "");
        assert!(w.local.has_draft());
        let mut panel = crate::ui_test::Panel::new(310.);
        panel.click("Discard proposal", |ui| w.preparation_ui(ui, &mut j));
        assert!(!w.local.has_draft());
        assert_eq!(w.receptor, "old");
        assert!(w.approved && w.site_confirmed);
        assert_eq!(w.review["review"], "old review");
    }
    #[test]
    fn changed_request_or_response_never_replaces_current_receptor() {
        for case in 0..10 {
            let (mut w, mut j) = fixture();
            let mut data = reply(&mut w, &j);
            match case {
                0 => w.coordinates.push('x'),
                1 => w.model_index += 1,
                2 => w.scope.choices = None,
                3 => w.local.histidines.clear(),
                4 => data["receptorSHA256"] = json!("wrong"),
                5 => data["binding"]["request"] = json!(0),
                6 => j.custom["sha256"] = json!("changed"),
                7 => w.local.clear_draft(),
                8 => w.page = 1,
                _ => data["heavy"] = json!(29),
            };
            w.prepared_reply(&j.custom, data, "");
            assert!(!w.local.has_draft(), "case {case}");
            assert_eq!(w.receptor, "old");
        }
        let (mut w, j) = fixture();
        let data = reply(&mut w, &j);
        w.prepared_reply(&j.custom, data, "");
        w.receptor = "replacement".into();
        w.local.reviewed = true;
        w.accept_preparation(&j.custom);
        assert!(!w.local.has_draft());
        assert_eq!(w.receptor, "replacement");
    }
    #[test]
    fn reject_self_consistent_incomplete_or_altered_response() {
        let good = include_str!("../../../tests/fixtures/rigid-0111.pdbqt");
        for raw in [
            "REMARK oxiranyl-rigid/1 mock\nATOM  mock\n".to_string(),
            good.lines().take(45).collect::<Vec<_>>().join("\n"),
            good.replace("A:3 HID", "A:3 HIP"),
            good.replace("3.952", "3.992"),
            good.replace("+0.268", "+0.269"),
            good.replace("retained A", "retained B"),
        ] {
            assert_ne!(raw, good);
            let (mut w, j) = fixture();
            let mut data = reply(&mut w, &j);
            data["receptorSHA256"] = json!(source_hash(&raw));
            data["receptor"] = json!(raw);
            w.prepared_reply(&j.custom, data, "");
            assert!(!w.local.has_draft());
            assert_eq!(w.receptor, "old");
        }
    }
    #[test]
    fn proposal_fits_narrow_inspector_and_does_not_persist() {
        let (mut w, mut j) = fixture();
        let data = reply(&mut w, &j);
        for pending in [true, false] {
            if !pending {
                w.prepared_reply(&j.custom, data.clone(), "");
            }
            let restored: Wizard =
                serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
            assert!(restored.local.pending.is_none() && !restored.local.has_draft());
            assert_eq!(restored.receptor, "old");
        }
        for width in [310., 415.] {
            let mut panel = crate::ui_test::Panel::new(width);
            panel.show(|ui| w.preparation_ui(ui, &mut j));
            for (name, r, clip) in &panel.labels {
                assert!(
                    r.right() <= clip.right() + 1. && r.left() >= clip.left() - 1.,
                    "clipped {name} at {width}"
                );
            }
        }
    }

    #[test]
    fn changed_form_is_clearly_unapplied_after_failure() {
        let (mut w, mut j) = fixture();
        let data = reply(&mut w, &j);
        w.prepared_reply(&j.custom, data, "");
        w.local.reviewed = true;
        w.accept_preparation(&j.custom);
        let mut panel = crate::ui_test::Panel::new(310.);
        panel.click("HIE", |ui| w.preparation_ui(ui, &mut j));
        assert_eq!(w.local.histidines["A:3"], "HIE");
        assert!(w.preparation_request(&j.custom).is_some());
        w.prepared_reply(&j.custom, J::Null, "Interrupted");
        panel.show(|ui| w.preparation_ui(ui, &mut j));
        panel.label("A:3   HID  ·  HIE unapplied");
        let restored: Wizard = serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
        assert_eq!(restored.receptor, w.receptor);
        assert!(restored.receptor.contains("A:3 HID"));
        assert!(
            restored.local.pending.is_none() && !restored.local.has_draft() && !restored.approved
        );
    }
    #[test]
    fn only_reviewed_proposal_replaces_and_resets_search() {
        let (mut w, mut j) = fixture();
        let data = reply(&mut w, &j);
        w.prepared_reply(&j.custom, data, "");
        w.accept_preparation(&j.custom);
        assert_eq!(w.receptor, "old");
        assert!(!serde_json::to_string(&w)
            .unwrap()
            .contains("oxiranyl-rigid"));
        let mut panel = crate::ui_test::Panel::new(340.);
        panel.click("Use receptor", |ui| w.preparation_ui(ui, &mut j));
        assert_eq!(w.receptor, "old");
        w.local.reviewed = true;
        panel.click("Use receptor", |ui| w.preparation_ui(ui, &mut j));
        assert!(w.receptor.starts_with("REMARK oxiranyl-rigid/1 "));
        assert!(!w.approved && !w.site_confirmed && w.review.is_null());
        assert!(!w.local.has_draft());
    }
}
