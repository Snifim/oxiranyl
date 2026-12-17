//! Reviewed search settings and read-only result projections.
use super::*;

type Site = &'static str;
fn read_site<'de, D: serde::Deserializer<'de>>(d: D) -> Result<&'static str, D::Error> {
    use serde::Deserialize;
    match String::deserialize(d)?.as_str() {
        "manual" => Ok("manual"),
        "model" => Ok("model"),
        "component" => Ok("component"),
        "residue" => Ok("residue"),
        _ => Err(serde::de::Error::custom("Unknown site")),
    }
}
#[derive(serde::Serialize, serde::Deserialize)]
pub(super) struct Protocol {
    #[serde(deserialize_with = "read_site")]
    pub site: Site,
    pub anchor: Option<usize>,
    pub query: String,
    pub reference: String,
    pub name: String,
    #[serde(skip)]
    pub same_frame: bool,
    pub runs: u32,
    pub seed: u32,
    pub modes: u32,
    pub effort: u32,
    pub cpu: u32,
    pub cutoff: f32,
    #[serde(skip)]
    pub family: Option<usize>,
    #[serde(skip)]
    pub derived: J,
    #[serde(skip)]
    pub regroup_cutoff: f32,
    #[serde(default)]
    pub portable: bool,
}
impl Default for Protocol {
    fn default() -> Self {
        Self {
            site: "model",
            anchor: None,
            query: String::new(),
            reference: String::new(),
            name: String::new(),
            same_frame: false,
            runs: 3,
            seed: 1701,
            modes: 10,
            effort: 4,
            cpu: 2,
            cutoff: 2.,
            family: None,
            derived: J::Null,
            regroup_cutoff: 2.,
            portable: false,
        }
    }
}
impl Protocol {
    pub fn settings(&self) -> J {
        json!({"runs":self.runs,"seed":self.seed,"modes":self.modes,
               "effort":self.effort,"cpu":self.cpu,"cutoff":self.cutoff})
    }
    pub fn controls(&mut self, ui: &mut Ui) -> bool {
        let before = self.settings();
        ui.strong("Search settings");
        egui::Grid::new("search settings")
            .spacing(egui::vec2(14., 6.))
            .show(ui, |ui| {
                for (title, value, max) in [
                    ("Searches", &mut self.runs, 8),
                    ("First seed", &mut self.seed, 2_000_000_000),
                    ("Poses per search", &mut self.modes, 20),
                    ("Exhaustiveness", &mut self.effort, 32),
                    ("CPU threads", &mut self.cpu, 4),
                ] {
                    ui.label(title);
                    ui.add(egui::DragValue::new(value).range(1..=max));
                    ui.end_row();
                }
                ui.label("Family cutoff");
                ui.add(
                    egui::DragValue::new(&mut self.cutoff)
                        .range(0.5..=5.)
                        .speed(0.1)
                        .suffix(" Å"),
                );
                ui.end_row();
            });
        small(
            ui,
            &format!(
                "Up to {} poses · {} min search limit in total. Each search uses the next seed.",
                self.modes * self.runs,
                5 * self.runs
            ),
        );
        ui.horizontal_wrapped(|ui| {
            if ui.button("Repeatability").clicked() {
                self.runs = 3;
                self.modes = 10;
            }
            if ui.button("0.7 defaults").clicked() {
                self.runs = 1;
                self.seed = 1701;
                self.modes = 5;
                self.cpu = 2;
                self.effort = 4;
                self.cutoff = 2.;
            }
        });
        before != self.settings()
    }
}

fn residue_label(m: &J, i: usize) -> String {
    let r = &m["rows"][i];
    format!(
        "{} {} {}",
        r[0].as_str().unwrap_or(""),
        m["labels"][i][0].as_str().unwrap_or(""),
        r[1]
    )
}
fn component_label(c: &J) -> String {
    format!(
        "{} {} {}{}",
        c["chain"].as_str().unwrap_or(""),
        c["name"].as_str().unwrap_or(""),
        c["number"],
        c["insertion"].as_str().unwrap_or("")
    )
}
fn site_name(m: &J, site: &str, index: Option<usize>) -> String {
    match (site, index) {
        ("component", Some(i)) => format!(
            "{} · heavy-atom center",
            component_label(&m["components"][i])
        ),
        ("residue", Some(i)) => format!("{} · Cα", residue_label(m, i)),
        ("model", _) => "Whole-model center · verify pocket".into(),
        _ => "Manual coordinates".into(),
    }
}

impl App {
    pub fn pick_study_site(&mut self, mut atom: usize) {
        for (i, row) in list(&self.jobs.custom["rows"]).iter().enumerate() {
            let n = list(&row[2]).len();
            if atom < n {
                self.anchor_site("residue", i);
                return;
            }
            atom -= n;
        }
    }
    fn anchor_site(&mut self, site: &'static str, i: usize) {
        let m = &self.jobs.custom;
        self.jobs.center = if site == "component" {
            vec3(&m["components"][i]["center"]).to_array()
        } else {
            std::array::from_fn(|k| num(&m["rows"][i][6 + k]) as f32 * 0.001)
        };
        self.study.protocol.anchor = Some(i);
        self.study.protocol.site = site;
        self.study.invalidate();
        self.study.box_visible = true;
    }
    pub(super) fn site_controls(&mut self, ui: &mut Ui) {
        let p = &mut self.study.protocol;
        let m = &self.jobs.custom;
        ui.label(site_name(m, p.site, p.anchor));
        small(ui,"Click a protein atom to use its residue’s Cα. Or choose a residue or excluded ligand below.");
        let mut chosen = None;
        let mut manual = false;
        ui.collapsing("Find residue or ligand", |ui| {
            appearance::entry(
                ui,
                ui.available_width(),
                egui::TextEdit::singleline(&mut p.query),
                "Chain, residue or number",
                false,
            );
            let q = p.query.trim().to_uppercase();
            let mut hits = Vec::new();
            for (i, c) in list(&m["components"]).iter().enumerate() {
                if c["heavy"].as_u64().unwrap_or(0) > 1 && c["center"].is_array() {
                    let label = component_label(c);
                    if label.to_uppercase().contains(&q) {
                        hits.push(("component", i, format!("{label} · excluded")));
                    }
                }
            }
            for i in 0..list(&m["rows"]).len() {
                let label = residue_label(m, i);
                if label.to_uppercase().contains(&q) {
                    hits.push(("residue", i, label));
                }
            }
            if hits.is_empty() {
                small(ui, "No matching sites.");
            }
            egui::ScrollArea::vertical()
                .id_salt("site hits")
                .max_height(142.)
                .show_rows(ui, 29., hits.len(), |ui, range| {
                    for k in range {
                        let (site, i, label) = &hits[k];
                        if ui
                            .selectable_label(p.anchor == Some(*i) && p.site == *site, label)
                            .clicked()
                        {
                            chosen = Some((*site, *i));
                        }
                    }
                });
            manual = ui.button("Use whole-model center").clicked();
        });
        if manual {
            self.jobs.center = self.custom.as_ref().unwrap().center.to_array();
            p.site = "model";
            p.anchor = None;
            self.study.invalidate();
        }
        if let Some((site, i)) = chosen {
            self.anchor_site(site, i);
        }
    }
    pub(super) fn search_controls(&mut self, ui: &mut Ui) {
        ui.separator();
        if self.study.protocol.controls(ui) {
            self.study.invalidate();
        }
        let p = &mut self.study.protocol;
        let mut changed = false;
        ui.separator();
        ui.strong("Reference · optional");
        small(ui,"Choose a matching 3D ligand in the receptor frame to compare ranks without fitting. This cannot change the search.");
        if ui.button("Open reference MOL or SDF…").clicked() {
            pick(&["mol", "sdf"], 300000, |app, choice| match choice {
                Ok((name, text)) => {
                    app.study.protocol.name = name;
                    app.study.protocol.reference = text;
                    app.study.protocol.same_frame = false;
                    app.study.invalidate();
                }
                Err(e) => app.study.error = e,
            });
        }
        if !p.reference.is_empty() {
            ui.label(&p.name);
            changed |= ui
                .checkbox(
                    &mut p.same_frame,
                    "I verified the same model and coordinate frame.",
                )
                .changed();
            if ui.button("Remove reference").clicked() {
                p.reference.clear();
                p.same_frame = false;
                changed = true;
            }
        }
        if changed {
            self.study.invalidate();
        }
    }
}

fn preparation(ui: &mut Ui, p: &J, model: &J) {
    if p["build"].is_string() {
        small(
            ui,
            &format!(
                "Oxiranyl {} ({}) · 3D regenerated · seed 1700",
                p["application"].as_str().unwrap_or("—"),
                p["build"].as_str().unwrap_or("—")
            ),
        );
        small(
            ui,
            "Vina seeds vary the search. The ligand starting conformer is held fixed.",
        );
    } else {
        small(ui, "Legacy record · producing build uncertain");
    }
    ui.collapsing("Source vs prepared",|ui|{
        let inv=&p["inventory"];
        ui.label(format!("Protein · {} source heavy atoms → {} prepared",model["heavyAtoms"],p["retained"]));
        ui.label(format!("Prepared hydrogens · {}\nLigand · {} (charge {})",inv["hydrogens"],p["formula"].as_str().unwrap_or("—"),p["charge"]));
        small(ui,"Check assembly, termini, protonation and charges. Hydrogen count alone cannot verify them.");
        if p["sourceMap"].is_object(){
            small(ui,&format!("Parsed atom indices in canonical order (from 0)\n{}",p["sourceMap"]["graphToSource"]));
            if p["sourceMap"]["unique"]!=true {small(ui,"Symmetry permits alternative mappings.");}
        }
        small(ui,"Excluded components · display or site selection only");
        ui.label(format!("{}",model["excluded"]));
        let missing=list(&inv["omitted"]);
        if !missing.is_empty(){
            ui.label(format!("{} omitted protein atoms outside the site",missing.len()));
            for row in missing.iter().take(12){small(ui,&row.to_string());}
        }
        if let Some(hash)=p["searchSHA256"].as_str(){
            small(ui,&format!("Search SHA-256\n{hash}"));
        }
    });
}

pub(super) fn record_controls(
    ui: &mut Ui,
    r: &J,
    p: &mut Protocol,
    status: &mut String,
) -> Option<J> {
    let mut task = None;
    let portable = r["inputs"].is_object();
    ui.collapsing(if portable{"Study record · inputs included"}else{"Study record · results only"},|ui|{
        preparation(ui,&r["review"],&r["model"]);
        if portable{
            small(ui,"Includes unencrypted original inputs and both prepared PDBQT files. Save this study before replacing the results.");
            ui.horizontal_wrapped(|ui|{
                for (label,key,name) in [("Save receptor…","receptor","receptor.pdbqt"),("Save ligand…","prepared","ligand.pdbqt")] {
                    if ui.button(label).clicked(){
                        if let Some(s)=r["inputs"][key].as_str(){*status=save(name,s.as_bytes());}
                    }
                }
            });
            if ui.button("Verify inputs and reopen review").clicked(){
                task=Some(json!({"action":"study_replay","saved":r.to_string()}));
            }
            small(ui,"Rebuilds the preparation for comparison. Requires fresh approval to run.");
        }else{
            small(ui,"Prepared input files unavailable. Original results can still be inspected.");
        }
    });
    ui.collapsing("Regroup saved poses",|ui|{
        small(ui,"Adjust the family cutoff without rerunning Vina. Original ranks, reference test and validation stay unchanged.");
        ui.add(egui::Slider::new(&mut p.regroup_cutoff,0.5..=5.).step_by(0.1).suffix(" Å"));
        ui.horizontal_wrapped(|ui|{
            if ui.button("Regroup").clicked(){
                task=Some(json!({"action":"study_regroup","saved":r.to_string(),"cutoff":p.regroup_cutoff}));
            }
            if p.derived.is_object(){
                if ui.button("Save report…").clicked(){
                    *status=save("families.json",&serde_json::to_vec_pretty(&p.derived).unwrap());
                }
                if ui.button("Restore original").clicked(){
                    p.derived=J::Null;
                    p.family=None;
                    p.regroup_cutoff=data_cutoff(r);
                }
            }
        });
    });
    task
}

pub(super) fn review(ui: &mut Ui, r: &J, model: &J, status: &mut String) {
    let s = &r["settings"];
    ui.strong(site_name(
        model,
        r["site"].as_str().unwrap_or(""),
        r["anchor"].as_u64().map(|x| x as usize),
    ));
    ui.label(format!(
        "{} searches · up to {} poses each",
        s["runs"], s["modes"]
    ));
    let seeds = list(&r["runs"])
        .iter()
        .map(|x| x["seed"].to_string())
        .collect::<Vec<_>>()
        .join(", ");
    small(
        ui,
        &format!(
            "Seeds {seeds}\nEffort {} · CPU {} · family cutoff {} Å",
            s["effort"], s["cpu"], s["cutoff"]
        ),
    );
    let inv = &r["inventory"];
    ui.label(format!(
        "{} of {} heavy atoms matched · {} H in receptor",
        inv["matched"], model["heavyAtoms"], inv["hydrogens"]
    ));
    ui.label(format!(
        "{} omitted outside site · {} hetero records excluded",
        list(&inv["omitted"]).len(),
        list(&model["components"]).len()
    ));
    preparation(ui, r, model);
    ui.collapsing("Inspect preparation",|ui|{
        small(ui,&format!("Model {} · {} ligand heavy atoms · {} specified stereo elements",r["modelIndex"].as_u64().unwrap_or(0)+1,r["heavyAtoms"],r["stereo"]));
        small(ui,r["preparation"].as_str().unwrap_or(""));
        small(ui,"Protein charge, protonation and missing source atoms need independent review. The box anchor does not retain an excluded component.");
        let components=list(&model["components"]);
        let omitted=list(&inv["omitted"]);
        egui::ScrollArea::vertical().id_salt("inventory").max_height(135.)
        .show_rows(ui,26.,components.len()+omitted.len(),|ui,range|{
            for i in range{
                if let Some(c)=components.get(i){
                    ui.label(format!("{} · {} atoms",component_label(c),c["heavy"])).on_hover_text(format!("Alt {} · occupancy {}",c["alt"],c["occupancy"]));
                }else{ui.label(format!("Omitted {}",omitted[i-components.len()]));}
            }
        });
        small(ui,&format!("Graph → pose slots (zero-based)\n{}",r["topology"]["graphToPose"]));
        small(ui,&format!("Prepared ligand SHA-256\n{}\nPlan SHA-256\n{}",r["ligandPDBQTSHA256"].as_str().unwrap_or(""),r["review"].as_str().unwrap_or("")));
    });
    if list(&r["permutations"]).is_empty() {
        ui.label("Symmetry budget exceeded. Comparison and families unavailable. Reduce searches or pose count.");
    } else if r["reference"].is_object() {
        small(
            ui,
            &format!("Reference comparison · {} Å threshold · no ligand fitting. Independence unverified.", r["reference"]["threshold"]),
        );
    } else {
        small(
            ui,
            "No reference · repeatability only. Pose accuracy unknown.",
        );
    }
    small(ui,"Vina 1.2.7 · Rigid receptor, noncovalent · Scores cannot establish binding or selectivity.");
    if ui.button("Save study plan…").clicked() {
        *status = save("study-plan.json", &serde_json::to_vec_pretty(r).unwrap());
    }
}

fn measure(v: &J) -> String {
    v.as_f64()
        .map(|x| format!("{x:.2}"))
        .unwrap_or_else(|| "—".into())
}
fn support(ui: &mut Ui, a: &J, policy: &J) {
    ui.label(format!(
        "{} of {} completed · {} families",
        a["completed"],
        a["planned"],
        list(&a["families"]).len()
    ));
    if a["completed"] != a["planned"] {
        ui.colored_label(
            appearance::error(ui.visuals().dark_mode),
            format!(
                "{} failed · {} cancelled · {} skipped",
                a["failed"], a["cancelled"], a["missing"]
            ),
        );
    }
    if let Some(g) = list(&a["families"]).first() {
        let support = g["support"].as_u64().unwrap_or_default();
        let completed = a["completed"].as_u64().unwrap_or_default();
        let caption = if completed < 2 {
            "Need two completed searches to assess recurrence."
        } else if support < 2 {
            "No family repeated across searches."
        } else {
            "Recurring geometry · occupancy and affinity unknown."
        };
        ui.label(format!(
            "F{} · {support} of {completed} searches · {} leaders",
            g["id"], g["leaders"]
        ));
        small(ui, caption);
    }
    if let Some(reason) = a["reason"].as_str() {
        small(ui, reason);
    }
    if a["anyHits"].is_number() {
        ui.label(format!(
            "Within {} Å of supplied reference\nRank one   {} / {}     Any rank   {} / {}",
            policy["threshold"], a["rankOneHits"], a["planned"], a["anyHits"], a["planned"]
        ));
        small(ui,"Heavy atoms in the original frame. Independence unverified. Missing runs stay in the denominator.");
    }
}
pub(crate) fn dashboard(ui: &mut Ui, r: &J, status: &mut String) {
    title(ui, "Current study");
    if !r["analysis"].is_object() {
        ui.label(if r["action"] == "dock" {
            "Legacy study · repeatability was not recorded."
        } else {
            "Complete or reopen a 0.8 study to inspect its search history."
        });
        return;
    }
    let a = &r["analysis"];
    support(ui, a, &r["review"]["reference"]);
    ui.add_space(8.);
    let mut headers = vec!["Seed", "Status", "Poses", "Leader family"];
    let show_rmsd = a["anyHits"].is_number();
    if show_rmsd {
        headers.extend(["Top Å", "Best Å", "Best rank"]);
    }
    let runs = list(&a["runs"])
        .iter()
        .map(|x| {
            let mut cells = vec![
                x["seed"].to_string(),
                x["status"].as_str().unwrap_or("—").to_owned(),
                x["count"].to_string(),
                x["leaderFamily"]
                    .as_u64()
                    .map_or("—".into(), |i| format!("F{i}")),
            ];
            if show_rmsd {
                cells.extend([
                    measure(&x["leaderRmsd"]),
                    measure(&x["bestRmsd"]),
                    x["bestRank"].as_u64().map_or("—".into(), |i| i.to_string()),
                ]);
            }
            cells
        })
        .collect::<Vec<_>>();
    table::show(ui, "batch attempts", &headers, &runs, None);
    ui.add_space(8.);
    ui.heading("Pose families");
    small(
        ui,
        &format!(
            "Complete linkage · {} Å · {} heavy atoms · symmetry maps {} · no alignment",
            a["cutoff"], a["atoms"], a["symmetryMaps"]
        ),
    );
    small(ui,"A search counts once per family. Multiple families can occur in one search. The representative minimizes the sum of within-family distances.");
    let groups = list(&a["families"])
        .iter()
        .map(|x| {
            let id = |key: &str| {
                r["poses"][x[key].as_u64().unwrap() as usize]["id"]
                    .as_str()
                    .unwrap_or("—")
                    .to_string()
            };
            vec![
                format!("F{}", x["id"]),
                x["support"].to_string(),
                x["leaders"].to_string(),
                list(&x["members"]).len().to_string(),
                measure(&x["diameter"]),
                id("representative"),
                id("bestRanked"),
            ]
        })
        .collect::<Vec<_>>();
    if !groups.is_empty() {
        table::show(
            ui,
            "batch families",
            &[
                "Family",
                "Searches",
                "Leaders",
                "Poses",
                "Span Å",
                "Central",
                "Best rank",
            ],
            &groups,
            None,
        );
    }
    small(ui,"Pose IDs use search.rank. Compare the members in Docking → Custom study. Reference RMSDs are withheld if the ligand mapping is incomplete.");
    if ui.button("Export analysis…").clicked() {
        *status=save("repeatability.json",&serde_json::to_vec_pretty(
            &json!({"plan":r["review"]["review"],"archive":r["archiveSHA256"],"batch":r["batch"],"analysis":a})).unwrap());
    }
}
pub(super) fn results(ui: &mut Ui, r: &J, p: &mut Protocol, pose: &mut usize, status: &mut String) {
    let a = &r["analysis"];
    let derived = p.derived["archive"].is_string() && p.derived["archive"] == r["archiveSHA256"];
    let a = if derived { &p.derived["analysis"] } else { a };
    support(ui, a, &r["review"]["reference"]);
    ui.collapsing("Search history", |ui| {
        for attempt in list(&r["attempts"]) {
            ui.label(format!(
                "Seed {} · {} · {} poses",
                attempt["seed"],
                attempt["status"].as_str().unwrap_or(""),
                attempt["count"]
            ));
            if let Some(error) = attempt["error"].as_str().filter(|e| !e.is_empty()) {
                small(ui, error);
            }
        }
        small(
            ui,
            "Full settings, logs and individual output hashes are in the saved study.",
        );
    });
    ui.horizontal_wrapped(|ui| {
        if ui.button("Save study…").clicked() {
            *status = save("study.json", &serde_json::to_vec(r).unwrap());
        }
        if ui.button("Save manifest…").clicked() {
            let mut manifest = r["review"].clone();
            if let Some(obj) = manifest["reference"].as_object_mut() {
                obj.remove("xyz");
            }
            *status = save(
                "manifest.json",
                &serde_json::to_vec_pretty(&json!({
                    "schema":"oxiranyl-manifest/1","planSummary":manifest,"batch":r["batch"],
                    "archive":r["archiveSHA256"],"analysis":r["analysis"],
                    "includes":"Plan summary and analysis only. No raw coordinates, logs or poses."
                }))
                .unwrap(),
            );
        }
    });
    small(
        ui,
        if r["inputs"].is_object() {
            "Study includes exact inputs, prepared files and results. The manifest omits coordinates."
        } else {
            "Results only · keep the source and prepared files. The manifest omits coordinates."
        },
    );
    if derived {
        ui.label("Regrouped view · study and manifest retain the original families.");
    }
    if list(&r["poses"]).is_empty() {
        return;
    }
    let groups = list(&a["families"]);
    if let Some(i) = p.family {
        if !list(&groups[i]["members"]).iter().any(|x| x == *pose) {
            p.family = None;
        }
    }
    if !groups.is_empty() {
        let label = |g: &J| {
            format!(
                "F{}  ·  {}/{} searches  ·  {} poses",
                g["id"],
                g["support"],
                a["completed"],
                list(&g["members"]).len()
            )
        };
        let all = format!("All poses  ·  {} Å cutoff", a["cutoff"]);
        let selected = p.family.map_or_else(|| all.clone(), |i| label(&groups[i]));
        appearance::dropdown(ui, "pose-families", ui.available_width(), selected, |ui| {
            ui.selectable_value(&mut p.family, None, all);
            for (i, g) in groups.iter().enumerate() {
                if ui
                    .selectable_value(&mut p.family, Some(i), label(g))
                    .on_hover_text("Show members and select the central pose")
                    .clicked()
                {
                    *pose = g["representative"].as_u64().unwrap() as usize;
                }
            }
        });
    }
    let mut ids = Vec::new();
    let mut rows = Vec::new();
    for (i, x) in list(&r["poses"]).iter().enumerate() {
        let row = &a["rows"][i];
        if p.family.is_some_and(|f| groups[f]["id"] != row["family"]) {
            continue;
        }
        ids.push(i);
        let mut cells = vec![
            x["id"].as_str().unwrap_or("—").to_string(),
            format!("{:.3}", num(&x["score"])),
            row["family"]
                .as_u64()
                .map_or("—".into(), |i| format!("F{i}")),
        ];
        if a["reference"] == true {
            cells.push(measure(&row["rmsd"]));
        }
        rows.push(cells);
    }
    let mut selected = ids.iter().position(|i| *i == *pose).unwrap_or(0);
    let mut headers = vec!["Run.rank", "kcal/mol", "Family"];
    if a["reference"] == true {
        headers.push("Ref Å");
    }
    table::show(ui, "batch poses", &headers, &rows, Some(&mut selected));
    if let Some(i) = ids.get(selected) {
        *pose = *i;
    }
    small(
        ui,
        "See Validation → Current study for rank and family comparisons.",
    );
}
#[test]
fn search_defaults_restore_after_legacy_selection() {
    let mut controls = Protocol::default();
    let mut panel = crate::ui_test::Panel::new(265.);
    panel.show(|ui: &mut Ui| {
        controls.controls(ui);
    });
    panel.click("0.7 defaults", |ui: &mut Ui| {
        controls.controls(ui);
    });
    assert_eq!(
        controls.settings(),
        json!({"runs":1,"seed":1701,"modes":5,"effort":4,"cpu":2,"cutoff":2.0})
    );
    panel.click("Repeatability", |ui: &mut Ui| {
        controls.controls(ui);
    });
    assert_eq!((controls.runs, controls.modes), (3, 10));
}

#[test]
fn changing_display_does_not_change_reviewed_inputs() {
    let mut w = Wizard::default();
    let jobs = Jobs::default();
    w.approved = true;
    w.review = json!({"review":"sample"});
    let before = w.payload(&jobs, "study_dock");
    w.box_visible = true;
    w.cloud = true;
    w.labels = true;
    assert_eq!(w.payload(&jobs, "study_dock"), before);
    w.protocol.seed += 1;
    w.invalidate();
    let after = w.payload(&jobs, "study_dock");
    assert_eq!(after["confirmed"], false);
    assert!(after["review"].is_null());
    assert_ne!(before["settings"], after["settings"]);
}

#[test]
fn archived_study_renders_family_and_seed_views() {
    let r: J = serde_json::from_str(include_str!(
        "../../../examples/tutorial/07-repeated-study.json"
    ))
    .unwrap();
    let mut state = Protocol::default();
    let mut status = String::new();
    let mut pose = 0;
    let mut panel = crate::ui_test::Panel::new(280.);
    panel.show(|ui| results(ui, &r, &mut state, &mut pose, &mut status));
    panel.label("All poses  ·  2.0 Å cutoff");
    panel.label("3 of 3 completed · 14 families");
    panel.show(|ui| review(ui, &r["review"], &r["model"], &mut status));
    panel.label("3 searches · up to 10 poses each");
    let mut wide = crate::ui_test::Panel::new(860.);
    wide.show(|ui| dashboard(ui, &r, &mut status));
    wide.label("Current study");
    wide.label("Pose families");
    assert!(status.is_empty());
}
