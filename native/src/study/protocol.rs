//! Reviewed search settings and read-only result projections.
use super::*;
mod sites;

type Site = &'static str;
fn read_site<'de, D: serde::Deserializer<'de>>(d: D) -> Result<&'static str, D::Error> {
    use serde::Deserialize;
    match String::deserialize(d)?.as_str() {
        "manual" => Ok("manual"),
        "model" => Ok("model"),
        "component" => Ok("component"),
        "residue" => Ok("residue"),
        "atom" => Ok("atom"),
        "cavity" => Ok("cavity"),
        _ => Err(serde::de::Error::custom("Unknown site")),
    }
}
#[derive(serde::Serialize, serde::Deserialize)]
pub(super) struct Protocol {
    #[serde(deserialize_with = "read_site")]
    pub site: Site,
    pub anchor: Option<usize>,
    #[serde(default)]
    pub atom: Option<usize>,
    pub query: String,
    #[serde(skip)]
    finder: sites::Finder,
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
            atom: None,
            query: String::new(),
            finder: Default::default(),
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
    #[cfg(test)]
    pub(super) fn focus_chain(&mut self,model:&J,id:String) {
        self.query.clear();
        self.finder.index(model);
        self.finder.filter_residues(id);
    }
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
pub(super) fn site_name(m: &J, site: &str, index: Option<usize>) -> String {
    match (site, index) {
        ("component", Some(i)) => format!(
            "{} · heavy-atom center",
            component_label(&m["components"][i])
        ),
        ("atom", Some(i)) => format!("{} · selected atom", residue_label(m,i)),
        ("residue", Some(i)) => format!("{} · Cα", residue_label(m, i)),
        ("cavity", Some(i)) => format!("Exploratory void {} · verify biological site",i.saturating_add(1)),
        ("cavity", None) => "Invalid void · select again".into(),
        ("model", _) => "Whole-model center · verify pocket".into(),
        _ => "Manual coordinates".into(),
    }
}

impl App {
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
                "Oxiranyl {} ({}) · 3D regenerated · seed {}",
                p["application"].as_str().unwrap_or("—"),
                p["build"].as_str().unwrap_or("—"),
                p["embeddingSeed"].as_u64().unwrap_or(1700)
            ),
        );
        small(
            ui,
            "Vina seeds vary the search. The ligand starting conformer is held fixed.",
        );
    } else {
        small(ui, "Legacy record · producing build uncertain");
    }
    if let (Some(rev),Some(date))=(p["gitCommit"].as_str(),p["buildDateUTC"].as_str()){
        small(ui,&format!("Built {date} UTC · {rev}{}",if p["dirty"]==true {" · modified"} else {""}));
    }
    super::receptor::summary(ui,model);
    ui.collapsing("Source vs prepared",|ui|{
        let inv=&p["inventory"];
        ui.label(format!("Protein · {} model heavy atoms → {} prepared",model["heavyAtoms"],p["retained"]));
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
            if !r["model"]["receptorScope"].is_object(){
                small(ui,"Historical study. Choose Use this pocket again to review receptor chains before a new search.");
            }else if ui.button("Verify inputs and reopen review").clicked(){
                task=Some(json!({"action":"study_replay","saved":r.to_string()}));
            }
            if r["model"]["receptorScope"].is_object(){
                small(ui,"Rebuilds the preparation for comparison. Requires fresh approval to run.");
            }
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
                    *status=save("families.json",&crate::provenance::export(&p.derived));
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
    if r["site"]=="cavity" {
        small(ui,"Geometric void from a 2 Å grid. Confirm the biological target, chain context and ligand coverage.");
        ui.label(format!("Source model {} · retained lining chains {}",r["cavity"]["binding"]["index"],r["cavity"]["candidate"]["chains"]));
    }
    if r["site"]=="atom" {
        if let (Some(i), Some(j))=(r["anchor"].as_u64(), r["atomIndex"].as_u64()) {
            ui.label(format!("Anchor atom · {}", model["labels"][i as usize][j as usize + 1].as_str().unwrap_or("?")));
        }
    }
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
    if a["anyHits"].is_number() && !verified_recovery(a, policy) {
        ui.colored_label(appearance::error(ui.visuals().dark_mode),
            "Recovery withheld · ranks, RMSDs or the reference policy disagree.");
    } else if a["anyHits"].is_number() {
        ui.label(format!(
            "Within {} Å of supplied reference\nRank one   {} / {}     Any rank   {} / {}",
            policy["threshold"], a["rankOneHits"], a["planned"], a["anyHits"], a["planned"]
        ));
        let lower=a["anyHits"].as_u64().unwrap_or(0).saturating_sub(a["rankOneHits"].as_u64().unwrap_or(0));
        small(ui,&format!("Lower ranks only   {lower}   ·   Best possible top-rank hits by reordering these poses   {}",a["anyHits"]));
        small(ui,"RMSD only · heavy atoms in the receptor frame. Contact recall is assessed separately for 1IEP. Independence unverified. Missing runs stay in the denominator.");
    } else {
        small(ui,"No usable reference comparison. Family recurrence measures consistency only.");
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
    let mut headers = vec!["Run", "Seed", "Status", "Poses", "Leader family"];
    let show_rmsd = verified_recovery(a, &r["review"]["reference"]);
    if show_rmsd {
        headers.extend(["Top Å", "Best Å", "Best rank", "Reference recovery"]);
    }
    let runs = list(&a["runs"])
        .iter()
        .map(|x| {
            let mut cells = vec![
                x["run"].to_string(),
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
                    recovery_outcome(x).to_owned(),
                ]);
            }
            cells
        })
        .collect::<Vec<_>>();
    table::show(ui, "batch attempts", &headers, &runs, None);
    if show_rmsd {
        small(ui, "Lower rank only means the search sampled a reference-like pose but did not rank it first. Recovery measures geometry, not affinity.");
    }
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
    if a["anyHits"].is_number() && !show_rmsd {
        small(ui, "Reopen the original archive to verify this analysis before export.");
        return;
    }
    if ui.button("Export analysis…").clicked() {
        *status=save("repeatability.json",&serde_json::to_vec_pretty(
            &json!({"exportedBy":crate::provenance::record(),"plan":r["review"]["review"],"archive":r["archiveSHA256"],"batch":r["batch"],"analysis":a})).unwrap());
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
            *status = super::save_archive("study.json",r);
        }
        if ui.button("Save manifest…").clicked() {
            let mut manifest = r["review"].clone();
            if let Some(obj) = manifest["reference"].as_object_mut() {
                obj.remove("xyz");
            }
            *status = save(
                "manifest.json",
                &serde_json::to_vec_pretty(&json!({
                    "schema":"oxiranyl-manifest/1","exportedBy":crate::provenance::record(),"planSummary":manifest,"batch":r["batch"],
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
                "F{}  ·  {}/{} runs  ·  {} poses",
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
    ui.add_space(2.);
    pose_table(ui,r,a,p.family,pose);
    small(ui,"Rank is within each run. Family support counts distinct completed runs.");
}

fn pose_table(ui: &mut Ui, r: &J, a: &J, family: Option<usize>, pose: &mut usize) {
    use egui::{pos2, vec2, Align2, FontId, Sense};
    let selected_family = family.map(|i| &a["families"][i]["id"]);
    let show_reference = a["reference"] == true;
    let width = (ui.available_width() - 9.).max(1.);
    let ink = ui.visuals().text_color();
    let muted = appearance::muted(ui.visuals().dark_mode);
    let values = |i: usize| {
        let x = &r["poses"][i];
        let row = &a["rows"][i];
        let int = |v: &J| v.as_u64().map_or("—".into(), |n| n.to_string());
        let mut cells = vec![
            int(&x["run"]),
            int(&x["rank"]),
            x["score"]
                .as_f64()
                .map_or("—".into(), |v| format!("{v:.3}")),
        ];
        if selected_family.is_none() {
            cells.push(
                row["family"]
                    .as_u64()
                    .map_or("—".into(), |n| format!("F{n}")),
            );
        }
        if show_reference {
            cells.push(measure(&row["rmsd"]));
        }
        cells
    };
    let rows: Vec<_> = (0..list(&r["poses"]).len())
        .filter(|&i| selected_family.is_none_or(|id| &a["rows"][i]["family"] == id))
        .map(|i| (i, values(i)))
        .collect();
    let mut headings = vec!["Run", "Rank", "Vina · kcal/mol"];
    if selected_family.is_none() {
        headings.push("Family");
    }
    if show_reference {
        headings.push("Ref Å");
    }
    let header_font = FontId::proportional(12.);
    let digits = FontId::monospace(13.);
    let size = |s: &str, f: &FontId| {
        ui.painter()
            .layout_no_wrap(s.into(), f.clone(), ink)
            .size()
            .x
    };
    let widths: Vec<_> = headings
        .iter()
        .enumerate()
        .map(|(j, h)| {
            rows.iter()
                .map(|(_, cells)| size(&cells[j], &digits))
                .fold(size(h, &header_font), f32::max)
        })
        .collect();
    let gap = (width - widths.iter().sum::<f32>()) / widths.len() as f32;
    let compact = gap < 8.;
    let columns = if compact { 3 } else { headings.len() };
    let gap = (width - widths[..columns].iter().sum::<f32>()) / columns as f32;
    let paint = |ui: &Ui, rect: egui::Rect, values: &[String], font: &FontId, color| {
        let mut x = rect.left() + gap * 0.5;
        for (j, s) in values.iter().take(columns).enumerate() {
            let end = x + widths[j];
            let (anchor, align) = if j == 2 || headings[j] == "Ref Å" {
                (end, Align2::RIGHT_CENTER)
            } else {
                ((x + end) * 0.5, Align2::CENTER_CENTER)
            };
            ui.painter()
                .text(pos2(anchor, rect.center().y), align, s, font.clone(), color);
            x = end + gap;
        }
    };
    ui.scope(|ui| {
        ui.spacing_mut().item_spacing.y = 3.;
        let (header, _) = ui.allocate_exact_size(vec2(width, 24.), Sense::hover());
        paint(
            ui,
            header,
            &headings.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            &header_font,
            ink,
        );
        egui::ScrollArea::vertical()
            .id_salt(("pose-grid", family))
            .max_height(216.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                for (id, cells) in rows {
                    let more = compact && cells.len() > 3;
                    let (rect, response) = ui.allocate_exact_size(
                        vec2(width, if more { 50. } else { 33. }),
                        Sense::click(),
                    );
                    let active = id == *pose;
                    let summary = headings
                        .iter()
                        .zip(&cells)
                        .map(|(h, v)| format!("{h} {v}"))
                        .collect::<Vec<_>>()
                        .join("   ·   ");
                    response.widget_info(|| {
                        egui::WidgetInfo::selected(
                            egui::WidgetType::SelectableLabel,
                            true,
                            active,
                            &summary,
                        )
                    });
                    if response.clicked() {
                        *pose = id;
                    }
                    if active || response.hovered() || response.has_focus() {
                        ui.painter().rect_filled(
                            rect,
                            8.,
                            if active {
                                ui.visuals().selection.bg_fill
                            } else {
                                ui.visuals().widgets.hovered.weak_bg_fill
                            },
                        );
                    }
                    let primary = if more {
                        rect.with_max_y(rect.top() + 28.)
                    } else {
                        rect
                    };
                    paint(ui, primary, &cells, &digits, ink);
                    if more {
                        let line = headings
                            .iter()
                            .zip(&cells)
                            .skip(3)
                            .map(|(h, v)| format!("{h}  {v}"))
                            .collect::<Vec<_>>()
                            .join("     ");
                        ui.painter().text(
                            pos2(rect.center().x, rect.bottom() - 12.),
                            Align2::CENTER_CENTER,
                            line,
                            header_font.clone(),
                            if active { ink } else { muted },
                        );
                    }
                    response
                        .on_hover_cursor(egui::CursorIcon::PointingHand)
                        .on_hover_text(summary);
                }
            });
    });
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
    for seed in [1701,1702] {
        w.review = json!({"review":"sample","embeddingSeed":seed});
        assert_eq!(w.payload(&jobs,"study_dock")["embeddingSeed"],seed);
    }
    assert_eq!(w.payload(&jobs,"study_dock")["confirmed"],false);
    w.site_confirmed=true;
    let before = w.payload(&jobs, "study_dock");
    assert_eq!(before["confirmed"],true);
    w.box_visible = true;
    w.cloud = true;
    w.labels = true;
    assert_eq!(w.payload(&jobs, "study_dock"), before);
    w.protocol.seed += 1;
    w.invalidate();
    let after = w.payload(&jobs, "study_dock");
    assert_eq!(after["confirmed"], false);
    assert!(after["review"].is_null());
    assert_eq!(after["embeddingSeed"],1700);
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

#[test]
fn independent_run_and_rank_fit_and_select_at_different_scales() {
    let study = json!({"poses":[{"run":2,"rank":2,"id":"2.2","score":-0.474},
                 {"run":3,"rank":1,"id":"3.1","score":-0.476}],
                 "analysis":{"families":[{"id":1}],"reference":true,
                      "rows":[{"family":1,"rmsd":1.34},{"family":1,"rmsd":13.78}]}});
    let original = study.clone();
    for width in [215., 260., 320., 480.] {
        for scale in [1., 1.25, 2.] {
            for family in [None, Some(0)] {
                let mut p = crate::ui_test::Panel::new(width);
                p.scale(scale);
                let mut index = 0;
                let mut draw =
                    |ui: &mut Ui| pose_table(ui, &study, &study["analysis"], family, &mut index);
                p.show(&mut draw);
                assert!(p.label("Run").right() < p.label("Rank").left());
                assert!(p.label("Rank").right() < p.label("Vina · kcal/mol").left());
                assert!((p.label("-0.474").right() - p.label("-0.476").right()).abs() < 1.);
                for (i, (text, r, clip)) in p.labels.iter().enumerate() {
                    assert!(
                        clip.expand(1.).contains_rect(*r),
                        "{text} clipped at {width} x {scale}"
                    );
                    for (other, b, _) in &p.labels[..i] {
                        assert!(
                            !r.shrink(0.1).intersects(*b),
                            "{text} overlaps {other} at {width} x {scale}"
                        );
                    }
                }
                p.click("-0.476", &mut draw);
                assert_eq!(index, 1);
                assert_eq!(study, original);
            }
        }
    }
}

// Mirror the archived reference rule. The adjustable clustering cutoff is independent.
const REFERENCE_ANGSTROMS: f64 = 2.0;

pub(super) fn recovery_summary(ui:&mut Ui,r:&J,index:usize){
    let policy=&r["review"]["reference"];
    if !policy.is_object(){return}
    let a=&r["analysis"];
    if !verified_recovery(a,policy){
        small(ui,"Reference recovery unavailable · check the run and reference mapping in Validation.");
        return
    }
    ui.collapsing(format!("Reference recovery · {} / {} searches",a["anyHits"],a["planned"]),|ui|{
        super::reference_delta::show(ui,r,index);
        ui.separator();
        small(ui,"Heavy-atom RMSD in the receptor frame · symmetry mapped · no ligand fitting. Recovery does not establish affinity.");
        for x in list(&a["runs"]){
            ui.strong(format!("Run {} · seed {}",x["run"],x["seed"]));
            ui.label(format!("{} · {}",x["status"].as_str().unwrap_or("Unknown"),recovery_outcome(x)));
            if x["bestRank"].is_number(){
                ui.label(format!("First {} Å · best {} Å at rank {}",measure(&x["leaderRmsd"]),measure(&x["bestRmsd"]),x["bestRank"]));
            }
        }
    });
}

fn verified_recovery(a: &J, policy: &J) -> bool {
    let runs = list(&a["runs"]);
    let rows = list(&a["rows"]);
    if !policy.is_object() || policy.get("threshold").is_some_and(|x| x.as_f64() != Some(REFERENCE_ANGSTROMS))
        || a["reference"] != true || runs.is_empty() || a["planned"] != runs.len()
    {
        return false;
    }
    let (mut cursor, mut leaders, mut hits, mut completed) = (0, 0usize, 0usize, 0usize);
    for (idx, run) in runs.iter().enumerate() {
        let number = idx + 1;
        if run["run"] != number {
            return false;
        }
        if run["status"] != "complete" {
            if !matches!(run["status"].as_str(), Some("failed" | "cancelled" | "skipped"))
                || run["count"] != 0 || run.get("firstHit").is_some() {
                return false;
            }
            continue;
        }
        let Some(n @ 1..=20) = run["count"].as_u64() else { return false };
        let mut best = f64::INFINITY;
        let mut best_rank = 0;
        let mut first = None;
        for rank in 1..=n {
            let Some(row) = rows.get(cursor) else { return false };
            let Some(value) = row["rmsd"].as_f64() else { return false };
            if !value.is_finite() || value < 0. || row["id"] != format!("{number}.{rank}")
                || (rank == 1 && run["leaderRmsd"].as_f64() != Some(value)) {
                return false;
            }
            if value < best {
                best = value;
                best_rank = rank;
            }
            if value <= REFERENCE_ANGSTROMS && first.is_none() {
                first = Some(rank);
            }
            cursor += 1;
        }
        if run["bestRank"] != best_rank || run["bestRmsd"].as_f64() != Some(best)
            || run.get("firstHit") != Some(&json!(first)) {
            return false;
        }
        leaders += usize::from(first == Some(1));
        hits += usize::from(first.is_some());
        completed += 1;
    }
    cursor == rows.len() && a["completed"] == completed && a["rankOneHits"] == leaders
        && a["anyHits"] == hits && completed > 0
}

fn recovery_outcome(run: &J) -> &'static str {
    if run["status"] != "complete" {
        return "Incomplete";
    }
    match run["firstHit"].as_u64() {
        Some(1) => "Top rank",
        Some(_) => "Lower rank only",
        None => "No hit",
    }
}

#[test]
fn reference_summary_requires_all_original_ranked_distances() {
    let policy = json!({"threshold":2.0});
    let a = json!({"reference":true,"planned":2,"completed":1,"rankOneHits":0,"anyHits":1,
        "runs":[{"run":1,"status":"complete","count":3,"bestRank":3,"bestRmsd":1.1,"leaderRmsd":3.5,"firstHit":2},
                {"run":2,"status":"failed","count":0}],
        "rows":[{"id":"1.1","rmsd":3.5},{"id":"1.2","rmsd":2.0},{"id":"1.3","rmsd":1.1}]});
    assert!(verified_recovery(&a,&policy));
    assert_eq!(recovery_outcome(&a["runs"][0]),"Lower rank only");
    assert_eq!(recovery_outcome(&a["runs"][1]),"Incomplete");
    assert!(!verified_recovery(&a,&json!({"threshold":3.0})));
    for (key, value) in [("firstHit",json!(1)),("firstHit",J::Null),("firstHit",json!(4)),
        ("bestRank",json!(2)),("bestRmsd",json!(4.0)),("leaderRmsd",json!(-1.0)),("count",json!(2))] {
        let mut broken = a.clone();
        broken["runs"][0][key] = value;
        assert!(!verified_recovery(&broken,&policy));
    }
    let mut broken = a.clone();
    broken["anyHits"] = 2.into();
    assert!(!verified_recovery(&broken,&policy));
}
