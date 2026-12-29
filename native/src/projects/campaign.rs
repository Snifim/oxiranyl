//! Reviewed, reproducible combinations of chemical states and receptor templates.
use super::*;

pub(super) struct Campaign {
    states: Vec<String>,
    templates: Vec<String>,
    starts: i32,
    runs: i32,
    effort: i32,
    seed: i32,
    reference: String,
    plan: J,
    series: J,
    confirm: bool,
    pub(super) receipt: J,
}
impl Default for Campaign {
    fn default() -> Self {
        Self {
            states: vec![],
            templates: vec![],
            starts: 1,
            runs: 3,
            effort: 4,
            seed: 1701,
            reference: String::new(),
            plan: J::Null,
            series: J::Null,
            receipt: J::Null,
            confirm: false,
        }
    }
}

fn select(ids: &mut Vec<String>, ui: &mut Ui, id: &str, label: String) {
    let mut active = ids.iter().any(|x| x == id);
    if ui.checkbox(&mut active, label).changed() {
        if active {
            ids.push(id.into());
        } else {
            ids.retain(|x| x != id);
        }
    }
}
fn export(ui: &mut Ui, status: &mut String, key: &str, doc: &J) {
    if ui.button("Save JSON…").clicked() {
        if let Ok(bytes) = serde_json::to_vec_pretty(doc) {
            *status = dialogs::save_owned(&format!("{key}.json"), bytes);
        }
    }
}
fn identity(p: &J, id: &J) -> String {
    let item = list(&p["states"]).iter().find(|s| s["id"] == *id);
    format!("{} · {}", item.map_or("", |s| val(&s["name"])), short(id))
}

impl Campaign {
    pub(super) fn one_state(&mut self, id: &str, results: &J) {
        self.invalidate();
        self.reference.clear();
        self.receipt = J::Null;
        self.states = vec![id.to_owned()];
        self.templates.clear();
        let studies = list(results)
            .iter()
            .filter(|r| r["kind"] == "study")
            .collect::<Vec<_>>();
        if studies.len() == 1 {
            self.templates.push(val(&studies[0]["id"]).to_owned());
        }
        self.starts = 1;
    }
    pub(super) fn invalidate(&mut self) {
        self.plan = J::Null;
        self.series = J::Null;
        self.confirm = false;
    }
    fn draft(&self) -> J {
        json!({"states":self.states,"templates":self.templates,"starts":self.starts,"reference":self.reference,
            "settings":{"runs":self.runs,"seed":self.seed,"effort":self.effort,"cpu":2,"modes":5}})
    }
    pub(super) fn accept(&mut self, p: &J, r: J) {
        let dst = if r["op"] == "campaign_plan" {
            &mut self.plan
        } else {
            &mut self.series
        };
        let payload = if r["op"] == "campaign_plan" {
            &r["campaign"]
        } else {
            &r["series"]
        };
        if payload["project"] == p["id"] && payload["rev"] == p["rev"] && p["id"].is_string() {
            *dst = payload.clone();
        }
        self.confirm = false;
    }
    pub(super) fn show(&mut self, ui: &mut Ui, p: &J, job: &mut J, status: &mut String) {
        if !self.receipt.is_null() {
            ui.horizontal_wrapped(|ui| {
                ui.strong("Last campaign");
                export(ui, status, "campaign-receipt", &self.receipt);
            });
            for c in list(&self.receipt["ledger"]) {
                cell(ui, p, c);
            }
        }
        ui.heading("Chemical series");
        ui.weak("Select up to 12 chemical states to compare measured activity, docked poses and linked trajectories.");
        let before = self.draft();
        let states = list(&p["states"]);
        if states.is_empty() {
            ui.label("Add a structure in Compounds to begin.");
            return;
        }
        let palette = appearance::colors(ui);
        egui::Frame::new()
            .fill(palette.raised)
            .corner_radius(12)
            .inner_margin(12)
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.horizontal_wrapped(|ui| {
                    ui.strong(format!("{} selected", self.states.len()));
                    if states.len() <= 12 && ui.small_button("Select all").clicked() {
                        self.states = states.iter().map(|s| val(&s["id"]).to_owned()).collect();
                    }
                    if !self.states.is_empty() && ui.small_button("Clear selection").clicked() {
                        self.states.clear();
                    }
                });
                ui.separator();
                egui::ScrollArea::vertical()
                    .id_salt("campaign_states")
                    .max_height(188.)
                    .show(ui, |ui| {
                        for s in states {
                            ui.push_id(val(&s["id"]), |ui| {
                                ui.horizontal_wrapped(|ui| {
                                    select(
                                        &mut self.states,
                                        ui,
                                        val(&s["id"]),
                                        val(&s["name"]).to_owned(),
                                    );
                                    ui.monospace(val(&s["properties"]["formula"]));
                                    let n = |rows: &J| {
                                        list(rows)
                                            .iter()
                                            .filter(|r| {
                                                r["state"] == s["id"]
                                                    || r["row"]["state"] == s["id"]
                                            })
                                            .count()
                                    };
                                    let count = |n: usize, term: &str| {
                                        format!("{n} {term}{}", if n == 1 { "" } else { "s" })
                                    };
                                    ui.weak(format!(
                                        "{}   ·   {}   ·   Record {}   ·   {}",
                                        count(n(&p["assays"]), "observation"),
                                        count(n(&p["results"]), "result"),
                                        s["binding"]["record"].as_u64().unwrap_or(0) + 1,
                                        short(&s["id"])
                                    ));
                                });
                            });
                        }
                    });
            });
        if self.states.len() > 12 {
            ui.label("Select at most 12 states.");
        }
        if json!(self.states) != before["states"] {
            self.reference.clear();
        }
        if self.states.is_empty() {
            self.invalidate();
            return;
        }
        let obs = list(&p["assays"])
            .iter()
            .filter(|x| self.states.iter().any(|id| x["row"]["state"] == *id))
            .collect::<Vec<_>>();
        if !obs.is_empty() {
            ui.collapsing("Match an assay context", |ui| {
                ui.selectable_value(&mut self.reference, String::new(), "All observations");
                for a in obs {
                    let r = &a["row"];
                    ui.selectable_value(
                        &mut self.reference,
                        val(&a["id"]).to_owned(),
                        format!(
                            "{} · {} · {} {}{} {} · {} · {} · Replicate {} · {}",
                            identity(p, &r["state"]),
                            val(&r["target"]),
                            val(&r["endpoint"]),
                            val(&r["qualifier"]),
                            val(&r["value"]),
                            val(&r["unit"]),
                            val(&r["material"]),
                            val(&r["construct"]),
                            val(&r["replicate"]),
                            short(&a["id"])
                        ),
                    );
                }
            });
        }
        if ui
            .add_enabled(
                self.states.len() <= 12,
                egui::Button::new("Compare selected states"),
            )
            .clicked()
        {
            *job = self.draft();
            job["op"] = "series_report".into();
        }
        if self.draft() != before {
            self.series = J::Null;
            self.plan = J::Null;
            self.confirm = false;
        }
        if !self.series.is_null() {
            series(ui, &self.series, job, status);
        }
        if p["archived"] == true {
            return;
        }
        ui.add_space(12.);
        ui.separator();
        ui.heading("Receptor ensemble");
        ui.weak("Use verified portable studies as rigid receptor and site templates. Reference ligands are excluded.");
        let mut available = false;
        for a in list(&p["results"]).iter().filter(|a| a["kind"] == "study") {
            available = true;
            select(
                &mut self.templates,
                ui,
                val(&a["id"]),
                format!(
                    "{}   ·   Receptor {}   ·   Template {}",
                    identity(p, &a["state"]),
                    short(&a["summary"]["receptor"]),
                    short(&a["id"])
                ),
            );
        }
        if !available {
            ui.label("Attach a study saved with inputs in Studies to reuse its receptor and box.");
            return;
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Starting conformers");
            ui.add(egui::DragValue::new(&mut self.starts).range(1..=3));
            ui.label("Searches each");
            ui.add(egui::DragValue::new(&mut self.runs).range(1..=8));
            ui.label("First seed");
            ui.add(egui::DragValue::new(&mut self.seed).range(1..=2_000_000_000));
            ui.label("Effort");
            ui.add(egui::DragValue::new(&mut self.effort).range(1..=32));
        });
        if self.draft() != before {
            self.plan = J::Null;
            self.confirm = false;
        }
        let n = self.templates.len() * self.states.len() * self.starts as usize;
        let searches = n * self.runs as usize;
        ui.weak(format!(
            "{n} combinations  ·  {searches} searches  ·  Up to 5 poses each  ·  2 CPU threads"
        ));
        if self.templates.len() > 4 {
            ui.label("Select at most four receptor templates.");
        }
        if ui
            .add_enabled(
                self.templates.len() <= 4 && (1..=12).contains(&n) && searches <= 36,
                egui::Button::new("Review preparation"),
            )
            .clicked()
        {
            *job = self.draft();
            job["op"] = "campaign_plan".into();
            self.plan = J::Null;
            self.confirm = false;
        }
        if n > 12 || searches > 36 {
            ui.label("Use at most 12 combinations and 36 searches.");
        }
        if self.plan.is_null() {
            return;
        }
        for s in list(&self.plan["states"]) {
            ui.strong(val(&s["label"]));
            ui.label(val(&s["canonical"]));
            for note in list(&s["warnings"]) {
                ui.label(val(note));
            }
        }
        for t in list(&self.plan["templates"]) {
            ui.label(format!(
                "Template {}   ·   Center {} Å   ·   Side {} Å",
                short(&t["id"]),
                t["box"],
                number(&t["side"])
            ));
            ui.label(format!(
                "Site source   {}   ·   Inherited box",
                val(&t["site"])
            ));
            if t["component"].is_object() {
                ui.weak(format!(
                    "Component-derived site · {} · Site location already known",
                    t["component"]
                ));
            }
            ui.weak(format!(
                "Exclusions {}   ·   Chains {}",
                t["excluded"],
                if t["scope"]["selection"].is_null() {
                    "Legacy · check chains in source".to_owned()
                } else {
                    t["scope"]["selection"].to_string()
                }
            ));
        }
        for c in list(&self.plan["cells"]) {
            cell(ui, p, c);
        }
        export(ui, status, "campaign-plan", &self.plan);
        if self.plan["searches"].as_u64().unwrap_or(0) == 0 {
            return;
        }
        ui.weak("Different embedding seeds can give identical conformers. Complete matches are skipped. Each new study is saved separately. Cancelling keeps committed results.");
        ui.checkbox(
            &mut self.confirm,
            "I reviewed the chemical states, assemblies, exclusions and boxes",
        );
        if ui
            .add_enabled(
                self.confirm,
                egui::Button::new(format!("Start {} searches", self.plan["searches"])),
            )
            .clicked()
        {
            *job = self.draft();
            job["op"] = "campaign_run".into();
            job["review"] = self.plan["review"].clone();
            job["confirmed"] = true.into();
            self.confirm = false;
            self.plan = J::Null;
        }
    }
}

fn cell(ui: &mut Ui, p: &J, c: &J) {
    ui.label(format!(
        "{}   ·   Template {}   ·   Embed {}   ·   {}",
        identity(p, &c["state"]),
        short(&c["template"]),
        c["embeddingSeed"],
        val(&c["status"])
    ));
    if c["reason"].is_string() {
        ui.weak(val(&c["reason"]));
    } else {
        ui.weak(format!(
            "{}   ·   Charge {}   ·   Prepared {}   ·   {}",
            val(&c["formula"]),
            c["charge"],
            short(&c["prepared"]),
            if c["mapped"] == true {
                "Unique map"
            } else {
                "Equivalent atom maps"
            }
        ));
    }
    for a in list(&c["attempts"]) {
        ui.label(format!(
            "Seed {} · {} · {} poses   {}",
            a["seed"],
            val(&a["status"]),
            a["count"],
            val(&a["error"])
        ));
    }
}

fn sar_heading(sar: &J) -> Option<String> {
    let reason = val(&sar["withheld"]).trim();
    if !reason.is_empty() {
        return Some(format!("Comparison withheld · {reason}"));
    }
    let c = &sar["context"];
    if !c.is_object() {
        return None;
    }
    let mut fields = vec!["Reference measurement"];
    for key in ["target", "endpoint", "assay", "species", "construct", "conditions", "time", "material", "source"] {
        let field = val(&c[key]).trim();
        if !field.is_empty() {
            fields.push(field);
        }
    }
    if let Some(scope) = sar["scope"].as_str() {
        fields.push(scope);
    }
    Some(fields.join("   ·   "))
}

#[test]
fn withheld_reference_has_priority_over_context() {
    let mut sar = serde_json::json!({"context":{"target":"Mock","species":"synthetic"},"withheld":"Review units"});
    assert_eq!(sar_heading(&sar).unwrap(), "Comparison withheld · Review units");
    sar["withheld"] = J::Null;
    assert!(sar_heading(&sar).unwrap().contains("synthetic"));
    assert!(sar_heading(&J::Null).is_none());
}

pub(super) fn series(ui: &mut Ui, r: &J, job: &mut J, status: &mut String) {
    ui.add_space(8.);
    ui.horizontal_wrapped(|ui| {
        ui.heading(format!("Series · revision {}", r["rev"]));
        export(ui, status, "series-evidence", r);
    });
    ui.weak(val(&r["limits"]));
    overview::contrast(ui,&r["contrast"]);
    if let Some(heading) = sar_heading(&r["sar"]) {
        ui.label(heading);
    }
    for s in list(&r["states"]) {
        ui.add_space(6.);
        egui::Frame::group(ui.style()).corner_radius(12).inner_margin(12).show(ui,|ui|{
            ui.set_width(ui.available_width());
            ui.strong(format!("{}   ·   {}",val(&s["name"]),short(&s["state"])));
            ui.weak(val(&s["canonical"]));
            for warning in list(&s["warnings"]) {ui.label(val(warning));}
            let b=&s["bbb"];
            if b["status"]=="Exploratory" {
                ui.label(format!("Saved BBB · 0.24    {}    ·    Raw {}    ·    Similarity {}",val(&b["label"]),number(&b["score"]),number(&b["similarity"])));
                if b["usedForFit"]==true {ui.weak("Training parent match · Review form and training overlap.");}
                ui.weak("Historical classification only. Evaluate each chemical state separately.");
            } else if b.is_object(){
                ui.weak(format!("BBB   ·   {}    {}",val(&b["status"]),val(&b["reason"])));
            } else {ui.weak("No saved BBB report for this state");}
            for a in list(&s["assays"]) {
                let row=&a["row"];
                ui.label(format!("{}  ·  {}  {}  ·  {}",val(&row["target"]),val(&row["endpoint"]),val(&a["label"]),val(&row["material"])));
                let scope=if row["scope"]=="compound" {"Compound"}else{"State"};
                ui.weak(format!("{scope}  ·  {}  ·  {}",val(&row["assay"]),val(&row["source"])));
                if let Some(l)=list(&r["sar"]["ledger"]).iter().find(|l|l["id"]==a["id"]){ui.weak(val(&l["disposition"]));}
            }
            if list(&s["assays"]).is_empty(){ui.weak("No recorded measurements");}
            ui.label(format!("{} poses   ·   {} with MD   ·   {} distinct batches",s["counts"]["poses"],s["counts"]["linkedPoses"],s["counts"]["batches"]));
            for a in list(&s["archives"]) {
                ui.push_id(val(&a["archive"]),|ui|{
                    ui.collapsing(format!("Archive {}   ·   Receptor {}   ·   Embed {}",short(&a["archive"]),short(&a["receptor"]),a["embeddingSeed"]),|ui|{
                        if a["topHits"].is_number(){
                            ui.label(format!("Reference RMSD hits   ·   First {}   ·   Any rank {}   ·   {} planned searches",a["topHits"],a["anyHits"],list(&a["attempts"]).len()));
                        } else {ui.weak("Reference recovery unavailable");}
                        for t in list(&a["attempts"]) {
                            ui.weak(format!("Run {}   ·   Seed {}   ·   {}   ·   {} poses",t["run"],t["seed"],val(&t["status"]),t["count"]));
                        }
                        for pose in list(&a["poses"]) {
                            ui.horizontal_wrapped(|ui|{
                                if ui.button(format!("Run {} · Pose {}",pose["run"],pose["rank"])).clicked() {
                                    *job=json!({"op":"pose","state":s["state"],"id":a["id"],"pose":pose["id"]});
                                }
                                ui.label(format!("{} kcal/mol  ·  Family {}  ·  {} batches",number(&pose["score"]),number(&pose["family"]),list(&pose["batches"]).len()));
                            });
                            for batch in list(&pose["batches"]) {
                                for snap in list(&batch["snapshots"]) {
                                    ui.weak(format!("Batch {} · Saved revision {}",val(&batch["key"]),short(&snap["revision"])));
                                    for run in list(&snap["runs"]) {
                                        ui.label(format!("{} K   ·   Seed {}   ·   {}",run["temperature"],run["seed"],val(&run["status"])));
                                    }
                                }
                            }
                        }
                    });
                });
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn saved_pocket_picks_a_single_template_without_reusing_authority() {
        let mut c = Campaign::default();
        let study = json!({"kind":"study","id":"one","state":"A","summary":{"receptor":"digest"}});
        c.plan = json!({"review":"old"});
        c.confirm = true;
        c.one_state("B", &json!([study]));
        assert_eq!(c.states, ["B"]);
        assert_eq!(c.templates, ["one"]);
        assert!(c.plan.is_null() && !c.confirm);
        c.one_state("B", &json!([study,{"kind":"study","id":"two"}]));
        assert!(c.templates.is_empty());
        let project = json!({"id":"mock","rev":3,"states":[{"name":"Demo","id":"B","binding":{"record":0}}],
            "results":[study],"assays":[]});
        c.accept(
            &project,
            json!({"op":"campaign_plan","campaign":{"project":"mock","rev":2}}),
        );
        assert!(c.plan.is_null());
        for width in [310., 480., 920.] {
            let mut panel = crate::ui_test::Panel::new(width);
            let mut sent = Vec::new();
            let mut draw = |ui: &mut Ui| {
                let mut job = J::Null;
                c.show(ui, &project, &mut job, &mut String::new());
                if !job.is_null() {
                    sent.push(job);
                }
            };
            panel.click("Compare selected states", &mut draw);
            panel.click("Clear selection", &mut draw);
            panel.click("Select all", &mut draw);
            assert_eq!(sent.len(), 1);
            assert_eq!(sent[0]["states"], json!(["B"]));
            assert_eq!(sent[0]["op"], "series_report");
        }
    }
}
