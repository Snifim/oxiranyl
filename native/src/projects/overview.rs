//! The comparison uses a separate draft. A selection never authorizes a campaign.
use super::*;

#[derive(Default)]
pub(super) struct Desk {
    partner: String,
    reference: String,
    series: J,
}

impl Desk {
    pub(super) fn reference(&self) -> &str { &self.reference }

    fn selection(&self, p: &J, id: &str) -> J {
        json!({"project":p["id"],"rev":p["rev"],"states":[id,self.partner],"reference":self.reference})
    }

    pub(super) fn accept(&mut self, p: &J, id: &str, request: &J, series: J) -> bool {
        let ok = request == &self.selection(p, id)
            && p["id"].is_string()
            && !id.is_empty()
            && !self.partner.is_empty()
            && self.partner != id
            && series["project"] == p["id"]
            && series["rev"] == p["rev"]
            && series["contrast"]["a"] == id
            && series["contrast"]["b"] == self.partner
            && list(&series["states"]).len() == 2
            && series["states"][0]["state"] == id
            && series["states"][1]["state"] == self.partner
            && (if self.reference.is_empty() {
                series["contrast"]["reference"].is_null()
            } else {
                series["contrast"]["reference"] == self.reference
            });
        self.series = if ok { series } else { J::Null };
        ok
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        p: &J,
        state: &J,
        page: &mut usize,
        job: &mut J,
        status: &mut String,
    ) {
        let id = val(&state["id"]);
        let records = list(&p["results"]);
        let n = |kind: &str| {
            records
                .iter()
                .filter(|r| r["state"] == id && r["kind"] == kind)
                .count()
        };
        let observations: Vec<_> = list(&p["assays"])
            .iter()
            .filter(|a| a["row"]["state"] == id)
            .collect();
        let proxy = observations
            .iter()
            .filter(|a| a["row"]["scope"] == "compound")
            .count();
        ui.strong("Research overview");
        ui.label(format!(
            "State {} · Revision {} · {}",
            short(&state["id"]),
            p["rev"],
            val(&state["properties"]["formula"])
        ));
        ui.weak(val(&state["canonical"]));
        for warning in list(&state["warnings"]) {
            ui.colored_label(ui.visuals().warn_fg_color, val(warning));
        }
        if let Some(parent) = list(&p["states"])
            .iter()
            .find(|s| s["id"] == state["parent"])
        {
            ui.label(format!(
                "Derived from {} · {}",
                val(&parent["name"]),
                short(&parent["id"])
            ));
        }
        egui::Frame::group(ui.style()).corner_radius(12).inner_margin(12).show(ui,|ui|{
            ui.set_width(ui.available_width());
            ui.strong("Measured");
            ui.label(format!("{} specific to state · {} whole compound",observations.len()-proxy,proxy));
            ui.strong("Modeled · saved revisions");
            ui.label(format!("{} BBB reports · {} docking studies · {} MD records",n("bbb"),n("study"),n("evidence")));
            if n("evidence")>0 {
                small(ui,"MD summaries only. Verify diagnostics in Studies and keep trajectories separately.");
            }
            if observations.is_empty() {
                small(ui,"No observed endpoint here. Add an assay before comparing activity.");
            }else if proxy>0{
                small(ui,"Compound measurements use this state as a descriptor proxy.");
            }
            ui.horizontal_wrapped(|ui|{
                for (name,destination) in [("Structure",0),("Measurements",3),("Studies",2),("Open SAR",5),("BBB forms",7)] {
                    if ui.button(name).clicked(){*page=destination;}
                }
            });
            ui.horizontal_wrapped(|ui|{
                if ui.button("Inspect this state").clicked(){
                    *job=json!({"op":"draft_series","states":[id],"reference":""});
                }
                for (name,destination) in [("Open in Workspace","workspace"),("Review BBB","bbb"),("Set up docking","docking")] {
                    if ui.button(name).clicked(){*job=json!({"op":"open","state":id,"destination":destination});}
                }
            });
        });
        ui.add_space(8.);
        ui.strong(format!("A   {}   ·   Compare with B", val(&state["name"])));
        if list(&p["states"]).len() < 2 {
            ui.label("Add a second chemical state in Compounds to compare.");
            return;
        }
        let old = self.partner.clone();
        let label = |s: &J| format!("{} · {}", val(&s["name"]), short(&s["id"]));
        let selected = list(&p["states"])
            .iter()
            .find(|s| s["id"] == self.partner)
            .map(label)
            .unwrap_or_else(|| "Choose a second state".into());
        appearance::dropdown(
            ui,
            "research_partner",
            ui.available_width(),
            selected,
            |ui| {
                for s in list(&p["states"]).iter().filter(|s| s["id"] != id) {
                    ui.selectable_value(&mut self.partner, val(&s["id"]).into(), label(s));
                }
            },
        );
        if old != self.partner {
            self.reference.clear();
            self.series = J::Null;
        }
        if self.partner.is_empty() {
            return;
        }
        let options: Vec<_> = list(&p["assays"])
            .iter()
            .filter(|r| r["row"]["state"] == id || r["row"]["state"] == self.partner)
            .collect();
        let caption = |item: &J| {
            let r = &item["row"];
            format!(
                "{} · {} {} · {} · {} · {}",
                if r["state"] == id { "A" } else { "B" },
                val(&r["target"]),
                val(&r["endpoint"]),
                val(&r["assay"]),
                val(&r["conditions"]),
                short(&item["id"])
            )
        };
        let before = self.reference.clone();
        ui.label("Measurement context");
        let selected = options
            .iter()
            .find(|a| a["id"] == self.reference)
            .map(|a| caption(a))
            .unwrap_or_else(|| "No activity comparison".into());
        appearance::dropdown(
            ui,
            "research_anchor",
            ui.available_width(),
            selected,
            |ui| {
                ui.selectable_value(&mut self.reference, String::new(), "No activity comparison");
                for row in options {
                    ui.selectable_value(&mut self.reference, val(&row["id"]).into(), caption(row));
                }
            },
        );
        if self.reference != before {
            self.series = J::Null;
        }
        if ui.button("Compare A and B").clicked() {
            self.series = J::Null;
            *job = self.selection(p, id);
            job["op"] = "series_report".into();
        }
        small(ui,"Rechecks the project-wide measurement ledger and saved study links. No new docking or prediction.");
        if !self.series.is_null() {
            if p["archived"] != true && ui.button("Plan a study with A and B").clicked() {
                *job = self.selection(p, id);
                job["op"] = "draft_series".into();
            }
            small(ui,"A new draft keeps this order and assay. Choose your receptor and review the site before any searches.");
            campaign::series(ui, &self.series, job, status);
        }
    }
}

pub(super) fn contrast(ui: &mut Ui, pair: &J) {
    if !pair.is_object() {
        return;
    }
    egui::Frame::new()
        .fill(appearance::colors(ui).raised)
        .corner_radius(12)
        .inner_margin(12)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.strong(format!(
                "A {} → B {} · B minus A",
                short(&pair["a"]),
                short(&pair["b"])
            ));
            for reason in list(&pair["reasons"]) {
                ui.label(val(reason));
            }
            if pair["scope"] == "compound" {
                ui.label("Compound measurements · selected states are descriptor proxies only.");
            }
            let activity = &pair["activity"];
            if activity.is_object() {
                ui.label(format!(
                    "p{}    {:.3} → {:.3}    Δ {:+.3}",
                    val(&activity["endpoint"]),
                    num(&activity["a"]),
                    num(&activity["b"]),
                    num(&activity["delta"])
                ));
                for (letter, reading) in ["A", "B"].iter().zip(list(&activity["readings"])) {
                    small(ui, &format!("{letter}   {}", val(reading)));
                }
                let t = &pair["transformation"];
                if t.is_object() {
                    ui.label(format!(
                        "Fingerprint similarity   {:.3}{}",
                        num(&t["tanimoto"]),
                        if t["cliff"] == true {
                            " · Candidate activity cliff"
                        } else {
                            ""
                        }
                    ));
                    if let [_, left, right] = list(&t["change"]) {
                        ui.label(format!("Single cut   {} → {}", val(left), val(right)));
                    } else {
                        small(ui, "No unique single-cut transformation.");
                    }
                }
            }
            small(ui, val(&pair["limits"]));
            for d in list(&pair["descriptors"]) {
                if let Some((_, name)) = DESCRIPTORS.iter().find(|(key, _)| d["key"] == *key) {
                    ui.label(format!(
                        "{name}   {} → {}   ({:+.3})",
                        number(&d["a"]),
                        number(&d["b"]),
                        num(&d["delta"])
                    ));
                }
            }
        });
}

#[test]
fn reject_old_partner_revision_or_assay() {
    let mut desk = Desk {
        partner: "B".into(),
        reference: "m".into(),
        ..Default::default()
    };
    let p = json!({"id":"test","rev":1});
    let req = desk.selection(&p, "A");
    let report = json!({"project":"test","rev":1,"contrast":{"a":"A","b":"B","reference":"m"},"states":[{"state":"A"},{"state":"B"}]});
    assert!(desk.accept(&p, "A", &req, report.clone()));
    assert!(!desk.accept(&p, "B", &req, report.clone()));
    assert!(desk.series.is_null());
    assert!(!desk.accept(&json!({"id":"test","rev":2}), "A", &req, report.clone()));
    desk.reference.clear();
    assert!(!desk.accept(&p, "A", &req, report));
}

#[test]
fn comparisons_and_navigation_do_not_run_jobs_on_entry() {
    for w in [340., 900.] {
        let mut panel = crate::ui_test::Panel::new(w);
        let mut desk = Desk {
            partner: "B".into(),
            ..Default::default()
        };
        let p = json!({"id":"project","rev":2,"states":[{"id":"A","name":"First"},{"id":"B","name":"Second"}],
        "assays":[{"row":{"state":"A","scope":"compound"}},{"row":{"state":"B","scope":"state"}}]});
        let mut job = J::Null;
        let mut page = 9;
        let mut status = String::new();
        let mut draw =
            |ui: &mut Ui| desk.show(ui, &p, &p["states"][0], &mut page, &mut job, &mut status);
        panel.show(&mut draw);
        panel.label("0 specific to state · 1 whole compound");
        panel.click("Studies", &mut draw);
        assert_eq!(page, 2);
        assert!(job.is_null());
    }
}

#[test]
fn reselecting_the_same_state_preserves_a_completed_pair() {
    for w in [340., 900.] {
        let mut view = Projects::default();
        view.accept(json!({"op":"catalog","current":{"id":"p","rev":1,"name":"Demo","states":[
            {"id":"alpha","name":"First","canonical":"CCO"},{"id":"bravo","name":"Second","canonical":"CO"}],
            "assays":[{"id":"m","row":{"state":"alpha","scope":"state"}}],"results":[]}}));
        view.page = 9;
        view.overview.partner = "bravo".into();
        view.overview.reference = "m".into();
        let p = &view.data["current"];
        let req = view.overview.selection(p, "alpha");
        let report = json!({"project":"p","rev":1,"contrast":{"a":"alpha","b":"bravo","reference":"m"},
            "states":[{"state":"alpha"},{"state":"bravo"}]});
        assert!(view.overview.accept(p, "alpha", &req, report));
        let mut panel = crate::ui_test::Panel::new(w);
        panel.click("First  ·  #1", |ui| {
            assert!(view.draw(ui, None, false).is_null());
        });
        assert!(view.overview.series.is_object());
        panel.key(egui::Key::Enter, |ui| {
            assert!(view.draw(ui, None, false).is_null());
        });
        assert_eq!(view.overview.reference, "m");
        panel.click("Plan a study with A and B", |ui| {
            assert!(view.draw(ui, None, false).is_null());
        });
        assert_eq!(view.page, 8);
        let draft = view.campaign.inspect();
        assert_eq!(draft["states"], json!(["alpha", "bravo"]));
        assert_eq!(draft["reference"], "m");
        assert_eq!(draft["templates"], json!([]));
        assert!(draft["confirmed"].is_null());
        view.page = 9;
        panel.click("Second  ·  #2", |ui| {
            assert!(view.draw(ui, None, false).is_null());
        });
        assert!(view.overview.series.is_null());
        assert!(view.overview.partner.is_empty());
        let mut single = J::Null;
        panel.click("Inspect this state", |ui| {
            let request = view.draw(ui, None, false);
            if !request.is_null() {
                single = request;
            }
        });
        assert_eq!(single["states"], json!(["bravo"]));
        assert_eq!(single["op"], "series_report");
        assert_eq!(single["reference"], "");
    }
}
