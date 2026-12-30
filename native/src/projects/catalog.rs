//! Selecting a saved project and creating a project are separate operations.
use super::*;

impl Projects {
    // A catalog read with an explicit null project returns headers only. In
    // particular, it has no authority to replace a draft or clear a selection.
    pub(super) fn accept_index(&mut self, reply: &mut J) -> bool {
        if reply["op"] != "catalog" || !reply["current"].is_null() {
            return false;
        }
        let Some(rows) = reply["catalog"].as_array() else {
            self.status = "Could not refresh the project list. Previous view retained.".into();
            return true;
        };
        let active = &self.data["current"];
        let stale = active["id"].is_string()
            && !rows
                .iter()
                .any(|r| r["id"] == active["id"] && r["rev"] == active["rev"]);
        self.data["catalog"] = reply["catalog"].take();
        if stale {
            self.manage = true;
            self.status = "Saved revision changed or unavailable. Draft retained. Check the project list before saving.".into();
        } else {
            self.status = String::new();
        }
        true
    }

    pub(super) fn catalog_ui(&mut self, ui: &mut Ui, job: &mut J) {
        let current = self.data["current"]["id"].is_string();
        ui.horizontal_wrapped(|ui| {
            ui.heading("My Projects");
            if current
                && ui
                    .button(if self.manage {
                        "Close project list"
                    } else {
                        "Switch project"
                    })
                    .clicked()
            {
                self.manage = !self.manage;
            }
            if ui
                .button("Refresh")
                .on_hover_text("Refresh the list and keep the open draft")
                .clicked()
            {
                *job = json!({"op":"catalog","project":null});
            }
            if self.rx.is_some() {
                ui.spinner();
            }
        });
        ui.weak("Local to this Mac   ·   Public or synthetic inputs only   ·   Saved changes create revisions");
        if !self.status.is_empty() {
            ui.label(&self.status);
        }
        if !current || self.manage {
            self.choose_project(ui, job);
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut self.new_name)
                        .hint_text("New project name")
                        .desired_width(200.),
                );
                if ui
                    .add_enabled(
                        !self.new_name.trim().is_empty(),
                        egui::Button::new("Create project"),
                    )
                    .clicked()
                {
                    *job = json!({"op":"create","name":self.new_name});
                }
                if ui.button("Import snapshot…").clicked() {
                    *job = json!({"pick":"unpack"});
                }
            });
        }
        if !current || self.manage || self.page == 4 {
            self.backups.show(ui, job);
        }
    }

    fn choose_project(&mut self, ui: &mut Ui, job: &mut J) {
        ui.add_space(6.);
        let rows = list(&self.data["catalog"]);
        ui.horizontal_wrapped(|ui| {
            ui.strong("Existing projects");
            ui.checkbox(&mut self.archived, "Include archived");
            if rows.len() > 4 || !self.project_search.is_empty() {
                ui.add(
                    egui::TextEdit::singleline(&mut self.project_search)
                        .hint_text("Find project or tag")
                        .desired_width(190.),
                );
            }
            if (self.archived || !self.project_search.is_empty())
                && ui.button("Clear filters").clicked()
            {
                self.project_search.clear();
                self.archived = false;
            }
        });
        if !self.data["catalog"].is_array() {
            if self.rx.is_none() {
                ui.label("Project list unavailable. Try Refresh or check backups.");
            }
            return;
        }
        if rows.is_empty() {
            ui.label("No saved projects on this Mac.");
            return;
        }
        let query = self.project_search.trim().to_lowercase();
        let active = &self.data["current"];
        let mut shown = 0;
        let mut unavailable = 0;
        for row in rows {
            if row["unavailable"] == true || !row["id"].is_string() {
                unavailable += 1;
                continue;
            }
            if (row["archived"] == true && !self.archived) || !matches_state(row, &query) {
                continue;
            }
            shown += 1;
            let same = row["id"] == active["id"];
            let action = match (same, row["rev"] == active["rev"]) {
                (false, _) => "Open",
                (true, true) => "Current",
                (true, false) => "Reload",
            };
            ui.push_id(val(&row["id"]), |ui| {
                ui.group(|ui| {
                    ui.horizontal(|ui| {
                        let width = (ui.available_width() - 88.).max(60.);
                        ui.vertical(|ui| {
                            ui.set_width(width);
                            ui.add(
                                egui::Label::new(egui::RichText::new(val(&row["name"])).strong())
                                    .wrap(),
                            );
                            let archived = if row["archived"] == true {
                                "Archived · "
                            } else {
                                ""
                            };
                            ui.weak(format!(
                                "{archived}{} {} · Revision {} · ID {}",
                                row["count"], if row["count"] == 1 { "state" } else { "states" },
                                row["rev"],
                                short(&row["id"])
                            ))
                            .on_hover_text(val(&row["id"]));
                            if let Some(t) = row["updated"].as_str() {
                                ui.weak(format!("Saved {t}"));
                            }
                            if row["synthetic"] == true {
                                ui.strong("Synthetic practice");
                            }
                            if same && row["rev"] != active["rev"] {
                                ui.label("Reload replaces unsaved edits.");
                            }
                        });
                        if ui.button(action).clicked() {
                            if same && row["rev"] == active["rev"] {
                                self.manage = false;
                            } else {
                                *job = json!({"op":"catalog","project":row["id"]});
                            }
                        }
                    });
                });
            });
        }
        if unavailable > 0 {
            ui.strong(format!(
                "Project index incomplete · {unavailable} unavailable. Check backups."
            ));
        }
        if shown == 0 && rows.len() > unavailable {
            ui.label("No matching projects. Check the search or include archived projects.");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui_test::Panel;

    fn click(panel: &mut Panel, view: &mut Projects, name: &str) -> J {
        let mut job = J::Null;
        panel.click(name, |ui| view.catalog_ui(ui, &mut job));
        job
    }

    #[test]
    fn open_duplicate_by_id_and_reach_archived_without_creating() {
        let mut panel = Panel::new(340.);
        panel.scale(1.3);
        let mut view = Projects::default();
        view.accept(json!({"op":"catalog","catalog":[
            {"id":"first","name":"Shared","rev":3,"count":5},
            {"id":"second","name":"Shared","rev":3,"count":5},
            {"id":"third","name":"Old","rev":1,"count":2,"archived":true},
            {"unavailable":true}
        ]}));
        let mut job = J::Null;
        panel.show(|ui| view.catalog_ui(ui, &mut job));
        let buttons: Vec<_> = panel.labels.iter().filter(|l| l.0 == "Open").collect();
        assert_eq!(buttons.len(), 2);
        assert!(buttons
            .iter()
            .all(|(_, rect, clip)| clip.contains_rect(*rect)));
        let second = buttons[1].1;
        assert!(second.bottom() < panel.label("Create project").top());
        assert!(second.bottom() < panel.label("Find copies").top());
        assert!(panel.labels.iter().any(|l| l.0.contains("ID second")));
        assert!(panel
            .labels
            .iter()
            .any(|l| l.0.contains("index incomplete")));
        panel.click_at(second.center(), |ui| view.catalog_ui(ui, &mut job));
        assert_eq!(job, json!({"op":"catalog","project":"second"}));
        view.project_search = "old".into();
        panel.show(|ui| view.catalog_ui(ui, &mut job));
        assert!(panel.labels.iter().any(|l| l.0.contains("No matching")));
        assert!(click(&mut panel, &mut view, "Include archived").is_null());
        assert!(panel.labels.iter().any(|l| l.0.contains("Archived · ")));
        assert_eq!(
            click(&mut panel, &mut view, "Open"),
            json!({"op":"catalog","project":"third"})
        );
    }

    #[test]
    fn filters_survive_shrinking_index_and_backups_remain_available() {
        let mut panel = Panel::new(400.);
        let mut view = Projects::default();
        let rows:Vec<_> = (1..=5).map(|n|
            json!({"id":n.to_string(),"name":format!("Trial {n}"),"tags":"paired","rev":2,"count":1})
        ).collect();
        view.accept(json!({"op":"catalog","catalog":rows}));
        view.project_search = "Trial 5".into();
        assert_eq!(
            click(&mut panel, &mut view, "Open"),
            json!({"op":"catalog","project":"5"})
        );
        view.accept(json!({"op":"catalog","catalog":[{"id":"1","name":"One","count":1,"rev":2}]}));
        assert!(click(&mut panel, &mut view, "Clear filters").is_null());
        assert!(view.project_search.is_empty());
        assert_eq!(click(&mut panel, &mut view, "Open")["project"], "1");
        view.accept(json!({"op":"catalog","catalog":[]}));
        assert_eq!(
            click(&mut panel, &mut view, "Find copies"),
            json!({"op":"list_backups"})
        );
        panel.label("No saved projects on this Mac.");
    }

    #[test]
    fn refresh_does_not_replace_edits_with_another_revision() {
        let mut view = Projects::default();
        let mut panel = Panel::new(430.);
        let original = json!({"id":"a","rev":1,"name":"Saved","states":[{"id":"s"}]});
        view.accept(json!({"op":"catalog","current":original,"catalog":[original]}));
        view.draft["name"] = "Editing".into();
        view.study_reply = json!({"document":"active report"});
        assert!(click(&mut panel, &mut view, "Switch project").is_null());
        assert!(click(&mut panel, &mut view, "Current").is_null());
        assert!(!view.manage);
        assert_eq!(
            click(&mut panel, &mut view, "Refresh"),
            json!({"op":"catalog","project":null})
        );
        let newer = json!({"id":"a","rev":2,"name":"Revised","count":2});
        view.accept(json!({"op":"catalog","catalog":[newer]}));
        assert!(view.manage && view.status.contains("Draft retained"));
        assert_eq!(view.draft["name"], "Editing");
        assert_eq!(view.selected, "s");
        assert_eq!(view.study_reply["document"], "active report");
        assert_eq!(view.data["current"], original);
        assert_eq!(view.data["catalog"][0], newer);
        assert_eq!(
            click(&mut panel, &mut view, "Reload"),
            json!({"op":"catalog","project":"a"})
        );
    }

    #[test]
    fn project_title_and_details_leave_the_selected_section_visible() {
        let mut view = Projects::default();
        view.sample_page(0);
        view.page = 7;
        view.data["current"]["name"] = "SAR practice · fictional data".into();
        for width in [340., 700., 1050., 1480.] {
            let mut panel = Panel::new(width);
            panel.show(|ui| {
                assert!(view.draw(ui, None, false).is_null());
            });
            let title = panel.label("SAR practice · fictional data");
            let (_, detail, clip) = panel
                .labels
                .iter()
                .find(|(s, _, _)| s.starts_with("Revision 1 "))
                .unwrap();
            assert!(title.bottom() <= detail.top() && clip.contains_rect(*detail));
            let section = panel.label("BBB forms");
            assert!(section.top() >= detail.bottom() && section.right() <= width);
        }
    }

    #[test]
    fn keyboard_opens_saved_project() {
        let mut view = Projects::default();
        view.accept(
            json!({"op":"catalog","catalog":[{"id":"p","name":"Practice","count":5,"rev":1}]}),
        );
        let mut panel = Panel::new(450.);
        let mut job = J::Null;
        let mut draw = |ui: &mut Ui| view.catalog_ui(ui, &mut job);
        panel.show(&mut draw);
        // Refresh, Include archived, Open. No hover or pointer action.
        for _ in 0..3 {
            panel.key(egui::Key::Tab, &mut draw);
        }
        panel.key(egui::Key::Enter, &mut draw);
        assert_eq!(job, json!({"op":"catalog","project":"p"}));
    }
}
