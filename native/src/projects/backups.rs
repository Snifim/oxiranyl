//! Registry-wide operations keep project edits and selection intact.
use super::{list, val, Ui, J};
use eframe::egui;
use serde_json::json;

const FOLDER: &str = "~/Library/Application Support/Oxiranyl/Projects/Backups";

#[derive(Default)]
pub(super) struct Registry {
    copies: Vec<String>,
    selected: String,
    receipt: J,
    message: &'static str,
}

pub(super) fn operation(job: &J) -> bool {
    matches!(
        val(&job["op"]),
        "backup_registry" | "list_backups" | "check_backup"
    )
}

fn caption(name: &str) -> String {
    let mut parts = name.split('-').skip(1);
    let date = parts.next().unwrap_or_default();
    let hash = parts.next().unwrap_or_default();
    if date.len() == 22 && date.is_ascii() && hash.len() >= 8 && hash.is_ascii() {
        format!(
            "{}-{}-{}  {}:{}:{} UTC  ·  {}",
            &date[..4],
            &date[4..6],
            &date[6..8],
            &date[9..11],
            &date[11..13],
            &date[13..15],
            &hash[..8]
        )
    } else {
        "Select a copy".into()
    }
}

impl Registry {
    pub(super) fn clear_result(&mut self) {
        self.receipt = J::Null;
        self.message = "";
    }

    pub(super) fn accept(&mut self, mut reply: J) {
        self.clear_result();
        if reply["op"] == "list_backups" {
            self.copies = list(&reply["backups"])
                .iter()
                .map(|x| val(x).to_owned())
                .collect();
            self.selected = self.copies.first().cloned().unwrap_or_default();
            if reply["incomplete"].as_u64().unwrap_or(0) > 0 {
                self.message = "Some copies are incomplete or linked. Preserve the folder and create a new backup.";
            } else if self.copies.is_empty() {
                self.message = "No completed registry copies found.";
            }
        } else {
            self.receipt = reply["backup"].take();
            self.selected = val(&self.receipt["name"]).to_owned();
            if !self.copies.contains(&self.selected) {
                self.copies.insert(0, self.selected.clone());
            }
            self.message = if reply["op"] == "backup_registry" {
                "Saved and checked"
            } else {
                "Copy checked"
            };
        }
    }

    pub(super) fn sample(&mut self) {
        self.accept(json!({"op":"backup_registry","backup":{"projects":2,"revisions":104,
            "blobs":8,"name":format!("registry-20261228T012345123456Z-{}.sqlite3","a".repeat(64))}}));
    }

    pub(super) fn show(&mut self, ui: &mut Ui, job: &mut J) {
        ui.group(|ui| {
            ui.strong("Registry backups");
            ui.label("All saved projects, including archived projects and revision history. Keep trajectories and unsaved work separately.");
            ui.horizontal_wrapped(|ui| {
                if ui.button("Back up all projects").clicked() {
                    *job = json!({"op":"backup_registry"});
                }
                if ui.button("Find copies").clicked() {
                    *job = json!({"op":"list_backups"});
                }
                if ui.button("Copy folder path").on_hover_text(FOLDER).clicked() {
                    ui.ctx().copy_text(FOLDER.to_owned());
                }
            });
            if !self.copies.is_empty() {
                let before = self.selected.clone();
                ui.horizontal_wrapped(|ui| {
                    egui::ComboBox::from_id_salt("registry-backups")
                        .width(ui.max_rect().width().min(296.))
                        .selected_text(caption(&self.selected))
                        .show_ui(ui, |ui| {
                            for name in &self.copies {
                                ui.push_id(name, |ui| {
                                    ui.selectable_value(&mut self.selected, name.clone(), caption(name))
                                        .on_hover_text(name);
                                });
                            }
                        });
                    if ui.button("Check copy").clicked() {
                        *job = json!({"op":"check_backup","name":self.selected});
                    }
                    if ui.button("Copy file name").clicked() {
                        ui.ctx().copy_text(self.selected.clone());
                    }
                });
                if self.selected != before {
                    self.clear_result();
                }
            }
            if self.receipt.is_object() {
                ui.label(format!("{}  ·  {} projects  ·  {} revisions  ·  {} data files",
                    self.message,self.receipt["projects"],self.receipt["revisions"],self.receipt["blobs"]));
            } else if !self.message.is_empty() {
                ui.label(self.message);
            }
            ui.weak("Local copy on this Mac. Use ⇧⌘G in Finder with the folder path, then keep a copy on another disk.");
        });
    }
}
