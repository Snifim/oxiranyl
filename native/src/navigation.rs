use super::*;

pub fn initial_scale() -> f32 {
    appearance::setting()
        .and_then(|p| std::fs::read_to_string(p.with_file_name("scale.txt")).ok())
        .and_then(|s| s.trim().parse::<f32>().ok())
        .filter(|s| (0.85..=1.3).contains(s))
        .unwrap_or(1.)
}

impl App {
    fn open_tab(&mut self, tab: usize) {
        self.tab = tab;
        self.jobs.confirmed = false;
        if !self.jobs.busy() {
            self.jobs.status.clear()
        }
        self.inspector = true;
        self.v.reset();
        if tab == 1 {
            self.v.camera.rot = glam::Quat::IDENTITY;
        }
        self.selected = None;
    }
    fn destinations(&mut self, ui: &mut Ui) {
        ui.set_width(167.);
        ui.spacing_mut().item_spacing.y = 3.;
        let groups: &[(&str, &[(usize, &str)])] = &[
            (
                "Workspace",
                &[
                    (8, "Structure Library"),
                    (1, "Molecular Workspace"),
                    (2, "Properties"),
                    (3, "Stoichiometry"),
                ],
            ),
            (
                "Research",
                &[
                    (0, "Docking"),
                    (9, "Binding Analysis"),
                    (4, "SAR"),
                    (5, "BBB"),
                ],
            ),
            ("Projects", &[(10, "Saved Studies"), (11, "Export Results")]),
            ("Tools", &[(7, "Compute"), (6, "Validation"), (12, "Guide")]),
        ];
        for (group, items) in groups {
            ui.add_space(11.);
            small(ui, group);
            for &(tab, name) in *items {
                let active = if self.tab == 0 && self.pocket.active {
                    tab == 9
                } else {
                    self.tab == tab
                };
                let (rect, response) =
                    ui.allocate_exact_size(egui::vec2(167., 29.), egui::Sense::click());
                if active || response.hovered() {
                    let fill = if active {
                        ui.visuals().selection.bg_fill
                    } else {
                        ui.visuals().widgets.hovered.weak_bg_fill
                    };
                    ui.painter().rect_filled(rect, appearance::CONTROL_RADIUS, fill);
                }
                let label = RichText::new(name).size(13.);
                let text = egui::WidgetText::from(if active { label.strong() } else { label });
                let galley = text.into_galley(
                    ui,
                    Some(egui::TextWrapMode::Extend),
                    rect.width(),
                    egui::TextStyle::Button,
                );
                ui.painter().galley(
                    rect.left_center() + egui::vec2(9., -galley.size().y * 0.5),
                    galley,
                    ui.visuals().text_color(),
                );
                if response
                    .on_hover_cursor(egui::CursorIcon::PointingHand)
                    .clicked()
                {
                    match tab {
                        8 => self.jobs.status = self.library.open(&self.jobs),
                        10 => self.studies_open = true,
                        9 | 0 => {
                            if self.system==4 && self.study.page==4 {
                                self.study.labels=tab==9;
                            } else if tab != 0 && self.system == 4 {
                                self.system = 0;
                                self.pose = 0;
                                self.trial = 0;
                            }
                            self.pocket.active = tab == 9;
                            self.open_tab(0);
                            if tab == 9 {
                                if self.v.style == 2 { self.v.style = 0; }
                                self.heatmap = false;
                                self.show_field = false;
                                self.iso = false;
                            }
                        }
                        11 => {
                            let data = match self.system {
                                0 => &self.d.cp,
                                1 => &self.d.cf,
                                2 => &self.d.abl,
                                3 => &self.d.tv,
                                _ => &self.jobs.custom,
                            };
                            self.jobs.status = if self.system==4 && data["action"]!="dock" {
                                "Complete a study before exporting results.".into()
                            } else if data.is_null() {
                                "Choose a saved study first.".into()
                            } else {
                                save("study.json", &serde_json::to_vec_pretty(data).unwrap())
                            };
                        }
                        12 => self.guide = true,
                        k => self.open_tab(k),
                    }
                    ui.close_menu();
                }
            }
        }
        ui.add_space(11.);
        #[cfg(not(target_os = "macos"))]
        self.appearance.menu(ui, &mut self.jobs.status);
        ui.horizontal(|ui| {
            let old = ui.ctx().zoom_factor();
            let mut scale = old;
            if ui.add_enabled(old > 0.851, egui::Button::new("−")).on_hover_text("Smaller text").clicked() {
                scale -= 0.05;
            }
            if ui
                .button(format!("{:.0}%", old * 100.))
                .on_hover_text("Reset text size")
                .clicked()
            {
                scale = 1.;
            }
            if ui.add_enabled(old < 1.299, egui::Button::new("+")).on_hover_text("Larger text").clicked() {
                scale += 0.05;
            }
            if old != scale {
                scale = scale.clamp(0.85, 1.3);
                ui.ctx().set_zoom_factor(scale);
                if let Some(path) = appearance::setting() {
                    let path = path.with_file_name("scale.txt");
                    if std::fs::create_dir_all(path.parent().unwrap())
                        .and_then(|_| std::fs::write(path, scale.to_string()))
                        .is_err()
                    {
                        self.jobs.status = "Could not save text size.".into();
                    }
                }
            }
        });
    }
    pub fn navigation(&mut self, ctx: &egui::Context) {
        if self.studies_open {
            let mut open = true;
            egui::Window::new("Saved Studies")
                .open(&mut open)
                .resizable(false)
                .show(ctx, |ui| {
                    if jobs::extended_reader() && self.custom.is_none() && !self.jobs.busy() &&
                            ui.button("Open local study JSON…").clicked(){
                        self.open_tab(0);
                        self.system=4;
                        self.pocket.active=false;
                        self.heatmap=false;
                        self.studies_open=false;
                        self.reopen_study();
                    }
                    for (i, s) in SYSTEMS[..4].iter().enumerate() {
                        if ui.button(*s).clicked() {
                            self.open_tab(0);
                            self.system = i;
                            self.cp_check = false;
                            self.pose = 0;
                            self.trial = 0;
                            self.v.overlay = false;
                            self.show_field = false;
                            self.heatmap = false;
                            self.sterics.clear_selection();
                            self.scope = orientations::Scope::All;
                            self.studies_open = false;
                        }
                    }
                });
            self.studies_open &= open;
        }
        let compact = ctx.screen_rect().width() < 1160.;
        egui::TopBottomPanel::top("navigation")
            .frame(
                egui::Frame::new()
                    .fill(ctx.style().visuals.panel_fill)
                    .inner_margin(egui::Margin::symmetric(16, 7)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    if compact {
                        ui.menu_button("Navigate", |ui| {
                            egui::ScrollArea::vertical()
                                .max_height(ctx.screen_rect().height() - 100.)
                                .show(ui, |ui| self.destinations(ui));
                        });
                    } else if ui
                        .button(if self.sidebar {
                            "Hide sidebar"
                        } else {
                            "Show sidebar"
                        })
                        .clicked()
                    {
                        self.sidebar = !self.sidebar;
                    }
                    ui.strong(if self.tab == 0 && self.pocket.active {
                        "Binding Analysis"
                    } else {
                        TABS[self.tab]
                    });
                    if matches!(self.tab, 0 | 1 | 4 | 5) {
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui
                                .button(if self.inspector {
                                    "Hide inspector"
                                } else {
                                    "Show inspector"
                                })
                                .on_hover_text("Drag the inspector edge to resize")
                                .clicked()
                            {
                                self.inspector = !self.inspector;
                            }
                        });
                    }
                });
            });
        if self.sidebar && !compact {
            egui::SidePanel::left("sections")
                .exact_width(207.)
                .resizable(false)
                .frame(appearance::side_frame(ctx.style().visuals.panel_fill))
                .show(ctx, |ui| {
                    appearance::inspector_background(ui);
                    egui::ScrollArea::vertical().show(ui, |ui| self.destinations(ui));
                });
        }
    }
}
