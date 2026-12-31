//! Capture only this window. No pointer automation, network or simulation.
//! With --saved-display, supply a copy of the public smoke database in ./smoke-studies.
use super::{egui, App};
use std::io::Write;
const PAGES: &[(&str, usize)] = &[
    ("docking", 0),
    ("binding", 0),
    ("workspace", 1),
    ("editor", 1),
    ("properties", 2),
    ("worksheet", 3),
    ("assays", 4),
    ("bbb", 5),
    ("validation", 6),
    ("compute", 7),
    ("fragments", 8),
    ("flexibility", 8),
    ("trajectory", 8),
    ("simulate", 8),
    ("refine", 8),
    ("solvent", 8),
    ("new-study", 0),
    ("studies", 0),
    ("guide", 0),
    ("summary", 8),
    ("contacts", 8),
    ("compare", 8),
    ("motion", 8),
    ("geometry", 8),
    ("regions", 8),
    ("conditions", 8),
    ("focus", 8),
    ("inspector", 8),
    ("overlay", 8),
    ("motion-reference", 8),
    ("motion-original", 8),
    ("motion-centered", 8),
    ("motion-fit", 8),
    ("motion-fragments", 8),
    ("atom-events", 8),
    ("atom-torsion", 8),
    ("atom-residue", 8),
    ("atom-vectors", 8),
    ("atom-hidden", 8),
    ("atom-axis", 8),
    ("atom-freeze", 8),
];
impl App {
    fn verify_pose_routes(&mut self) {
        use serde_json::json;
        let hash = json!("a".repeat(64));
        self.study.page = 4;
        self.pose = 1;
        let previous_model = self.jobs.custom.take();
        let mut sample: crate::J = serde_json::from_str(include_str!(
            "../../../examples/tutorial/04-saved-study.json"
        ))
        .unwrap();
        sample["schema"] = json!("oxiranyl-mac-study/3");
        sample["archiveSHA256"] = hash.clone();
        for (i, p) in sample["poses"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            p["id"] = json!(format!("p{}", i + 1));
            p["run"] = json!(1);
            p["rank"] = json!(i + 1);
        }
        self.jobs.custom = sample;
        let original = self.jobs.custom.clone();
        self.study.preview.preview = json!({"pose":1});
        self.show_source_pose(2, 0, 0, None);
        assert_eq!((self.system, self.pose), (4, 1));
        assert!(self.study.preview.active());
        self.study.preview.clear();
        self.show_source_pose(2, 0, 0, None);
        assert_eq!((self.system, self.pose), (2, 0));
        self.study.cloud = true;
        self.show_selected = false;
        self.show_source_pose(4, 0, 0, Some((&hash, &json!("p2"))));
        assert!(self.study.cloud && !self.show_selected);
        assert_eq!(self.system, 2);
        assert!(self.return_to_custom_study());
        assert_eq!(self.pose, 1);
        self.show_source_pose(4, 0, 0, Some((&hash, &json!("p1"))));
        assert_eq!((self.system, self.pose), (4, 0));
        assert!(!self.study.cloud && self.show_selected);
        assert_eq!(self.jobs.custom, original);
        self.jobs.custom = previous_model;
        self.study.page = 2;
        println!("Site geometry and study return checks passed");
    }
    pub(super) fn design_check(&mut self, ctx: &egui::Context) {
        let site = std::env::args_os().any(|s| s == "--site-flow");
        if site {
            if let Some(step) = self
                .capture
                .as_ref()
                .filter(|c| c.frames == 0)
                .map(|c| c.step)
            {
                self.capture_site_step(step);
            }
        }
        let Some(c) = self.capture.as_mut() else {
            return;
        };
        let flag = |s: &str| std::env::args_os().any(|a| a == s);
        let saved = flag("--saved-display");
        let (name, tab) = if site {
            (["find", "proposed", "applied"][c.step], 0)
        } else {
            PAGES[c.step]
        };
        let now = ctx.input(|i| i.time);
        if c.frames == 0 {
            c.phase_start = Some(now);
            self.tab = tab;
            self.shell.layout.expanded = matches!(
                name,
                "compare"
                    | "binding"
                    | "geometry"
                    | "regions"
                    | "conditions"
                    | "focus"
                    | "overlay"
                    | "motion-original"
                    | "motion-centered"
                    | "motion-fit"
                    | "atom-vectors"
                    | "atom-axis"
                    | "docking"
            );
            if name == "binding" && flag("--analysis-off") {
                self.shell.layout.expanded = false;
            }
            self.shell.layout.compact = flag("--small-window") && name != "docking";
            self.system = if site || name == "new-study" { 4 } else { 2 };
            self.pocket.active = name == "binding";
            self.studies_open = name == "studies";
            self.guide = name == "guide";
            self.motion.page = c.step.saturating_sub(10).min(5);
            if name == "simulate" {
                self.motion.amber = true;
            }
            if site {
                self.inspector = true;
                self.sidebar = false;
            }
            if name == "docking" || (site && c.step == 0) {
                if !site {
                    self.v.style = 3;
                }
                if !site && flag("--custom-colors") {
                    self.inspector = true;
                    self.v.layers_open = true;
                    self.v.camera.surface = 0.35;
                    self.v.camera.custom_colors = [
                        Some([57, 138, 130]),
                        Some([205, 132, 224]),
                        None,
                        Some([255, 201, 47]),
                    ];
                }
                ctx.set_theme(if flag("--day") {
                    egui::Theme::Light
                } else {
                    egui::Theme::Dark
                });
                let compact = flag("--small-window");
                ctx.set_zoom_factor(if compact ^ flag("--alternate-scale") {
                    1.15
                } else {
                    1.
                });
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(if compact {
                    egui::vec2(980., 660.)
                } else {
                    egui::vec2(1380., 840.)
                }));
            }
            if name == "binding" && flag("--custom-colors") {
                self.v.layers_open = false;
            }
            if name == "editor" {
                self.selected = Some(0);
                self.editor.select("C");
            }
            if name == "refine" {
                let v = &self.d.abl["results"];
                let m = crate::data::Molecule::from(v, &v["runs"][0]["poses"][0]["xyz"]);
                let doc = self.d.catalogs[1]
                    .pose_snapshot(&m, "Imatinib · run 1 · pose 1")
                    .unwrap();
                self.motion.refine.dock(doc, &self.v.camera);
                self.motion
                    .refine
                    .display_protein(self.d.structures[1].clone());
            }
        }
        let ready = c.step < 19
            || self
                .motion
                .solvent
                .display_check(c.step - 19, c.frames == 0);
        c.frames += 1;
        assert!(
            now - c.phase_start.unwrap_or(now) < 45.,
            "Timed out capturing {name}"
        );
        if !ready {
            ctx.request_repaint_after(std::time::Duration::from_millis(24));
            return;
        }
        ctx.request_repaint();
        if !c.pending {
            c.pending = true;
            c.frames = 1;
            return;
        }
        if name == "compare" || name == "workspace" {
            // Toggle a live view and compare both coordinates and recorded values.
            let snapshot = || {
                if name == "compare" {
                    self.motion.solvent.capture_state()
                } else {
                    serde_json::to_vec(&(
                        &self.source,
                        self.records[self.record]
                            .xyz
                            .iter()
                            .map(|v| v.to_array())
                            .collect::<Vec<_>>(),
                    ))
                    .unwrap()
                }
            };
            if c.frames == 2 {
                c.appearance_snapshot = Some(snapshot());
            }
            if c.frames == 3 || c.frames == 6 {
                let light = flag("--day") == (c.frames == 6);
                ctx.set_theme(if light {
                    egui::Theme::Light
                } else {
                    egui::Theme::Dark
                });
            }
            if c.frames == 5 || c.frames == 9 {
                assert_eq!(
                    ctx.style().visuals.dark_mode,
                    flag("--day") == (c.frames == 5)
                );
                assert!(
                    c.appearance_snapshot.as_ref() == Some(&snapshot()),
                    "A theme change altered the display fixture"
                );
            }
        }
        if c.frames == 10 {
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
        }
        if let Some(image) = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        }) {
            let bytes =
                crate::picture::encode(&image, ctx.screen_rect(), ctx.pixels_per_point()).unwrap();
            std::fs::File::create_new(format!("{name}.png"))
                .unwrap()
                .write_all(&bytes)
                .unwrap();
            println!(
                "{} · {name} · {:?} · {} px/pt",
                self.adapter,
                image.size,
                ctx.pixels_per_point()
            );
            if name == "binding" {
                let rect = self.v.rect.expect("Contacts viewer was not drawn");
                let fraction = rect.height() / ctx.screen_rect().height();
                println!(
                    "Contacts viewport {:.1} × {:.1} pt, {:.2}% of height, analysis {}",
                    rect.width(),
                    rect.height(),
                    fraction * 100.,
                    self.shell.layout.expanded
                );
                if flag("--small-window") && flag("--custom-colors") {
                    assert!(
                        fraction >= 0.5,
                        "Compact Contacts needs half the window height"
                    );
                }
            }
            c.step += 1;
            c.pending = false;
            c.frames = 0;
            if c.step
                == if site {
                    3
                } else if flag("--viewer-only") {
                    2
                } else if saved {
                    PAGES.len()
                } else {
                    19
                }
            {
                self.capture = None;
                if site {
                    self.verify_pose_routes();
                }
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
    }
}
