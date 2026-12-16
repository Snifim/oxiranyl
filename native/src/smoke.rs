// Explicit app-only render regression. No system screenshot or docking job.
use super::{egui, orientations::Scope, App};
#[derive(Default)]
pub struct Capture {
    workspace: bool,
    release: bool,
    properties: bool,
    step: usize,
    frames: usize,
    pending: bool,
}
impl Capture {
    pub fn from_args() -> Option<Self> {
        let properties = std::env::args_os().any(|s| s == "--check-properties");
        let workspace = properties || std::env::args_os().any(|s| s == "--check-workspace");
        let release = std::env::args_os().any(|s| s == "--check-041");
        (release || workspace || std::env::args_os().any(|s| s == "--check-thermal")).then_some(
            Self {
                release,
                workspace,
                properties,
                ..Self::default()
            },
        )
    }
}
impl App {
    pub fn render_check(&mut self, ctx: &egui::Context) {
        if self
            .capture
            .as_ref()
            .is_some_and(|c| c.workspace && c.frames == 0)
        {
            let properties = self.capture.as_ref().unwrap().properties;
            self.tab = if properties { 2 } else { 1 };
            ctx.set_theme(egui::Theme::Light);
            let sample = include_str!("../../examples/synthetic.mol").replacen("Synthetic", "", 1);
            self.load("Untitled.mol".into(), sample);
            assert!(self.file_error.is_none() && self.records[0].xyz.len() == 2);
            if properties {
                self.jobs.file("properties", &self.file, &self.source);
            }
        }
        if self
            .capture
            .as_ref()
            .is_some_and(|c| c.release && c.frames == 0 && c.step == 0)
        {
            self.tab = 1;
            ctx.set_theme(egui::Theme::Dark);
            self.request_file(
                "Blank.mol".into(),
                include_str!("../../examples/synthetic-v3000.mol").into(),
                0,
            );
            self.capture.as_mut().unwrap().frames = 1;
        }
        let Some(state) = &mut self.capture else {
            return;
        };
        if state.pending {
            let frame = ctx.input(|i| {
                i.events.iter().find_map(|e| match e {
                    egui::Event::Screenshot { image, .. } => Some(image.clone()),
                    _ => None,
                })
            });
            if let Some(frame) = frame {
                use std::io::Write;
                let name = if state.release {
                    ["v3000", "pocket", "sar", "bbb", "8p0t"][state.step]
                } else if state.properties {
                    ["properties-light", "properties-dark"][state.step]
                } else if state.workspace {
                    ["workspace-light", "workspace-dark"][state.step]
                } else {
                    ["thermal-all", "thermal-leaders", "thermal-sticks"][state.step]
                };
                let path = format!("{name}.ppm");
                let mut out = std::fs::File::create_new(path).expect("Use a fresh output folder");
                writeln!(out, "P6\n{} {}\n255", frame.width(), frame.height()).unwrap();
                let pixels: Vec<u8> = frame
                    .pixels
                    .iter()
                    .flat_map(|c| [c.r(), c.g(), c.b()])
                    .collect();
                out.write_all(&pixels).unwrap();
                println!("{} · {} · {}", self.adapter, name, self.v.status);
                state.step += 1;
                state.pending = false;
                state.frames = 0;
                if state.release && state.step < 5 {
                    self.tab = [1, 0, 4, 5, 0][state.step];
                    self.system = if state.step == 4 { 3 } else { 2 };
                    self.pocket.active = self.tab == 0;
                    self.v.reset();
                    ctx.set_theme(if state.step == 3 {
                        egui::Theme::Light
                    } else {
                        egui::Theme::Dark
                    });
                    if state.step == 2 {
                        ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(
                            980., 660.,
                        )));
                    }
                } else if state.workspace && state.step == 1 {
                    ctx.set_theme(egui::Theme::Dark);
                } else if state.release || state.workspace || state.step == 3 {
                    self.capture = None;
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    return;
                }
            }
        }
        if state.release {
            if self.jobs.busy() {
                ctx.request_repaint();
                return;
            }
            assert_eq!(self.file, "Blank.mol", "{:?}", self.file_error);
            assert_eq!(self.records[0].xyz.len(), 2);
            if self.tab == 0 && (self.v.loading || self.v.status.is_empty()) {
                ctx.request_repaint();
                return;
            }
        } else if !state.workspace {
            self.system = 2;
            self.heatmap = true;
            self.density = state.step != 2;
            self.scope = if state.step == 1 {
                Scope::Leaders
            } else {
                Scope::All
            };
            self.pose = usize::from(state.step == 1);
        }
        if state.properties && self.jobs.busy() {
            state.frames = 1;
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
            return;
        }
        if state.properties {
            assert_eq!(self.jobs.props["records"][0]["values"]["formula"], "CH4O");
        }
        if !state.pending
            && (state.release || state.workspace || (!self.v.loading && !self.v.status.is_empty()))
        {
            state.frames += 1;
            if state.frames >= 8 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                state.pending = true;
            }
        }
        ctx.request_repaint();
    }
}
