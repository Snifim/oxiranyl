//! Each sample is a real reporter callback or a physical integration step.
//! The accepted endpoint stays separate from the display cursor.
use super::*;
use base64::Engine;
use std::time::{Duration, Instant};

pub(super) fn decode(row: &J, n: usize) -> Result<Vec<Vec3>, String> {
    let bytes = base64::engine::general_purpose::STANDARD
        .decode(row["positions"].as_str().unwrap_or_default())
        .map_err(|_| "Invalid frame encoding.")?;
    if bytes.len() != n * 12
        || n == 0
        || n > 8192
        || !row["energy"].is_number()
        || row["step"].as_u64().is_none()
    {
        return Err("Missing or incorrectly sized sample.".into());
    }
    let mut coords = Vec::with_capacity(n);
    for point in bytes.chunks_exact(12) {
        let mut v = [0.; 3];
        for (k, word) in point.chunks_exact(4).enumerate() {
            v[k] = f32::from_le_bytes(word.try_into().unwrap());
        }
        let p = Vec3::from_array(v);
        if !p.is_finite() || p.abs().max_element() > 10000. {
            return Err("Invalid positions.".into());
        }
        coords.push(p);
    }
    Ok(coords)
}

pub(super) fn validate(result: &J, n: usize) -> Result<(), String> {
    let rows = list(&result["samples"]);
    if rows.is_empty() && result["samples"].is_null() {
        return Ok(());
    }
    if !(2..=121).contains(&rows.len())
        || rows.len() * n > 360000
        || rows[0]["step"] != 0
        || rows
            .windows(2)
            .any(|a| a[0]["step"].as_u64() >= a[1]["step"].as_u64())
    {
        return Err("Invalid frame sequence.".into());
    }
    for (i, row) in rows.iter().enumerate() {
        let x = decode(row, n)?;
        if i == 0 || i + 1 == rows.len() {
            let end = if i == 0 {
                xyz(&json_start(result))
            } else {
                xyz(result)
            };
            if x.len() != end.len() || x.iter().zip(end).any(|(a, b)| a.distance(b) > 0.002) {
                return Err("Frame does not match the recorded endpoint.".into());
            }
        }
    }
    Ok(())
}
fn json_start(result: &J) -> J {
    json!({"xyz":result["start"]})
}

#[derive(Default)]
pub(super) struct Player {
    pub cursor: usize,
    pub live: Option<(J, Vec<Vec3>)>,
    pub playing: bool,
    pub rate: usize,
    pub last: Option<Instant>,
}
impl Workspace {
    pub(super) fn instant(&self) -> &J {
        if let Some((s, _)) = &self.player.live {
            return s;
        }
        &self.result()["samples"][self.player.cursor]
    }
    pub(super) fn final_frame(&self) -> bool {
        self.player.live.is_none()
            && self.player.cursor + 1 >= list(&self.result()["samples"]).len()
    }
    pub(super) fn points(&self) -> Vec<Vec3> {
        if let Some((_, x)) = &self.player.live {
            return x.clone();
        }
        if !self.final_frame() {
            if let Ok(x) = decode(self.instant(), list(&self.doc["xyz"]).len()) {
                return x;
            }
        }
        xyz(self.frame())
    }
    pub(super) fn playback(&mut self, ui: &mut Ui) {
        let n = list(&self.result()["samples"]).len();
        if self.busy() {
            if let Some((s, _)) = &self.player.live {
                small(
                    ui,
                    &format!(
                        "Live preview  ·  {} {}  ·  {:.2} kJ/mol  ·  provisional",
                        if self.pending == "Dynamics" {
                            "step"
                        } else {
                            "iteration"
                        },
                        s["step"],
                        num(&s["energy"])
                    ),
                );
            }
            return;
        }
        if n < 2 || self.changed() {
            return;
        }
        let start_at = self.player.cursor;
        let fps = [12., 4., 24., 48.][self.player.rate];
        if self.player.playing {
            let dt = Duration::from_secs_f64(1. / fps);
            if self.player.last.is_none_or(|last| last.elapsed() >= dt) {
                self.player.last = Some(Instant::now());
                self.player.cursor = (self.player.cursor + 1).min(n - 1);
                if self.player.cursor + 1 == n {
                    self.player.playing = false
                }
            }
            ui.ctx().request_repaint_after(dt);
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .button(if self.player.playing { "Pause" } else { "Play" })
                .clicked()
            {
                if self.player.cursor + 1 == n {
                    self.player.cursor = 0;
                }
                self.player.playing = !self.player.playing;
                self.player.last = Some(Instant::now());
            }
            if ui
                .button("‹")
                .on_hover_text("Previous recorded frame")
                .clicked()
            {
                self.player.playing = false;
                self.player.cursor = self.player.cursor.saturating_sub(1);
            }
            if ui
                .button("›")
                .on_hover_text("Next recorded frame")
                .clicked()
            {
                self.player.playing = false;
                self.player.cursor = (self.player.cursor + 1).min(n - 1);
            }
            if ui.button("End").clicked() {
                self.player.playing = false;
                self.player.cursor = n - 1
            }
            let mut slot = self.player.cursor + 1;
            if ui
                .add(egui::Slider::new(&mut slot, 1..=n).show_value(false))
                .changed()
            {
                self.player.playing = false;
                self.player.cursor = slot - 1
            }
            if ui
                .button(format!("{fps} fps"))
                .on_hover_text("Change playback speed")
                .clicked()
            {
                self.player.rate = (self.player.rate + 1) % 4
            }
            let s = self.instant();
            let label = if self.result()["method"] == "LangevinMiddle" {
                format!(
                    "{:.4} ps",
                    num(&s["step"]) * num(&self.result()["timestepFs"]) * 0.001
                )
            } else {
                format!("Iteration {}", s["step"])
            };
            ui.label(format!(
                "{slot} / {n}   ·   {label}   ·   {:.2} kJ/mol",
                num(&s["energy"])
            ));
        });
        if self.player.cursor != start_at {
            self.dirty = true;
            self.confirmed = false;
        }
    }
}

#[test]
fn reject_missing_or_mislabeled_frames() {
    let one = vec![Vec3::new(1., 2., 3.)];
    let row = json!({"positions":base64::engine::general_purpose::STANDARD.encode(bytemuck::cast_slice::<Vec3,u8>(&one)),"step":0,"energy":1.});
    assert_eq!(decode(&row, 1).unwrap(), one);
    assert!(decode(&row, 2).is_err());
    assert!(validate(&json!({"samples":[row,row]}), 1).is_err());
    let mut second = row.clone();
    second["step"] = 1.into();
    let mut record = json!({"samples":[row,second],"start":one,"xyz":one});
    assert!(validate(&record, 1).is_ok());
    record["xyz"][0][0] = 9.into();
    assert!(validate(&record, 1).is_err());
}
