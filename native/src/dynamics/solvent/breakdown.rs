//! Compare a fixed atom correspondence. Transform only the reference drawing.
use super::*;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Fit {
    Off,
    Original,
    Centered,
    #[default]
    Fitted,
}

pub(super) fn ghost(row: &J, s: usize, fit: Fit) -> Option<Vec<Vec3>> {
    fn point(v: &J) -> Option<Vec3> {
        if list(v).len() != 3 || !list(v).iter().all(J::is_number) {
            return None;
        }
        let p = vec3(v);
        p.is_finite().then_some(p)
    }
    if fit == Fit::Off {
        return None;
    }
    let points = list(&row["referenceXYZ"])
        .iter()
        .map(point)
        .collect::<Option<Vec<_>>>()?;
    if fit == Fit::Original {
        return Some(points);
    }
    let delta = point(&row["delta"][s])?;
    if fit == Fit::Centered {
        return Some(points.into_iter().map(|p| p + delta).collect());
    }
    let c = point(&row["referenceCenter"])?;
    let m = &row["matrix"][s];
    // Worker uses row vectors. Its rows are the images of x, y and z.
    let [x, y, z] = [point(&m[0])?, point(&m[1])?, point(&m[2])?];
    Some(
        points
            .into_iter()
            .map(|p| {
                let v = p - c;
                c + delta + v.x * x + v.y * y + v.z * z
            })
            .collect(),
    )
}

// Use only the visible heavy-atom correspondence from this run and sample.
pub(super) fn shifts(d: &J, actual: &[Vec3], reference: &[Vec3]) -> Vec<(usize, f32)> {
    let split = count(&d["split"]);
    let mut pairs: Vec<_> = list(&d["motion"]["heavyAtomIndices"])
        .iter()
        .filter_map(|idx| {
            let i = count(idx);
            Some((
                i,
                actual
                    .get(i)?
                    .distance(*reference.get(i.checked_sub(split)?)?),
            ))
        })
        .collect();
    pairs.sort_by(|a, b| b.1.total_cmp(&a.1));
    pairs
}

// Share the same physical scale in the two follow views. Include the unshifted
// reference when it is far away, or it could disappear outside the viewport.
pub(super) fn bounds(
    d: &J,
    actual: &[Vec3],
    reference: &[Vec3],
    mut c: Vec3,
    fit: Fit,
) -> (Vec3, f32) {
    let split = count(&d["split"]);
    let ids = list(&d["motion"]["heavyAtomIndices"]);
    if fit == Fit::Original && !reference.is_empty() {
        let r = ids
            .iter()
            .map(|i| reference[count(i) - split])
            .sum::<Vec3>()
            / ids.len() as f32;
        c = (c + r) * 0.5;
    }
    let radius = ids
        .iter()
        .map(|i| {
            let i = count(i);
            let dist = actual[i].distance(c);
            reference
                .get(i - split)
                .map_or(dist, |q| dist.max(q.distance(c)))
        })
        .fold(1.2, f32::max);
    (c, radius + 0.85)
}

pub(super) fn baseline(m: &J) -> String {
    m["sample"]
        .as_u64()
        .map_or_else(|| "Input pose".into(), |i| format!("Sample {}", i + 1))
}
fn angle(row: &J, s: usize) -> String {
    row["rotation"][s]
        .as_f64()
        .map_or_else(|| "Unresolved".into(), |a| format!("{a:.1}°"))
}
pub(super) fn readout(row: &J, s: usize) -> String {
    format!(
        "Shift {:.3} Å   ·   {}   ·   Shape {:.3} Å",
        num(&row["translation"][s]),
        angle(row, s),
        num(&row["deformation"][s])
    )
}
pub(super) const SERIES: [(&str, &str); 3] = [
    ("Translation · Å", "translation"),
    ("Rotation · °", "rotation"),
    ("Deformation · Å", "deformation"),
];

fn stages(ui: &mut Ui, name: &str, row: &J, s: usize) {
    let total = num(&row["total"][s]);
    let centered = num(&row["centered"][s]);
    let deformation = num(&row["deformation"][s]);
    ui.horizontal_wrapped(|ui| {
        ui.strong(name);
        ui.monospace(format!(
            "{total:.3} Å   →   {centered:.3} Å   →   {deformation:.3} Å"
        ));
        if total < 1e-6 {
            muted(ui, "Matches reference");
            return;
        }
        let parts = [
            num(&row["translation"][s]).powi(2),
            num(&row["fitGain"][s]),
            deformation.powi(2),
        ];
        let sum = parts.iter().sum::<f64>();
        let dark = ui.visuals().dark_mode;
        for (i, title) in ["Centering", "Rotation fit", "Residual"].iter().enumerate() {
            let color = crate::chart::series_color(i + 1, dark);
            ui.colored_label(color, format!("{title} {:.1}%", parts[i] / sum * 100.));
        }
        let (rect, _) = ui.allocate_exact_size(
            egui::vec2(ui.available_width().max(85.), 6.),
            egui::Sense::hover(),
        );
        let mut left = rect.left();
        for (i, v) in parts.iter().enumerate() {
            let next = left + (v / sum) as f32 * rect.width();
            let bar = egui::Rect::from_x_y_ranges(left..=next, rect.y_range());
            ui.painter()
                .rect_filled(bar, 1., crate::chart::series_color(i + 1, dark));
            left = next;
        }
    });
}

impl Study {
    pub(super) fn reference(&mut self, sample: Option<usize>) {
        self.send(json!({"op":"motion","key":self.result["key"],"viewRevision":self.result["viewRevision"],"sample":sample}));
    }
    pub(super) fn view_motion(&mut self) {
        let ex = &mut self.explore;
        ex.cursor = Some(ex.motion_sample);
        ex.graph = Graph::Breakdown;
        let p = &mut self.playback;
        p.play = false;
        p.focus = None;
        p.framing = playback::Framing::Follow;
        p.full = false;
        p.reference = false;
        p.overlay = false;
        p.trail = false;
        p.separate = false;
        p.cam.zoom = 1.;
        p.cam.pan = egui::Vec2::ZERO;
        p.other_cam = p.cam.clone();
        self.page = 4;
    }
    pub(super) fn breakdown_ui(&mut self, ui: &mut Ui) {
        let d = &self.result;
        let m = &d["motion"];
        let runs = list(&d["runs"]);
        let times = samples(&runs[0]["traces"]["ps"]);
        let n = times.len();
        if n == 0 || list(&m["rows"]).len() != runs.len() {
            muted(ui, "Reopen this batch to load the ligand measurements.");
            return;
        }
        let p = &mut self.playback;
        let ex = &mut self.explore;
        ui.add_space(8.);
        ui.horizontal_wrapped(|ui| {
            for (slot, prefix) in ["A", "B"].iter().enumerate() {
                egui::ComboBox::from_id_salt(("motion-run", slot))
                    .width(177.)
                    .selected_text(format!("{prefix}    {}", label(&runs[p.choice[slot]])))
                    .show_ui(ui, |ui| {
                        for (i, r) in runs.iter().enumerate() {
                            ui.selectable_value(&mut p.choice[slot], i, label(r));
                        }
                    });
            }
            muted(
                ui,
                if p.choice[0] == p.choice[1] {
                    "Same run in both views"
                } else {
                    "A solid   ·   B dashed"
                },
            );
        });
        let mut one = ex.motion_sample.min(n - 1) + 1;
        let mut view = false;
        ui.horizontal_wrapped(|ui| {
            if ui.add_enabled(one > 1, egui::Button::new("‹")).clicked() {
                one -= 1;
            }
            if ui.add_enabled(one < n, egui::Button::new("›")).clicked() {
                one += 1;
            }
            ui.spacing_mut().slider_width = (ui.available_width() - 380.).clamp(110., 390.);
            ui.add(egui::Slider::new(&mut one, 1..=n).show_value(false));
            ui.add(
                egui::DragValue::new(&mut one)
                    .range(1..=n)
                    .prefix("Sample "),
            );
            ui.monospace(format!("{:.3} ps", times[one - 1]));
            view = ui.button("View sample in 3D").clicked();
        });
        let s = one - 1;
        ex.motion_sample = s;
        if p.ids != p.choice {
            self.swapping = true;
            ex.cursor = Some(s);
            let job = json!({"op":"views","key":d["key"],"viewRevision":d["viewRevision"],"left":p.choice[0],"right":p.choice[1],"focus":s});
            self.send(job);
            return;
        }
        let mut change = None;
        let reference = m["sample"].as_u64().map(|v| v as usize);
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("Reference   {}", baseline(m)));
            ui.separator();
            for (target, label) in [
                (None, "Input pose"),
                (Some(0), "Sample 1"),
                (Some(s), "Pin current sample"),
            ] {
                if ui
                    .add_enabled(target != reference, egui::Button::new(label))
                    .clicked()
                {
                    change = Some(target);
                }
            }
            muted(
                ui,
                format!(
                    "{} heavy atoms   ·   Protein Cα fit",
                    list(&m["heavyAtomIndices"]).len()
                ),
            );
        });
        if reference.is_some() {
            muted(
                ui,
                "Each run uses its own coordinates at the pinned sample.",
            );
        }
        ui.add_space(10.);
        let [a, b] = p.ids.map(|i| &m["rows"][i]);
        let rows = [a, b]
            .iter()
            .enumerate()
            .map(|(slot, row)| {
                let value = |k: &str| format!("{:.3}", num(&row[k][s]));
                vec![
                    format!("{}   {}", ["A", "B"][slot], label(&runs[p.ids[slot]])),
                    value("translation"),
                    angle(row, s),
                    value("deformation"),
                    value("total"),
                ]
            })
            .collect::<Vec<_>>();
        crate::table::show(
            ui,
            "motion-now",
            &[
                "Run",
                "Translation · Å",
                "Rotation",
                "Deformation · Å",
                "Total RMSD · Å",
            ],
            &rows,
            None,
        );
        if [a, b].iter().any(|r| r["rotation"][s].is_null()) {
            muted(
                ui,
                "Orientation is ambiguous. Only the minimum residual is available for that fit.",
            );
        }
        ui.add_space(12.);
        let columns = if ui.available_width() < 675. { 1 } else { 3 };
        for group in SERIES.chunks(columns) {
            ui.columns(group.len(), |cols| {
                for (col, (title, k)) in cols.iter_mut().zip(group) {
                    col.strong(*title);
                    let [y, z] = [a, b].map(|r| samples(&r[*k]));
                    if y.len() != n || z.len() != n {
                        muted(col, "Incomplete series. Inspect individual samples above.");
                        continue;
                    }
                    let mut trace = crate::chart::Trace::new(title, &y);
                    trace.times = Some(&times);
                    trace.focus = Some(s);
                    trace.b = Some(&z);
                    trace.height = 120.;
                    trace.interactive = true;
                    if let Some(i) = trace.show(col) {
                        ex.motion_sample = i;
                        col.ctx().request_repaint();
                    }
                }
            });
        }
        muted(ui, "Click any trace to move all three cursors.");
        heading(ui, "RMSD before fitting  →  centered  →  best fit");
        stages(ui, "A", a, s);
        stages(ui, "B", b, s);
        muted(ui,"Percentages show squared displacement removed at each step and the residual. Angles and distances have different units.");
        ui.collapsing("How to interpret the fit",|ui| {
            ui.label("Translation measures centroid displacement. Rotation is the shortest angle of a rigid fit of the centered reference. Deformation is the remaining heavy-atom RMSD.");
            ui.label("The fit keeps atom identities and weights them equally. Flexible groups can influence the angle. Equivalent atoms are never exchanged. Periodic wrapping may cause jumps. Each value measures net change from the reference.");
            ui.label("In 3D, compare violet reference carbons with the recorded ligand. Original keeps the reference in the protein frame. Centered removes translation. Best fit removes rotation as well. Atom shifts lists the distances between matching atoms after the selected step.");
        });
        if let Some(target) = change {
            self.reference(target);
        } else if view {
            self.view_motion();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_transform_the_reference_about_its_own_center() {
        let row = json!({"referenceXYZ":[[3,1,1],[1,1,1]],"referenceCenter":[2,1,1],
            "delta":[[1,2,3]],"matrix":[[[0,1,0],[-1,0,0],[0,0,1]]]});
        let original = row.clone();
        assert!(ghost(&row, 0, Fit::Off).is_none());
        assert_eq!(
            ghost(&row, 0, Fit::Original).unwrap()[0],
            Vec3::new(3., 1., 1.)
        );
        assert_eq!(
            ghost(&row, 0, Fit::Centered).unwrap()[0],
            Vec3::new(4., 3., 4.)
        );
        assert_eq!(
            ghost(&row, 0, Fit::Fitted).unwrap(),
            vec![Vec3::new(3., 4., 4.), Vec3::new(3., 2., 4.)]
        );
        assert_eq!(row, original);
    }
    #[test]
    fn include_remote_reference_and_rank_only_corresponding_heavy_atoms() {
        let d = json!({"split":1,"motion":{"heavyAtomIndices":[1,3]}});
        let x = [Vec3::ZERO, Vec3::X, Vec3::Y * 100., -Vec3::X];
        let q = [Vec3::X * 11., Vec3::ZERO, Vec3::X * 10.];
        assert_eq!(shifts(&d, &x, &q), vec![(3, 11.), (1, 10.)]);
        let (c, r) = bounds(&d, &x, &q, Vec3::ZERO, Fit::Original);
        assert_eq!(c, Vec3::X * 5.25);
        assert!(r > 6.25 && r < 8.);
    }
    #[test]
    fn no_rotation_for_ambiguous_fit() {
        let row = json!({"referenceXYZ":[[0,0,0]],"referenceCenter":[0,0,0],
            "delta":[[2,0,0]],"matrix":[null],"rotation":[null]});
        assert!(ghost(&row, 0, Fit::Fitted).is_none());
        assert!(ghost(&row, 0, Fit::Centered).is_some());
        assert_eq!(angle(&row, 0), "Unresolved");
    }
}
