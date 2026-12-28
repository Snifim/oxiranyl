//! Reference-to-current vectors in the recorded protein frame. Never use a fitted ligand ghost.
use super::*;
use probe::{atom, ids, Tools};
const GROUPS: [&str; 6] = ["Off", "D–H–A", "Torsion", "Residue", "Ligand", "Selected H"];

pub(super) fn controls(ui: &mut Ui, d: &J, t: &mut Tools) -> bool {
    let q = &d["probe"];
    let mut back = false;
    ui.horizontal_wrapped(|ui| {
        back = ui.button("Atom details").clicked();
        ui.checkbox(&mut t.show_h, "Polar H");
        if t.show_h {
            egui::ComboBox::from_id_salt("select-H")
                .width(113.)
                .selected_text(t.hydrogen.map_or("Choose H", |i| atom(d, i)))
                .show_ui(ui, |ui| {
                    for i in ids(&q["polar"]) {
                        ui.selectable_value(&mut t.hydrogen, Some(i), atom(d, i));
                    }
                    if list(&q["polar"]).is_empty() {
                        muted(ui, "No explicit polar H in selection");
                    }
                });
        }
        egui::ComboBox::from_id_salt("vector-group")
            .width(147.)
            .selected_text(format!("Vectors   {}", GROUPS[t.vectors]))
            .show_ui(ui, |ui| {
                for (i, &name) in GROUPS.iter().enumerate() {
                    if (i == 1 && list(&q["trio"]).is_empty())
                        || (i == 2 && list(&q["ids"]).is_empty())
                        || (i == 5 && t.hydrogen.is_none())
                    {
                        continue;
                    }
                    if ui.selectable_value(&mut t.vectors, i, name).changed() && i == 5 {
                        t.show_h = true;
                    }
                }
            });
        if !t.show_h && t.vectors == 5 {
            t.vectors = 0;
        }
        let title = if t.picking {
            "Cancel pick"
        } else {
            "Pick torsion"
        };
        if ui.toggle_value(&mut t.picking, title).changed() {
            if t.picking {
                t.path.clear();
            } else {
                t.path = ids(&q["ids"]);
            }
        }
        if t.picking {
            if ui.small_button("Undo").clicked() {
                t.path.pop();
            }
            let names = t
                .path
                .iter()
                .map(|i| tag(d, *i))
                .collect::<Vec<_>>()
                .join(" – ");
            muted(
                ui,
                format!("{} / 4   {names}   ·   Click bonded atoms", t.path.len()),
            );
        } else {
            muted(ui, format!("{} → current", breakdown::baseline(q)));
        }
    });
    back
}
pub(super) fn reference(d: &J, leg: usize, i: usize) -> Option<Vec3> {
    let split = count(&d["split"]);
    let q = &d["probe"];
    let v = if i >= split {
        &d["motion"]["rows"][leg]["referenceXYZ"][i - split]
    } else {
        let j = list(&q["referenceIds"])
            .iter()
            .position(|n| count(n) == i)?;
        &q["rows"][leg]["referenceXYZ"][j]
    };
    (list(v).len() == 3).then(|| vec3(v))
}
pub(super) fn group(d: &J, t: &Tools) -> Vec<usize> {
    let q = &d["probe"];
    match t.vectors {
        1 => ids(&q["trio"]),
        2 => ids(&q["ids"]),
        3 => [ids(&q["backbone"]), ids(&q["side"])].concat(),
        4 => ids(&d["motion"]["heavyAtomIndices"]),
        5 => t.hydrogen.into_iter().collect(),
        _ => vec![],
    }
}
pub(super) fn bounds(d: &J, t: &Tools, leg: usize, x: &[Vec3], s: usize) -> (Vec3, f32) {
    let q = &d["probe"];
    let mut indices = group(d, t);
    if indices.is_empty() || t.vectors == 5 {
        indices.extend(ids(&q["trio"]));
        if indices.len() < 2 {
            indices.extend(ids(&q["backbone"]));
        }
    }
    if t.show_h {
        indices.extend(t.hydrogen);
    }
    let mut pts = indices.iter().map(|&i| x[i]).collect::<Vec<_>>();
    if !unsafe_image(d, leg, s) && t.vectors != 0 {
        pts.extend(indices.iter().filter_map(|i| reference(d, leg, *i)));
    }
    if pts.is_empty() {
        pts.push(x[0]);
    }
    let center = pts.iter().copied().sum::<Vec3>() / pts.len() as f32;
    let span = pts.iter().map(|p| p.distance(center)).fold(1.35, f32::max);
    (center, span + 1.45)
}
pub(super) fn unsafe_image(d: &J, leg: usize, s: usize) -> bool {
    let q = &d["probe"];
    probe::flagged(&q["rows"][leg], q["sample"].as_u64().map(|i| i as usize), s)
}
pub(super) fn header(ui: &mut Ui, d: &J, t: &Tools, leg: usize, s: usize, x: &[Vec3]) {
    if unsafe_image(d, leg, s) {
        muted(ui, "Check periodic image · arrows hidden");
        return;
    }
    if t.vectors!=0 {muted(ui,"Short projection   ⊙ toward you   ⊗ away   ◇ lateral");}
    let q = &d["probe"];
    let row = &q["rows"][leg];
    if let Some(angle) = row["torsion"][s].as_f64() {
        ui.monospace(format!(
            "{angle:.1}°   Δ {}",
            probe::change(&row["torsionDelta"][s])
        ));
    }
    if let Some(i) = t.hydrogen.filter(|_| t.show_h) {
        if let Some(start) = reference(d, leg, i) {
            muted(
                ui,
                format!("{}   {:.3} Å", atom(d, i), x[i].distance(start)),
            );
        }
    }
}
fn project(camera: &render::Camera, rect: egui::Rect, c: Vec3, extent: f32, x: Vec3) -> egui::Pos2 {
    let r = camera.rot * (x - c);
    rect.center()
        + camera.pan
        + egui::vec2(r.x, -r.y) * (camera.zoom * rect.width().min(rect.height()) / (2. * extent))
}
pub(super) fn arrows(
    ui: &Ui,
    rect: egui::Rect,
    cam: &render::Camera,
    center: Vec3,
    extent: f32,
    d: &J,
    t: &Tools,
    leg: usize,
    s: usize,
    x: &[Vec3],
) {
    if t.vectors == 0 || unsafe_image(d, leg, s) {
        return;
    }
    let paint = ui.painter_at(rect);
    let dark = ui.visuals().dark_mode;
    for i in group(d, t) {
        let Some(start) = reference(d, leg, i) else {
            continue;
        };
        if !t.show_h && d["atoms"][i][0] == "H" {
            continue;
        }
        let a = project(cam, rect, center, extent, start);
        let b = project(cam, rect, center, extent, x[i]);
        let v = b - a;

        let color = crate::chart::series_color(
            if d["atoms"][i][0] == "H" {
                3
            } else if i >= count(&d["split"]) {
                2
            } else {
                1
            },
            dark,
        );
        if v.length()<4. {
            let delta=cam.rot*(x[i]-start);
            if delta.length()<1e-4 {continue;}
            if delta.z.abs() <= delta.x.hypot(delta.y) {
                let h=egui::vec2(5.,0.);
                let v=egui::vec2(0.,5.);
                paint.add(egui::Shape::convex_polygon(vec![b+h,b+v,b-h,b-v],appearance::colors(ui).viewport,(1.5,color)));
                continue;
            }
            paint.circle_filled(b,5.5,appearance::colors(ui).viewport);
            paint.circle_stroke(b,5.,(1.5,color));
            if delta.z>=0. {paint.circle_filled(b,2.,color);}
            else {for sign in [-1.,1.] {let arm=egui::vec2(2.4,sign*2.4);paint.line_segment([b-arm,b+arm],(1.5,color));}}
            continue;
        }
        let head = v.normalized() * v.length().min(9.) * 0.75;
        let side = egui::vec2(-head.y, head.x) * 0.52;
        for (width, ink) in [(4., appearance::colors(ui).viewport), (1.8, color)] {
            paint.line_segment([a, b], (width, ink));
            paint.line_segment([b, b - head + side], (width, ink));
            paint.line_segment([b, b - head - side], (width, ink));
            paint.circle_stroke(a, 2.4, (width, ink));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_origins_use_the_pinned_run_and_original_atom_indices() {
        let d = json!({"split":3,
            "motion":{"heavyAtomIndices":[3], "rows":[{"referenceXYZ":[[1,2,3]]},{"referenceXYZ":[[4,5,6]]}]},
            "probe":{"referenceIds":[2], "rows":[{"referenceXYZ":[[7,8,9]]},{"referenceXYZ":[[10,11,12]]}]}});
        assert_eq!(reference(&d, 0, 2), Some(Vec3::new(7., 8., 9.)));
        assert_eq!(reference(&d, 1, 3), Some(Vec3::new(4., 5., 6.)));
        assert_eq!(reference(&d, 0, 0), None);
        assert_eq!(reference(&d, 0, 4), None);
        let t = Tools {
            vectors: 4,
            ..Default::default()
        };
        assert_eq!(group(&d, &t), vec![3]);
    }
}
