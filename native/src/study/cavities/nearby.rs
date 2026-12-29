//! Diagnostic comparison only. Never provide an alternative center to a study job.
use super::*;
use crate::document::source_hash;

pub(super) const LIMIT: u64 = 4_000_000;

fn digest(value: &J) -> String {
    let mut value = value.clone();
    value.sort_all_objects();
    source_hash(&value.to_string())
}

fn number(v: &J) -> Option<f64> {
    v.as_str()?.parse::<f64>().ok().filter(|n| n.is_finite())
}

fn grid(v: &J) -> Option<[i64; 3]> {
    let p = serde_json::from_value::<[i64; 3]>(v.clone()).ok()?;
    p.iter()
        .all(|x| x.unsigned_abs() <= 100002 && x % 2 == 0)
        .then_some(p)
}

fn valid_point(q: &J, peak: &J, detail: &J) -> bool {
    let (Some(center), Some(origin), Some(clearance), Some(side)) = (
        grid(&q["center"]),
        grid(&peak["center"]),
        number(&q["sourceClearance"]),
        q["side"].as_u64(),
    ) else {
        return false;
    };
    let delta = std::array::from_fn::<_, 3, _>(|i| (center[i] - origin[i]).unsigned_abs());
    let squared = delta.iter().map(|v| v * v).sum::<u64>();
    q.as_object().is_some_and(|m| m.len() == 7)
        && matches!(squared, 4 | 8 | 12 | 16)
        && q["shiftSquared"] == squared
        && (16..=32).contains(&side)
        && (side == 16 || side % 4 == 2)
        && peak["side"]
            .as_u64()
            .is_some_and(|s| s.abs_diff(side) <= 2 * delta.into_iter().max().unwrap())
        && q["pairs"].as_u64().is_some_and(|n| (6..=13).contains(&n))
        && q["radiusMilli"]
            .as_u64()
            .is_some_and(|n| (3250..=6000).contains(&n))
        && q["liningOK"] == true
        && clearance >= 3.25
        && list(&detail["atoms"]).iter().all(|a| {
            // Each known original obstruction bounds the new nearest-atom distance from above.
            let mut d2 = 0.;
            for (i, x) in center.iter().enumerate() {
                let Some(atom) = number(&a["position"][i]) else {
                    return false;
                };
                d2 += (atom - *x as f64).powi(2);
            }
            d2.sqrt() + 1e-8 >= clearance
        })
}

fn valid_row(row: &J, peak: &J, detail: &J, i: usize) -> bool {
    let Some(n) = row["considered"].as_u64() else {
        return false;
    };
    let counts = &row["counts"];
    if !row
        .as_object()
        .is_some_and(|m| m.len() == 6 && m.contains_key("point"))
        || row["identity"] != peak["identity"]
        || row["rank"] != i
        || n > 32
        || !peak["sites"].as_u64().is_some_and(|s| n < s)
        || !counts.as_object().is_some_and(|m| m.len() == 4)
    {
        return false;
    }
    let mut total = 0;
    for key in ["size", "lining", "obstructed", "passing"] {
        let Some(v) = counts[key].as_u64().filter(|v| *v <= n) else {
            return false;
        };
        total += v;
    }
    if total != n {
        return false;
    }
    if detail["waterReview"] != true {
        return row["status"] == "excluded" && n == 0 && row["point"].is_null();
    }
    // A component has at least three six-connected positions, so the first
    // two other positions lie within two grid steps of the peak.
    if n < 2 || peak["sourceBlocked"] != true {
        return false;
    }
    if counts["passing"] == 0 {
        row["status"] == "no-clear-point" && row["point"].is_null()
    } else {
        row["status"] == "comparison" && valid_point(&row["point"], peak, detail)
    }
}

// Called after evidence::valid verifies the original peaks and atom identities.
pub(super) fn valid(data: &J) -> bool {
    let c = &data["comparison"];
    let rows = list(&c["rows"]);
    c.as_object().is_some_and(|m| m.len() == 3)
        && c["method"] == "same-component/1"
        && c["inspectionSHA256"] == data["inspectionSHA256"]
        && c["rows"].is_array()
        && rows.len() == list(&data["candidates"]).len()
        && rows
            .iter()
            .enumerate()
            .all(|(i, r)| valid_row(r, &data["candidates"][i], &data["inspection"][i], i))
        && data["comparisonSHA256"] == digest(c)
}

fn receipt(data: &J) -> Option<Vec<u8>> {
    let mut record = json!({"schema":"oxiranyl-site-comparison/1","inspection":evidence::note(data),
        "comparison":data["comparison"],"comparisonSHA256":data["comparisonSHA256"],
        "limits":"Comparison only. Shift is measured in Å. Same grid region does not establish the same biological pocket. Every original hold remains."});
    record.sort_all_objects();
    serde_json::to_vec_pretty(&record)
        .ok()
        .filter(|bytes| bytes.len() as u64 <= LIMIT)
}

pub(super) fn check(data: &J, saved: &str) -> bool {
    saved.len() as u64 <= LIMIT && receipt(data).as_deref() == Some(saved.as_bytes())
}

pub(super) fn export(data: &J) -> String {
    match receipt(data) {
        Some(bytes) => crate::dialogs::save_owned("site-comparison.json", bytes),
        None => "Comparison too large to save. Use a smaller reviewed input.".into(),
    }
}

pub(super) fn show(ui: &mut Ui, data: &J, index: usize) {
    let row = &data["comparison"]["rows"][index];
    if !matches!(
        row["status"].as_str(),
        Some("comparison" | "no-clear-point")
    ) {
        return;
    }
    let c = &row["counts"];
    let q = &row["point"];
    ui.separator();
    if q.is_object() {
        let peak = &data["candidates"][index];
        let shift = num(&q["shiftSquared"]).sqrt();
        ui.strong(format!("Nearby point · {shift:.2} Å shift"));
        small(
            ui,
            "Cross = original peak. Diamond = comparison. Rotate to separate overlapping markers.",
        );
        ui.label(format!(
            "Center {} Å · side {} → {} Å",
            q["center"], peak["side"], q["side"]
        ));
        let old = list(&data["inspection"][index]["atoms"])
            .iter()
            .filter_map(|a| number(&a["distance"]))
            .fold(f64::INFINITY, f64::min);
        let old = if old >= 3.2495 {
            "<3.250".to_owned()
        } else {
            format!("{old:.3}")
        };
        ui.label(format!(
            "Original atoms · {old} → {:.3} Å",
            number(&q["sourceClearance"]).unwrap_or_default()
        ));
        ui.label(format!(
            "Retained atoms · {:.3} → {:.3} Å",
            num(&peak["radiusMilli"]) / 1000.,
            num(&q["radiusMilli"]) / 1000.
        ));
        small(ui,"Nearest heavy atom to each center. Identity may change. A clear point in the same grid region can miss the biological site.");
    } else {
        ui.strong("No clear alternative within 4 Å");
    }
    small(
        ui,
        &format!(
            "{} of {} passed · {} obstructed · {} too large · {} insufficient lining",
            c["passing"], row["considered"], c["obstructed"], c["size"], c["lining"]
        ),
    );
    ui.colored_label(
        ui.visuals().warn_fg_color,
        "Comparison only. Original hold remains. Waters unchanged.",
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> J {
        let mut d = evidence::tests::fixture();
        let mut rows = Vec::new();
        for (i, p) in list(&d["candidates"]).iter().enumerate() {
            let mut row = json!({"rank":i,"identity":p["identity"],"status":"excluded","point":null,
                "considered":0,"counts":{"size":0,"lining":0,"passing":0,"obstructed":0}});
            if i == 1 {
                row["status"] = json!("comparison");
                row["considered"] = json!(2);
                row["counts"]["obstructed"] = json!(1);
                row["counts"]["passing"] = json!(1);
                row["point"] = json!({"center":[0,2,2],"liningOK":true,"pairs":8,"side":16,"radiusMilli":4000,
                    "shiftSquared":4,"sourceClearance":"4.0"});
            }
            rows.push(row);
        }
        d["comparison"] = json!({"method":"same-component/1","inspectionSHA256":d["inspectionSHA256"],"rows":rows});
        d["comparisonSHA256"] = json!(digest(&d["comparison"]));
        d
    }

    #[test]
    fn reject_incoherent_comparisons_even_when_rehashed() {
        let data = fixture();
        assert!(evidence::valid(&data, "sample") && valid(&data));
        for (path, bad) in [
            ("/inspectionSHA256", json!("old")),
            ("/rows/0/status", json!("no-clear-point")),
            ("/rows/1/status", json!("excluded")),
            ("/rows/1/identity", json!("wrong")),
            ("/rows/1/rank", json!(2)),
            ("/rows/1/point/center", json!([i64::MAX, 2, 2])),
            ("/rows/1/point/shiftSquared", json!(16)),
            ("/rows/1/point/liningOK", json!(false)),
            ("/rows/1/point/sourceClearance", json!("NaN")),
            ("/rows/1/point/sourceClearance", json!("4.1")),
            ("/rows/1/point/sourceClearance", json!("3.249")),
            ("/rows/1/point/side", json!(32)),
            ("/rows/1/considered", json!(0)),
            ("/rows/1/counts/size", json!(1)),
            ("/rows/1/counts/passing", json!(-1)),
            ("/rows/1/point", J::Null),
            ("/rows", json!([])),
        ] {
            let mut d = data.clone();
            *d["comparison"].pointer_mut(path).unwrap() = bad;
            d["comparisonSHA256"] = json!(digest(&d["comparison"]));
            assert!(!valid(&d), "{path}");
        }
        let mut d = data.clone();
        d["comparison"]["rows"][1]["point"] = J::Null;
        d["comparison"]["rows"][1]["status"] = json!("no-clear-point");
        d["comparison"]["rows"][1]["counts"]["passing"] = json!(0);
        d["comparison"]["rows"][1]["counts"]["obstructed"] = json!(2);
        assert!(!valid(&d));
        d["comparisonSHA256"] = json!(digest(&d["comparison"]));
        assert!(valid(&d));
        assert!(evidence::marker(&d, Some(1)).unwrap().comparison.is_none());
        assert_eq!(evidence::note(&d), evidence::note(&data));
    }

    #[test]
    fn receipts_are_exact_and_do_not_import_coordinates() {
        let data = fixture();
        let s = String::from_utf8(receipt(&data).unwrap()).unwrap();
        assert!(check(&data, &s));
        for bad in [
            s.replacen('{', "{\"schema\":0,", 1),
            s.replacen('{', "{\"new\":0,", 1),
            s[..s.len() - 1].to_string(),
            format!("{s}\n"),
            " ".repeat(LIMIT as usize + 1),
        ] {
            assert!(!check(&data, &bad));
        }
        for k in ["file", "index", "selection"] {
            let mut other = data.clone();
            other["binding"][k] = json!("different");
            assert!(!check(&other, &s));
        }
        let mut changed = data.clone();
        changed["comparison"]["rows"][1]["point"]["side"] = json!(18);
        assert!(!check(&changed, &s));
        changed = data.clone();
        changed["request"] = json!(48);
        assert!(check(&changed, &s));
    }

    #[test]
    fn filtered_comparison_is_read_only_at_small_widths() {
        let d = fixture();
        for width in [280., 320., 410.] {
            let mut panel = crate::ui_test::Panel::new(width);
            let mut filter = 0;
            let mut preview = None;
            macro_rules! draw {
                () => {
                    |ui: &mut Ui| {
                        assert!(
                            evidence::regions(ui, &d, &mut filter, &mut preview, true).is_none()
                        );
                    }
                };
            }
            panel.show(draw!());
            panel.click("Nearby 1", draw!());
            panel.click("Void 2 · Water review", draw!());
            panel.click("Locate in viewer", draw!());
            panel.click("Use this center and side", draw!());
            assert_eq!(preview, Some(1));
            assert!(panel
                .labels
                .iter()
                .any(|(s, _, _)| s.contains("2.00 Å shift")));
            for (s, b, c) in &panel.labels {
                assert!(
                    b.right() <= c.right() + 1. && b.left() >= c.left() - 1.,
                    "{s} at {width}"
                );
            }
            panel.click("Clear marker", draw!());
            assert!(preview.is_none());
        }
    }

    #[test]
    fn caption_avoids_obstruction_after_edge_clamping() {
        let d = fixture();
        let mark = evidence::marker(&d, Some(1)).unwrap();
        let rect = egui::Rect::from_min_size(egui::pos2(10., 10.), egui::vec2(250., 250.));
        for scale in [1., 2.] {
            let mut panel = crate::ui_test::Panel::new(560.);
            panel.scale(scale);
            for x in [-119., 0., 119.] {
                let mut camera = render::Camera::default();
                camera.rot = glam::Quat::from_rotation_x(-std::f32::consts::FRAC_PI_2);
                camera.zoom = 1.;
                camera.pan = egui::vec2(x, 0.);
                panel.show(|ui| mark.paint(ui, rect, &camera, mark.center, 10.));
                let at = rect.center() + camera.pan;
                let (_, bounds, _) = panel
                    .labels
                    .iter()
                    .find(|(s, _, _)| s.contains("2.00 Å shift"))
                    .expect("visible caption");
                assert!(rect.contains_rect(bounds.expand(3.)));
                assert!(!bounds.expand(11.).contains(at - egui::vec2(0., 25.)));
                assert!(!bounds.expand(16.).contains(at + egui::vec2(0., 25.)));
                assert!(!bounds.expand(14.).contains(at));
                assert!(!SiteMarker::allow_site_edits(Some(&mark), true));
            }
        }
    }

    #[test]
    fn end_on_comparison_keeps_true_shift() {
        let mark = evidence::marker(&fixture(), Some(1)).unwrap();
        assert!(!SiteMarker::allow_site_edits(Some(&mark), true));
        let mut panel = crate::ui_test::Panel::new(280.);
        let rect = egui::Rect::from_min_size(egui::pos2(10., 10.), egui::vec2(250., 250.));
        for (angle, label) in [
            (0., "Overlap · 2.00 Å · rotate"),
            (std::f32::consts::FRAC_PI_2, "Void 2 · 2.00 Å shift"),
        ] {
            let mut camera = render::Camera::default();
            camera.rot = glam::Quat::from_rotation_y(angle);
            camera.zoom = 1.5;
            panel.show(|ui| mark.paint(ui, rect, &camera, mark.center, 10.));
            assert!(panel.labels.iter().any(|(s, _, _)| s == label));
        }
    }

    #[test]
    #[ignore = "Approved bundled Mac runtime and synthetic fixture only"]
    fn packaged_wire_nearby() {
        let output = std::process::Command::new(std::env::var("OXIRANYL_SITE_PYTHON").unwrap())
            .args([
                "-I",
                "-B",
                "../tests/check_lab_0152.py",
                "--packaged",
                "--wire",
            ])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let d: J = serde_json::from_slice(&output.stdout).unwrap();
        let reply = &d["response"];
        assert!(evidence::valid(reply, d["input"].as_str().unwrap()) && valid(reply));
        assert_eq!(
            evidence::marker(reply, Some(0)).unwrap().comparison,
            Some(Vec3::new(-2., 0., 0.))
        );
        assert!(check(
            reply,
            &String::from_utf8(receipt(reply).unwrap()).unwrap()
        ));
    }

    #[test]
    #[ignore = "Approved public 12-pair replay on the staged Mac only"]
    fn packaged_wire_public_panel() {
        let output = std::process::Command::new(std::env::var("OXIRANYL_SITE_PYTHON").unwrap())
            .args(["-I", "-B", "tests/check_wire_0152.py", "--packaged"])
            .current_dir(
                std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                    .parent()
                    .unwrap(),
            )
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let replies: Vec<J> = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(replies.len(), 8);
        let mut shifts = 0;
        for item in replies {
            let reply = &item["response"];
            assert!(evidence::valid(reply, item["input"].as_str().unwrap()));
            assert!(valid(reply));
            assert!(check(
                reply,
                &String::from_utf8(receipt(reply).unwrap()).unwrap()
            ));
            for (i, row) in list(&reply["comparison"]["rows"]).iter().enumerate() {
                if row["point"].is_object() {
                    shifts += 1;
                    let mark = evidence::marker(reply, Some(i)).unwrap();
                    assert!(mark.comparison.is_some());
                    assert!(!evidence::usable(
                        &reply["candidates"][i],
                        &reply["inspection"][i]
                    ));
                }
            }
        }
        assert_eq!(shifts, 4); // Three primary shifts plus a second copy of one region.
    }
}
