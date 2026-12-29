//! Keep the review separate from the immutable /1 proposal.
use super::*;
use crate::document::source_hash;

fn decimal(v: &J) -> Option<f64> {
    v.as_str()?.parse::<f64>().ok().filter(|x| x.is_finite())
}

fn position(a: &J) -> Option<[f64; 3]> {
    let p = &a["position"];
    if list(p).len() != 3 {
        return None;
    }
    Some([decimal(&p[0])?, decimal(&p[1])?, decimal(&p[2])?])
}

fn atom_valid(a: &J, center: [f64; 3]) -> bool {
    let (Some(xyz), Some(d)) = (position(a), decimal(&a["distance"])) else {
        return false;
    };
    let measured = xyz
        .iter()
        .zip(center)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt();
    (0.0..3.25).contains(&d)
        && (measured - d).abs() < 1e-8
        && [
            "chain",
            "segment",
            "component",
            "insertion",
            "atom",
            "element",
            "alt",
        ]
        .iter()
        .all(|k| a[*k].is_string())
        && a["number"].is_i64()
        && a["water"].is_boolean()
        && a["unique"].is_boolean()
        && decimal(&a["occupancy"]).is_some_and(|o| o > 0. && o <= 1.0001)
        && (a["water"] == false
            || (a["element"] == "O"
                && matches!(a["component"].as_str(), Some("HOH" | "WAT" | "DOD"))))
}

// Reproduce study_plan.digest without changing its ASCII archive encoding.
fn proposal_id(binding: &J, p: &J) -> String {
    use std::fmt::Write;
    let mut encoded = json!([binding, p]);
    if let Some(fields) = encoded[1].as_object_mut() {
        fields.remove("identity");
    }
    encoded.sort_all_objects();
    let mut text = String::new();
    for unit in encoded.to_string().encode_utf16() {
        if unit < 127 {
            text.push(unit as u8 as char);
        } else {
            write!(&mut text, "\\u{unit:04x}").unwrap();
        }
    }
    source_hash(&text)
}

fn geometry(p: &J) -> bool {
    let Ok(extent) = serde_json::from_value::<[u64; 3]>(p["extent"].clone()) else {
        return false;
    };
    let Ok(center) = serde_json::from_value::<[i64; 3]>(p["center"].clone()) else {
        return false;
    };
    center
        .iter()
        .all(|x| x.unsigned_abs() <= 100002 && x % 2 == 0)
        && extent.iter().all(|x| *x <= 1022 && x % 2 == 0)
        && p["side"] == 16u64.max(2 * extent.into_iter().max().unwrap() + 10)
        && p["sites"]
            .as_u64()
            .is_some_and(|v| (3..=500000).contains(&v))
        && p["pairs"].as_u64().is_some_and(|v| (6..=13).contains(&v))
        && p["radiusMilli"]
            .as_u64()
            .is_some_and(|v| (3250..=6000).contains(&v))
        && p["modeledTail"].is_boolean()
        && !list(&p["chains"]).is_empty()
        && list(&p["lining"]).len() >= 3
        && ["chains", "lining", "issues"]
            .iter()
            .all(|k| list(&p[*k]).iter().all(J::is_string))
}

fn consistent(p: &J, d: &J, i: usize) -> bool {
    let Ok(center) = serde_json::from_value::<[f64; 3]>(p["center"].clone()) else {
        return false;
    };
    let (Some(count), Some(side)) = (d["count"].as_u64(), p["side"].as_u64()) else {
        return false;
    };
    let atoms = list(&d["atoms"]);
    let full = count <= 64;
    let size = side <= 32;
    if p["rank"] != i
        || d["rank"] != i
        || d["identity"] != p["identity"]
        || !p["identity"]
            .as_str()
            .is_some_and(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
        || side < 16
        || p["boxEligible"] != size
        || p["sourceBlocked"] != (count > 0)
        || !p["issues"].is_array()
        || list(&p["issues"]).len() != usize::from(!size) + usize::from(count > 0)
        || count > 250000
        || d["complete"] != full
        || !d["atoms"].is_array()
        || atoms.len() != count.min(64) as usize
        || !atoms.iter().all(|a| atom_valid(a, center))
    {
        return false;
    }
    let n = atoms.iter().filter(|a| a["water"] == true).count();
    let kind = if atoms.is_empty() {
        "clear"
    } else if n == 0 {
        "other"
    } else if n == atoms.len() {
        "water"
    } else {
        "mixed"
    };
    let review = full
        && size
        && kind == "water"
        && atoms
            .iter()
            .all(|a| a["unique"] == true && a["alt"] == "" && decimal(&a["occupancy"]) == Some(1.));
    (!full || d["kind"] == kind) && d["waterReview"] == review
}

pub(super) fn checksum(data: &J) -> String {
    // Only integer, text and boolean scalars. Match the worker's sorted UTF-8 wire copy.
    let mut value = json!({"binding":data["binding"],"candidates":data["candidates"],
        "clusters":data["clusters"],"inspection":data["inspection"]});
    value.sort_all_objects();
    source_hash(&value.to_string())
}

pub(super) fn valid(data: &J, raw: &str) -> bool {
    let b = &data["binding"];
    let candidates = list(&data["candidates"]);
    let details = list(&data["inspection"]);
    let mut seen = std::collections::HashSet::new();
    b["file"] == source_hash(raw)
        && b["source"] == source_hash(inspection::original(raw))
        && data["candidates"].is_array()
        && data["inspection"].is_array()
        && candidates.len() <= 12
        && candidates.len() == details.len()
        && data["clusters"]
            .as_u64()
            .is_some_and(|n| n >= candidates.len() as u64)
        && candidates
            .iter()
            .zip(details)
            .enumerate()
            .all(|(i, (p, d))| {
                geometry(p)
                    && consistent(p, d, i)
                    && p["identity"] == proposal_id(b, p)
                    && seen.insert(p["identity"].as_str())
            })
        && data["inspectionSHA256"] == checksum(data)
}

pub(super) fn usable(p: &J, d: &J) -> bool {
    p["issues"] == json!([])
        && p["sourceBlocked"] == false
        && p["boxEligible"] == true
        && d["complete"] == true
        && d["count"] == 0
        && d["kind"] == "clear"
}

fn reason(p: &J, d: &J) -> &'static str {
    if !d["complete"].as_bool().unwrap_or(false) {
        "Detail limit"
    } else if p["boxEligible"] != true {
        "Too large"
    } else if usable(p, d) {
        "Clear center"
    } else if d["waterReview"] == true {
        "Water review"
    } else if d["kind"] == "water" {
        "Uncertain water"
    } else if d["kind"] == "mixed" {
        "Mixed atoms"
    } else {
        "Source atoms"
    }
}

pub(super) fn note(data: &J) -> J {
    json!({"schema":"oxiranyl-site-inspection/1","version":env!("CARGO_PKG_VERSION"),
        "binding":data["binding"],"clusters":data["clusters"],"inspectionSHA256":data["inspectionSHA256"],
        "inspection":data["inspection"],"candidates":data["candidates"],
        "units":"Coordinates and center distances in Å. Ranks are zero-based in JSON.",
        "limits":"Original heavy atoms strictly inside 3.25 Å. Nearest 64 per proposal. Water review never authorizes removal. Clear centers still require independent site and box review."})
}

pub(super) fn marker(data: &J, index: Option<usize>) -> Option<crate::study::SiteMarker> {
    let i = index?;
    let center =
        serde_json::from_value::<[f32; 3]>(data["candidates"][i]["center"].clone()).ok()?;
    let points = list(&data["inspection"][i]["atoms"])
        .iter()
        .filter_map(|a| {
            Some((
                Vec3::from_array(position(a)?.map(|x| x as f32)),
                a["water"] == true,
            ))
        })
        .collect();
    Some(crate::study::SiteMarker {
        center: Vec3::from_array(center),
        comparison: serde_json::from_value::<[f32; 3]>(
            data["comparison"]["rows"][i]["point"]["center"].clone(),
        )
        .ok()
        .map(Vec3::from_array),
        rank: i + 1,
        points,
    })
}

fn explain(ui: &mut Ui, d: &J) {
    let atoms = list(&d["atoms"]);
    if atoms.is_empty() {
        return;
    }
    ui.strong(format!("{} original atoms inside 3.25 Å", d["count"]));
    if d["complete"] != true {
        ui.label("Only the nearest 64 shown. Review the original externally.");
    }
    if d["waterReview"] == true {
        small(ui,"Water oxygen only. Inspect its environment before choosing a site. Proximity cannot establish displacement or conservation.");
    } else if d["kind"] == "water" && d["complete"] == true && d["waterReview"] == false {
        small(
            ui,
            "Check alternate, partial or repeated waters and the proposed box size.",
        );
    }
    egui::ScrollArea::vertical()
        .max_height(170.)
        .id_salt("atoms")
        .show(ui, |ui| {
            for a in atoms {
                let alt = a["alt"].as_str().unwrap_or_default();
                let chain = a["chain"].as_str().filter(|s| !s.is_empty()).unwrap_or("–");
                let key = |k: &str| a[k].as_str().unwrap_or_default();
                ui.label(format!(
                    "{chain}:{}{} {} · {} {}",
                    a["number"],
                    key("insertion"),
                    key("component"),
                    key("atom"),
                    alt
                ));
                let dist = decimal(&a["distance"]).unwrap_or_default();
                let shown = if dist >= 3.2495 {
                    "<3.250".to_string()
                } else {
                    format!("{dist:.3}")
                };
                small(
                    ui,
                    &format!(
                        "{shown} Å to center · {:.2}% occupied",
                        100. * decimal(&a["occupancy"]).unwrap_or_default()
                    ),
                );
                if !key("segment").is_empty() {
                    small(ui, &format!("Segment {}", key("segment")));
                }
            }
        });
}

pub(super) fn regions(
    ui: &mut Ui,
    data: &J,
    filter: &mut usize,
    preview: &mut Option<usize>,
    can_apply: bool,
) -> Option<usize> {
    let rows = list(&data["candidates"]);
    let evidence = list(&data["inspection"]);
    let mut select = None;
    let bucket = |i: usize| {
        if usable(&rows[i], &evidence[i]) {
            1
        } else if evidence[i]["waterReview"] == true {
            2
        } else {
            3
        }
    };
    let comparison = |i: usize| data["comparison"]["rows"][i]["point"].is_object();
    let mut counts = [
        rows.len(),
        0,
        0,
        0,
        (0..rows.len()).filter(|i| comparison(*i)).count(),
    ];
    for i in 0..rows.len() {
        counts[bucket(i)] += 1;
    }
    ui.horizontal_wrapped(|ui| {
        for (i, label) in ["All", "Clear", "Water review", "Other holds", "Nearby"]
            .iter()
            .enumerate()
        {
            if ui
                .selectable_value(filter, i, format!("{label} {}", counts[i]))
                .changed()
            {
                *preview = None;
            }
        }
    });
    if counts[*filter] == 0 {
        small(ui, "No regions in this group.");
    }
    if let Some(i) = *preview {
        ui.strong(format!("Locating void {} · box unchanged", i + 1));
        small(ui,"Projected through the structure. Cross = center, circles = water, squares = other atoms. Rotate to check depth. Clear the marker to pick atoms or drag the box.");
        if ui.button("Clear marker").clicked() {
            *preview = None;
        }
    }
    if *filter == 4 && counts[4] == 0 {
        small(
            ui,
            "No comparison point passed. Open Water review to inspect exclusions.",
        );
    }
    for (i, p) in rows.iter().enumerate() {
        if !match *filter {
            0 => true,
            4 => comparison(i),
            k => bucket(i) == k,
        } {
            continue;
        }
        let d = &evidence[i];
        ui.push_id((&p["identity"].as_str(), i), |ui| {
            ui.collapsing(format!("Void {} · {}", i + 1, reason(p, d)), |ui| {
                if ui
                    .selectable_label(*preview == Some(i), "Locate in viewer")
                    .clicked()
                {
                    *preview = if *preview == Some(i) { None } else { Some(i) };
                }
                ui.label(format!(
                    "{:.2} Å retained clearance",
                    num(&p["radiusMilli"]) / 1000.
                ));
                super::nearby::show(ui, data, i);
                explain(ui, d);
                super::details(ui, p);
                if can_apply
                    && ui
                        .add_enabled(usable(p, d), egui::Button::new("Use this center and side"))
                        .clicked()
                {
                    *preview = None;
                    select = Some(i);
                }
            });
        });
    }
    select
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    pub(in crate::study::cavities) fn fixture() -> J {
        let sha = source_hash("sample");
        let mut value = json!({"binding":{"file":sha,"source":sha},"clusters":3,
            "candidates":[],"inspection":[]});
        for i in 0..3 {
            let id = source_hash(&format!("candidate{i}"));
            let mut p = json!({"rank":i,"identity":id,"center":[0,2,4],"side":16,"extent":[2,2,2],
                "modeledTail":false,"lining":["A:1 · 4 Å","A:2 · 5 Å","A:3 · 6 Å"],"chains":["A"],"sites":3,"pairs":11,"radiusMilli":4400,
                "issues":[],"sourceBlocked":false,"boxEligible":true});
            let mut row = json!({"rank":i,"identity":id,"kind":"clear","waterReview":false,
                "count":0,"complete":true,"atoms":[]});
            if i == 1 {
                p["issues"] = json!(["1 source atom label inside 3.25 Å · A:46 HOH O"]);
                p["sourceBlocked"] = json!(true);
                row["kind"] = json!("water");
                row["count"] = json!(1);
                row["waterReview"] = json!(true);
                row["atoms"] = json!([{"chain":"A","segment":"B","number":46,"component":"HOH","atom":"O",
                    "insertion":"","element":"O","alt":"","unique":true,"occupancy":"1.0","water":true,
                    "distance":"2.0","position":["0.0","2.0","6.0"]}]);
            }
            p["identity"] = json!(proposal_id(&value["binding"], &p));
            row["identity"] = p["identity"].clone();
            value["candidates"].as_array_mut().unwrap().push(p);
            value["inspection"].as_array_mut().unwrap().push(row);
        }
        value["inspectionSHA256"] = json!(checksum(&value));
        value
    }
    #[test]
    fn reject_detached_or_incomplete_details() {
        let data = fixture();
        assert!(valid(&data, "sample"));
        assert!(!valid(&data, "changed"));
        for (path, bad) in [
            ("/binding/source", json!("wrong")),
            ("/candidates/0/center/0", json!(2)),
            ("/candidates/0/extent", J::Null),
            ("/inspection/1/atoms", json!([])),
            ("/inspection/1/atoms/0/position/2", json!("5.1")),
            ("/inspection/1/atoms/0/occupancy", json!("0.7")),
            (
                "/inspection/1/identity",
                data["inspection"][0]["identity"].clone(),
            ),
            ("/candidates/1/issues", json!([])),
            ("/candidates/0/side", json!(34)),
        ] {
            let mut copy = data.clone();
            *copy.pointer_mut(path).unwrap() = bad;
            copy["inspectionSHA256"] = json!(checksum(&copy));
            assert!(!valid(&copy, "sample"), "{path}");
        }
        let mut stale = data.clone();
        stale["inspection"][1]["atoms"][0]["chain"] = json!("C");
        assert!(!valid(&stale, "sample"));
    }

    #[test]
    fn protein_preview_has_no_apply_action() {
        let data = fixture();
        let mut panel = crate::ui_test::Panel::new(280.);
        let (mut filter, mut preview) = (0, None);
        let mut draw =
            |ui: &mut Ui| assert!(regions(ui, &data, &mut filter, &mut preview, false).is_none());
        panel.section("Void 1 · Clear center", "Locate in viewer", &mut draw);
        assert!(!panel
            .labels
            .iter()
            .any(|(s, _, _)| s == "Use this center and side"));
        assert_eq!(preview, Some(0));
    }
    #[test]
    fn filtered_water_marker_never_applies_or_renumbers_a_region() {
        let data = fixture();
        for width in [280., 320., 410.] {
            let mut panel = crate::ui_test::Panel::new(width);
            let mut f = 0;
            let mut preview = None;
            let mut select = None;
            macro_rules! draw {
                () => {
                    |ui: &mut Ui| {
                        if let Some(i) = regions(ui, &data, &mut f, &mut preview, true) {
                            select = Some(i);
                        }
                    }
                };
            }
            panel.show(draw!());
            panel.click("Water review 1", draw!());
            panel.click("Void 2 · Water review", draw!());
            panel.click("Locate in viewer", draw!());
            assert_eq!(preview, Some(1));
            let overlay = marker(&data, preview).unwrap();
            assert_eq!(overlay.rank, 2);
            assert_eq!(overlay.points, vec![(Vec3::new(0., 2., 6.), true)]);
            assert!(panel.labels.iter().any(|(s, _, _)| s.contains("2.000 Å")));
            for (s, b, c) in &panel.labels {
                assert!(b.right() <= c.right() + 1., "clip {s} at {width}");
            }
            panel.click("Use this center and side", draw!());
            assert_eq!(select, None);
            assert_eq!(note(&data)["candidates"], data["candidates"]);
            panel.click("Clear 2", draw!());
            assert_eq!(preview, None);
            panel.click("Void 3 · Clear center", draw!());
            panel.click("Use this center and side", draw!());
            assert_eq!(select, Some(2));
        }
    }

    #[test]
    #[ignore = "Requires the local Mac runtime and approved synthetic control"]
    fn packaged_wire_format() {
        let output = std::process::Command::new(std::env::var("OXIRANYL_SITE_PYTHON").unwrap())
            .args([
                "-I",
                "-B",
                "../tests/check_lab_0151.py",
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
        let data: J = serde_json::from_slice(&output.stdout).unwrap();
        assert!(valid(&data["response"], data["input"].as_str().unwrap()));
        assert_eq!(data["response"]["inspection"][0]["waterReview"], true);
    }
}
