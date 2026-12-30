use super::*;
use serde_json::json;

fn fixture() -> J {
    json!({"sha256":"a".repeat(64),"rdkit":"test","steps":[{"balanced":true, "sourceId":"26",
        "notes":[{"ref":"7","text":"2 eq","side":"Above","candidates":[{"unit":"eq","value":"2"}]}],
        "rows":[
        {"name":"A","role":"reactant","record":"10","formula":"X","smiles":"X","mw":100.,"equiv":1},
        {"name":"B","role":"reactant","record":"20","formula":"Y","smiles":"Y","mw":200.,"equiv":0.5},
        {"name":"P","role":"product","record":"30","formula":"Z","smiles":"Z","mw":160.,"equiv":1.5},
        {"name":"Helper","role":"agent","record":"40","formula":"Q","smiles":"Q","mw":75.,"equiv":null}
    ]}]})
}
fn example() -> Book {
    let mut b = Book::default();
    b.append(&fixture(), &[0], false).unwrap();
    let s = &mut b.steps[0];
    s.choose_reference(1);
    s.scale = "2".into();
    s.fill();
    s.desired = Some(3);
    s.reviewed = true;
    b
}

#[test]
fn shared_full_precision_units() {
    let cases: J =
        serde_json::from_str(include_str!("../../../examples/worksheet/units.json")).unwrap();
    for case in list(&cases) {
        let input = &case["row"];
        let field = |key: &str| text(input[key].as_f64());
        let r = Row {
            role: if input["kind"] == "product" {
                Role::Product
            } else {
                Role::Reactant
            },
            form: match input["kind"].as_str().unwrap() {
                "liquid" => Form::Liquid,
                "stock" => Form::Stock,
                _ => Form::Solid,
            },
            eq: field("equiv"),
            mw: field("mw"),
            purity: field("purity"),
            density: field("density"),
            stock: field("stock"),
            isolated: field("isolated"),
            ..Default::default()
        };
        let a = r.quantities(
            Some(case["scale"].as_f64().unwrap() * positive(&r.eq).unwrap()),
            false,
        );
        for (key, val) in [
            ("mmol", a.mmol),
            ("mg", a.mg),
            ("ml", a.ml),
            ("yieldPct", a.yield_pct),
        ] {
            let expected = case["expected"][key].as_f64();
            assert_eq!(val.is_some(), expected.is_some(), "{key} {case}");
            if let Some(v) = expected {
                assert!((v - val.unwrap()).abs() < 1e-12);
            }
        }
    }
}
#[test]
fn limiting_is_independent_of_reference_and_order() {
    let mut b = example();
    let s = &mut b.steps[0];
    assert_eq!(s.calculate(&[]).limits, vec![1, 2]);
    s.rows[1].eq = "0.25".into();
    s.fill();
    assert_eq!(s.calculate(&[]).limits, vec![2]);
    assert_eq!(s.calculate(&[]).rows[2].mg, Some(240.));
    s.choose_reference(2);
    assert_eq!(s.scale, "0.5");
    assert_eq!(s.rows[0].eq, "4");
    s.rows.swap(0, 1);
    assert_eq!(s.calculate(&[]).limits, vec![2]);
    assert_eq!(s.calculate(&[]).rows[2].mg, Some(240.));
    s.rows[1].eq.clear();
    assert_eq!(s.calculate(&[]).rows[2].mg, None);
    s.rows[1].eq = "4".into();
    s.reviewed = false;
    assert!(s.calculate(&[]).limits.is_empty());
    s.reviewed = true;
    s.rows[3].role = Role::Unassigned;
    assert!(s.calculate(&[]).limits.is_empty());
}
#[test]
fn export_keeps_plan_percent_separate_from_yield() {
    let mut b = example();
    b.steps[0].rows[2].isolated = "120".into();
    b.steps[0].rows[2].purity = "100".into();
    let csv = b.csv();
    let columns:Vec<_>=csv.lines().next().unwrap().split(',').collect();
    let percent=columns.iter().position(|&n| n=="Of planned theoretical mass (%)").unwrap();
    assert_eq!(percent,40);
    assert_eq!(&columns[percent+1..],&["Identity review","Source warnings","Product denominator"]);
    let product: Vec<_> = csv.lines().nth(3).unwrap().split(',').map(|x| x.trim_matches('"')).collect();
    assert_eq!(product[13], "");
    assert_eq!(product[percent].parse::<f64>().unwrap(), 25.);
    let plan = b.steps[0].clone();
    let s = &mut b.steps[0];
    s.reconcile = true;
    for (r, amount) in s.rows.iter_mut().zip(["2","0.5"]) {
        r.unit = Unit::Mmol;
        r.measured = amount.into();
    }
    b.steps.push(plan);
    let csv = b.csv();
    let row = csv.lines().nth(3).unwrap();
    assert_eq!(row.split(',').nth(13).unwrap().trim_matches('"').parse::<f64>().unwrap(),50.);
    let planned = csv.lines().nth(7).unwrap();
    assert_eq!(planned.split(',').nth(13).unwrap().trim_matches('"'), "");
    assert_eq!(planned.split(',').nth(percent).unwrap().trim_matches('"').parse::<f64>().unwrap(),25.);
    assert_eq!(row.split(',').nth(percent).unwrap().trim_matches('"'),"");
}

#[test]
fn reconcile_stocks_masses_volume_and_zero() {
    let mut b = example();
    let s = &mut b.steps[0];
    s.reconcile = true;
    s.rows[0].measured = "0.4".into();
    s.rows[0].unit = Unit::G;
    s.rows[0].form = Form::Solid;
    s.rows[0].purity = "50".into();
    s.rows[1].measured = "500".into();
    s.rows[1].unit = Unit::Ul;
    s.rows[1].form = Form::Stock;
    s.rows[1].stock = "2".into();
    s.rows[1].purity = "10".into();
    assert_eq!(s.calculate(&[]).limits, vec![1, 2]);
    s.rows[1].form = Form::Liquid;
    s.rows[1].density = "0.8".into();
    s.rows[1].purity = "25".into();
    assert_eq!(s.calculate(&[]).rows[1].mmol, Some(0.5));
    assert_eq!(s.calculate(&[]).rows[2].mg, Some(240.));
    assert_eq!(s.calculate(&[]).rows[2].yield_pct, None);
    s.rows[2].isolated = "0".into();
    assert_eq!(s.calculate(&[]).rows[2].yield_pct, Some(0.));
    s.rows[2].isolated = "300".into();
    assert_eq!(s.calculate(&[]).rows[2].yield_pct, None);
    s.rows[2].purity = "90".into();
    assert_eq!(s.calculate(&[]).rows[2].yield_pct, Some(112.5));
    assert!(b.csv().contains("Check yield above 100%"));
    let s = &mut b.steps[0];
    for invalid in ["101", "NaN", "-1", "inf", "0", ""] {
        s.rows[1].purity = invalid.into();
        assert!(s.calculate(&[]).limits.is_empty());
    }
    s.rows[1].unit = Unit::Mmol;
    s.rows[1].measured = "0".into();
    assert_eq!(s.calculate(&[]).rows[2].mg, Some(0.));
    assert_eq!(s.calculate(&[]).rows[2].yield_pct, None);
    s.reconcile = false;
    assert_eq!(s.calculate(&[]).rows[2].mg, Some(480.));
}
#[test]
fn import_history_csv_undo_and_old_snapshots() {
    let mut sheet = Sheet::default();
    let data = fixture();
    sheet.book.append(&data, &[0], false).unwrap();
    assert!(sheet.book.append(&data, &[0], false).is_err());
    let s = &mut sheet.book.steps[0];
    let before = s.clone();
    let suggestion = &before.source.as_ref().unwrap().notes[0].candidates[0];
    assert!(s
        .rows
        .iter()
        .all(|r| r.eq.is_empty() && r.purity.is_empty() && r.form == Form::Unknown));
    s.rows[3].name = " =SUM(1,2)".into();
    assert!(suggestion.apply(&mut s.rows[1], None));
    s.record(&before);
    assert!(s.history.iter().any(|l| l.contains("eq \"\" → \"2\"")));
    let json = serde_json::to_string(&sheet).unwrap();
    let csv = sheet.book.csv();
    assert!(
        csv.contains("\"' =SUM(1,2)\"") && csv.contains("Agent") && csv.contains(&"a".repeat(64))
    );
    let mut copy = Sheet::default();
    copy.open(&json).unwrap();
    assert!(copy.book.steps[0].rows[3].eq.is_empty());
    assert_eq!(copy.book.csv(), csv);
    assert!(copy
        .open(&json.replace("\"active\":0", "\"active\":5"))
        .is_err());
    assert_eq!(copy.book.csv(), csv);
    copy.undo();
    assert!(copy.book == Book::default());
    let legacy =
        json!({"scale":2,"rows":[{"name":"old","form":2,"mw":30,"eq":0,"purity":100,"extra":1.5}]});
    let old: Sheet = serde_json::from_value(legacy).unwrap();
    assert_eq!(old.book.steps[0].rows[0].stock, "1.5");
    assert!(old.book.steps[0].rows[0].eq.is_empty() && !old.book.steps[0].reviewed);
    assert!(serde_json::from_str::<Sheet>(&json).unwrap().valid());
}
#[test]
fn carry_only_available_and_invalidate_downstream() {
    let mut b = example();
    b.append(&fixture(), &[0], true).unwrap();
    b.steps[1].reconcile = true;
    b.steps[1].rows[0].origin = b.steps[0].rows[2].origin.clone();
    b.steps[1].rows[0].mw = "160".into();
    assert!(b.available(0, 1, &b.steps[1].rows[0]).is_none());
    b.steps[0].rows[2].purity = "50".into();
    b.steps[0].rows[2].isolated = "320".into();
    let (link, n) = b.available(0, 1, &b.steps[1].rows[0]).unwrap();
    assert_eq!(n, 1.);
    b.steps[1].rows[0].link = Some(link);
    b.steps[1].rows[0].measured = n.to_string();
    assert!(b.stale(1).is_empty());
    let before = b.steps[0].clone();
    b.steps[0].scale = "5".into();
    b.steps[0].record(&before);
    assert_eq!(b.stale(1), vec![1]);
    assert_eq!(b.steps[1].calculate(&b.stale(1)).rows[0].mmol, None);
    assert!(b.steps[1].scale.is_empty());
}
#[test]
fn worksheet_clicks_and_layout() {
    for width in [450., 740., 980., 1310.] {
        let mut panel = crate::ui_test::Panel::new(width);
        let mut sheet = Sheet::default();
        let mut jobs = crate::jobs::Jobs::default();
        panel.click("Add row", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps[0].rows.len(), 2);
        panel.click("Remove", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps[0].rows.len(), 1);
        panel.click("Unknown", |ui| sheet.show(ui, &mut jobs));
        panel.click("Liquid", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps[0].rows[0].form, Form::Liquid);
        for f in [Form::Solid, Form::Liquid, Form::Stock] {
            sheet.book.steps[0].rows[0].form = f;
            panel.show(|ui| sheet.show(ui, &mut jobs));
            for (label, rect, clip) in &panel.labels {
                assert!(
                    clip.expand(1.).contains_rect(*rect),
                    "{label} clipped at {width} {rect:?} {clip:?}"
                );
            }
            assert!(
                (panel.label("Name").center().x - panel.label("Substance").center().x).abs() <= 1.
            );
        }
        jobs.scheme = fixture();
        panel.click("Cancel import", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps.len(), 1);
        jobs.scheme = fixture();
        panel.click("Append reviewed step", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps.len(), 2);
        assert_eq!(sheet.book.steps[0].rows[0].form, Form::Stock);
        assert_eq!(sheet.book.steps[1].rows.len(), 4);
        panel.click("Undo", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps.len(), 1);
    }
}

#[test]
fn matching_formats_and_independent_step_scales() {
    let mut data = fixture();
    let mut b = example();
    data["sha256"] = json!("b".repeat(64));
    data["steps"][0]["rows"].as_array_mut().unwrap().reverse();
    assert!(b.append(&data, &[0], false).is_err());
    let mut other = fixture();
    other["steps"] = json!([data["steps"][0], data["steps"][0]]);
    b.append(&other, &[0, 1], true).unwrap();
    assert_eq!(b.steps.len(), 3);
    assert_eq!(b.steps[0].scale, "2");
    assert!(b.steps[1].scale.is_empty() && b.steps[2].scale.is_empty());
    assert_eq!(b.steps[2].source.as_ref().unwrap().step, 2);
}

#[test]
fn click_through_import_review_and_switch_modes() {
    let mut panel = crate::ui_test::Panel::new(980.);
    let mut sheet = Sheet::default();
    let mut jobs = crate::jobs::Jobs::default();
    jobs.scheme = fixture();
    for name in [
        "Append reviewed step",
        "Choose reference",
        "#1 A",
        "Fill blank equivalents",
        "Choose desired product",
        "#3 P",
        "I verified the equation, roles and material identities",
    ] {
        panel.click(name, |ui| sheet.show(ui, &mut jobs));
    }
    let s = &sheet.book.steps[0];
    assert_eq!(s.reference, Some(1));
    assert_eq!(s.desired, Some(3));
    assert!(s.reviewed);
    assert_eq!(s.rows[1].eq, "0.5");
    panel.click("Reconcile", |ui| sheet.show(ui, &mut jobs));
    assert!(sheet.book.steps[0].reconcile);
    assert!(sheet.book.steps[0].calculate(&[]).limits.is_empty());
    panel.click("Plan", |ui| sheet.show(ui, &mut jobs));
    assert_eq!(sheet.book.steps[0].rows[1].eq, "0.5");
}

#[test]
fn annotation_conversion_and_malformed_values() {
    let mut r = Row {
        role: Role::Product,
        ..Default::default()
    };
    let mass = Candidate {
        value: "0.038".into(),
        unit: "g".into(),
    };
    assert!(mass.apply(&mut r, None));
    assert_eq!(r.isolated, "38");
    for invalid in ["NaN", "1e300", "-7", "0.1+0.2", ""] {
        let v = Candidate {
            value: invalid.into(),
            unit: "g".into(),
        };
        assert!(!v.apply(&mut r, None));
    }
    assert_eq!(r.isolated, "38");
    let mut b = example();
    let s = &mut b.steps[0];
    s.rows[1].eq.clear();
    s.choose_reference(2);
    assert_eq!(s.reference, Some(1));
    assert_eq!(s.scale, "2");
    assert_eq!(mass_text(60.05200000000001), "60.052");
}

#[test]
fn practice_sheet_needs_review_before_yield() {
    let mut sheet = Sheet::default();
    sheet
        .open(include_str!("../../../examples/worksheet/practice.json"))
        .unwrap();
    let s = &mut sheet.book.steps[0];
    assert!(!s.reviewed && s.calculate(&[]).limits.is_empty());
    s.reviewed = true;
    let result = s.calculate(&[]);
    assert_eq!(result.limits, vec![2]);
    assert!((result.rows[2].mg.unwrap() - 105.7272).abs() < 1e-10);
    assert_eq!(result.rows[2].yield_pct, None);
}

#[test]
fn builtin_practice_and_direct_drop_are_reversible() {
    let mut panel = crate::ui_test::Panel::new(680.);
    let mut sheet = Sheet::default();
    let mut jobs = crate::jobs::Jobs::default();
    sheet.book.steps[0].rows[0].name = "Previous row".into();
    let before = sheet.book.clone();
    panel.click("Try practice worksheet", |ui| sheet.show(ui, &mut jobs));
    let practice = sheet.book.clone();
    assert_eq!(practice.steps[0].rows.len(), 4);
    assert!(!practice.steps[0].reviewed && !crate::dialogs::pending());
    panel.click("Undo", |ui| sheet.show(ui, &mut jobs));
    assert!(sheet.book == before);
    let file = eframe::egui::DroppedFile {
        path: Some(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../examples/worksheet/practice.json"),
        ),
        ..Default::default()
    };
    sheet.drop_files(&[file.clone(), file.clone()], &mut jobs);
    assert!(sheet.book == before);
    sheet.drop_files(&[file], &mut jobs);
    assert!(sheet.book == practice && !jobs.busy());
    sheet.undo();
    assert!(sheet.book == before);
    let bad = eframe::egui::DroppedFile {
        path: Some("invalid.txt".into()),
        ..Default::default()
    };
    sheet.drop_files(&[bad], &mut jobs);
    assert!(sheet.book == before && !jobs.busy());
}

#[test]
fn continuous_worksheet_typing() {
    for width in [980., 740., 450., 1310.] {
        let mut panel = crate::ui_test::Panel::new(width);
        let mut sheet = Sheet::default();
        let mut jobs = crate::jobs::Jobs::default();
        sheet.practice(&mut jobs);
        panel.click(
            "I verified the equation, roles and material identities",
            |ui| sheet.show(ui, &mut jobs),
        );
        panel.click("Reconcile", |ui| sheet.show(ui, &mut jobs));
        if width == 980. {
            panel.click("Review all amounts", |ui| sheet.show(ui, &mut jobs));
        }
        sheet.book.steps[0].rows[1].unit = Unit::Umol;
        panel.type_in("Measured", 0, "1.5", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps[0].rows[0].measured, "1.5");
        panel.type_in("Measured", 1, "1200", |ui| sheet.show(ui, &mut jobs));
        assert_eq!(sheet.book.steps[0].rows[1].measured, "1200");
        panel.type_in("Isolated mg", 0, "85", |ui| sheet.show(ui, &mut jobs));
        let step = &sheet.book.steps[0];
        assert_eq!(step.rows[2].isolated, "85");
        assert_eq!(step.calculate(&[]).rows[2].yield_pct, None);
        assert!(panel
            .labels
            .iter()
            .any(|(line, _, _)| line.contains("Enter Assay % for yield")));
        panel.type_in("Assay %", 0, "100", |ui| sheet.show(ui, &mut jobs));
        let step = &sheet.book.steps[0];
        let result = step.calculate(&[]);
        assert_eq!(result.limits, vec![2]);
        assert!((result.rows[2].mg.unwrap() - 105.7272).abs() < 1e-10);
        assert!((result.rows[2].yield_pct.unwrap() - 80.3955841070226).abs() < 1e-10);
        assert!(panel
            .labels
            .iter()
            .any(|(line, _, _)| line.contains("80.40% yield")));
        assert!(step.rows[3].isolated.is_empty() && step.rows[3].purity.is_empty());
        assert!(step.reviewed);
    }
}

#[test]
fn same_product_different_denominators() {
    let mut book = example();
    let step = &mut book.steps[0];
    step.scale = "1".into();
    for r in &mut step.rows[..3] {
        r.ratio = "1".into();
        r.eq = "1".into();
        r.purity = "100".into();
        r.unit = Unit::Mmol;
    }
    step.rows[2].isolated = "80".into(); // 0.5 mmol at 160 mg/mmol
    step.rows[0].measured = "1".into();
    step.rows[1].measured = "0.5".into();
    assert_eq!(step.calculate(&[]).rows[2].yield_pct, Some(50.));
    step.reconcile = true;
    assert_eq!(step.calculate(&[]).rows[2].yield_pct, Some(100.));
}
