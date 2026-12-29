use super::*;
use crate::ui_test::Panel;

fn part(n: usize) -> String {
    EXAMPLE.lines().take(n + 1).collect::<Vec<_>>().join("\n")
}

#[test]
fn paired_ratios_not_pooled_means() {
    let r = input::parse(EXAMPLE).unwrap();
    assert_eq!((r.rows, r.runs.len(), r.excluded), (11, 3, 1));
    assert_eq!(r.issues[0].line, 12);
    let (a, b, reasons) = r.pair().unwrap();
    assert!(reasons.is_empty());
    let pairs = &a.observations;
    assert_eq!(
        pairs.iter().map(|p| p.ratio()).collect::<Vec<_>>(),
        [1., 2., 3.]
    );
    assert_eq!(
        pairs
            .iter()
            .map(|p| (p.ab.line, p.ba.line))
            .collect::<Vec<_>>(),
        [(3, 6), (7, 4), (5, 2)]
    );
    assert_eq!(
        (
            a.spread.min,
            a.spread.max,
            a.spread.mean,
            a.spread.sample_sd
        ),
        (1., 3., 2., Some(1.))
    );
    assert_ne!(a.spread.mean, 29. / 11.);
    assert_eq!(b.spread.sample_sd, None);
    assert_eq!(b.observations[0].band(), "≥ 2.5");
    assert_eq!(r.report()["comparison"]["differenceMeanER_BMinusA"], 0.5);
    assert!(r.report()["runs"][1]["withinExperiment"]["sample_sd"].is_null());
    assert_eq!(r.report()["runs"][0]["pairs"][0]["ab"], "1");
    assert_eq!(r.report()["trainingAdmissions"], 0);
    let reordered = format!(
        "{}\n{}",
        EXAMPLE.lines().next().unwrap(),
        EXAMPLE
            .lines()
            .skip(1)
            .collect::<Vec<_>>()
            .into_iter()
            .rev()
            .collect::<Vec<_>>()
            .join("\n")
    );
    let other = input::parse(&reordered).unwrap();
    assert_eq!(other.runs[2].spread.mean, 2.);
    assert_eq!(other.runs[2].spread.sample_sd, Some(1.));
}

#[test]
fn fixed_point_decisions_and_small_variance() {
    let text = part(8).replace("50,nm/s", "49.999999,nm/s");
    let r = input::parse(&text).unwrap();
    assert_eq!(r.runs[1].observations[0].band(), "< 2.5");
    let text = part(8)
        .replace("50,nm/s", "0.000001,nm/s")
        .replace("1000,nM", "1,µM");
    assert_eq!(
        input::parse(&text).unwrap().report()["runs"][1]["pairs"][0]["ba"],
        "0.0000001"
    );
    let arm = |value| Arm { line: 1, value };
    let m = 9_999_999_999_999_990;
    let a = Observation {
        label: "X".into(),
        ab: arm(m),
        ba: arm(m - 10),
    };
    let b = Observation {
        label: "Y".into(),
        ab: arm(m - 10),
        ba: arm(m - 20),
    };
    assert_eq!(a.ratio(), b.ratio());
    let sd = Spread::from_pairs(&[a, b]).sample_sd.unwrap();
    assert!(sd > 0. && sd < 1e-29);
}

#[test]
fn unknowns_and_invalid_rows_poison_the_entire_experiment() {
    for (from, to) in [
        ("R3,BA", "R4,BA"),
        ("R3,BA", "R3,X"),
        ("Lab1", "Lab9"),
        ("Lab1", "Unknown"),
        ("Mock1", "=INJECT"),
        ("Free", "NA"),
        ("human-Pgp", "mouse-Pgp"),
        ("MDCK", ""),
        ("Method1", "unknown"),
        ("7.4", "7.2"),
        ("7.4", "14.1"),
        ("raw", "log"),
        ("pass", "fail"),
        ("1,uM", "0,uM"),
        ("1,uM", "2,uM"),
        ("1,uM", "1,mM"),
        ("R3", ""),
        ("24,", "<24,"),
        ("24,", "24.0000001,"),
        ("24,", "0,"),
        ("24,", "NaN,"),
        ("24,", "1e3,"),
        ("10^-6 cm/s", "cm/s"),
    ] {
        let r = input::parse(&part(8).replacen(from, to, 1)).unwrap();
        assert_eq!((r.runs.len(), r.excluded), (1, 1), "{to}");
        assert_eq!(r.runs[0].label, "RunB");
        assert!(r.report()["comparison"].is_null());
        assert!(!r.issues.is_empty());
    }
}

#[test]
fn comparison_blocks_shared_or_mismatched_conditions() {
    for (field, other, reason) in [
        (0, "Lab1", "origin"),
        (2, "Mock2", "material"),
        (3, "Salt", "form"),
        (4, "human-BCRP", "transporter"),
        (5, "CHO", "cell"),
        (6, "Alt", "protocol"),
        (7, "6.4", "pH"),
        (8, "6.4", "pH"),
        (11, "1001", "concentration"),
    ] {
        let csv = part(8)
            .lines()
            .map(|line| {
                let mut row: Vec<_> = line.split(',').collect();
                if row[1] == "RunB" {
                    row[field] = other;
                }
                row.join(",")
            })
            .collect::<Vec<_>>()
            .join("\n");
        let r = input::parse(&csv).unwrap();
        assert_eq!(r.runs.len(), 2);
        let report = r.report();
        let decision = &report["comparison"];
        assert_eq!(decision["matchedAsDeclared"], false);
        assert!(decision["reasons"][0].as_str().unwrap().contains(reason));
        assert!(decision["differenceMeanER_BMinusA"].is_null());
    }
    let mut r = input::parse(EXAMPLE).unwrap();
    r.selected = [0, 0];
    assert_eq!(r.pair().unwrap().2[0], "Same experiment selected");
    assert!(r.report()["comparison"]["differenceMeanER_BMinusA"].is_null());
}

#[test]
fn renamed_experiment_with_identical_values_requires_source_check() {
    let csv = part(8);
    let copied = csv
        .lines()
        .skip(1)
        .take(6)
        .map(|line| {
            line.replace("RunA", "RunZ")
                .replace("Lab1", "Lab9")
                .replace("10,nm/s", "1,10^-6 cm/s")
                .replace("R1", "R7")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let mut review = input::parse(&format!("{csv}\n{copied}")).unwrap();
    review.selected = [0, 2];
    let comparison = &review.report()["comparison"];
    assert_eq!(comparison["matchedAsDeclared"], false);
    assert!(comparison["differenceMeanER_BMinusA"].is_null());
    assert!(comparison["reasons"][0]
        .as_str()
        .unwrap()
        .contains("Identical"));
}

#[test]
fn csv_shape_and_encoding_are_bounded() {
    let quoted = format!(
        "\u{feff}{}",
        EXAMPLE.replace("RunA", "\"RunA\"").replace('\n', "\r\n")
    );
    let mut encoded = input::parse(&quoted).unwrap().report();
    let mut original = input::parse(EXAMPLE).unwrap().report();
    assert_ne!(encoded["sourceBytes"], original["sourceBytes"]);
    for key in ["sourceBytes", "sourceSHA256"] {
        encoded.as_object_mut().unwrap().remove(key);
        original.as_object_mut().unwrap().remove(key);
    }
    assert_eq!(encoded, original);
    for bad in [
        String::new(),
        part(0),
        EXAMPLE.replace("RunA", ""),
        EXAMPLE.replace("RunA", "=2+3"),
        EXAMPLE.replace("RunA", "\"Run,A\""),
        EXAMPLE.replace("RunA", "\"RunA"),
        EXAMPLE.replace("RunA", "RunA "),
        EXAMPLE.replace("form,target", "target,form"),
        EXAMPLE.replace("RunA", "RunA\0"),
        format!("{EXAMPLE}\n"),
        "a".repeat(LIMIT + 1),
    ] {
        assert!(input::parse(&bad).is_err());
    }
    let row = EXAMPLE.lines().nth(1).unwrap();
    let full = format!("{}\n{}", part(0), format!("{row}\n").repeat(512));
    assert_eq!(input::parse(&full).unwrap().excluded, 1);
    assert_eq!(input::parse(&format!("{full}{row}")).unwrap_err().line, 514);
}

#[test]
fn replacement_and_standalone_export_are_isolated() {
    let mut e = Evidence::default();
    e.open_assays(true);
    e.import_assay(Ok(EXAMPLE.into()));
    assert_eq!(e.packet()["assayComparison"]["activeView"], "Worksheet");
    let packet = e.packet();
    e.open_assays(false);
    assert_eq!(e.packet()["assayComparison"]["activeView"], "Practice pair");
    e.open_assays(true);
    let sheet = &mut e.assays.worksheet;
    let bytes =
        |s: &Sheet| provenance::export(&s.state.as_ref().unwrap().as_ref().unwrap().report());
    let old = bytes(sheet);
    assert_eq!(old, bytes(sheet));
    let serialized = String::from_utf8(old.clone()).unwrap();
    for label in ["Lab1", "RunA", "Mock1", "Free", "MDCK", "Method1", "R3"] {
        assert!(!serialized.contains(label), "{label}");
    }
    assert!(!packet.to_string().contains("oxiranyl-directional-assays"));
    let dup = format!("{}\n{}", part(8), EXAMPLE.lines().nth(2).unwrap());
    sheet.import(Ok(dup));
    let r = sheet.state.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(r.issues[0].line, 10);
    assert_eq!(r.excluded_lines, vec![vec![2, 3, 4, 5, 6, 7, 10]]);
    assert_eq!(r.runs.len(), 1);
    assert_eq!(r.runs[0].label, "RunB");
    assert!(r.pair().is_none());
    assert_ne!(bytes(sheet), old);
    for bad in [Err("never echo this".into()), Ok("never echo this".into())] {
        sheet.import(bad);
        let err = sheet.state.as_ref().unwrap().as_ref().unwrap_err();
        assert!(!err.reason.contains("never echo this"));
        sheet.import(Ok(EXAMPLE.into()));
        assert_eq!(bytes(sheet), old);
    }
}

#[test]
fn bounded_local_reader_rejects_bad_files() {
    use std::fs;
    let root = std::env::temp_dir().join(format!("oxiranyl-assay-test-{}", std::process::id()));
    fs::create_dir(&root).unwrap();
    let file = root.join("input.CSV");
    for data in [vec![0xff], vec![b'x'; LIMIT + 1]] {
        fs::write(&file, data).unwrap();
        assert!(read_assay(&file).is_err());
    }
    fs::write(&file, EXAMPLE).unwrap();
    assert_eq!(read_assay(&file).unwrap(), EXAMPLE);
    #[cfg(unix)]
    {
        let link = root.join("link.csv");
        std::os::unix::fs::symlink(&file, &link).unwrap();
        assert!(read_assay(&link).is_err());
        fs::remove_file(link).unwrap();
    }
    fs::remove_file(file).unwrap();
    fs::remove_dir(root).unwrap();
}

#[test]
fn worksheet_controls_and_reflow() {
    for w in [340., 619., 620., 900.] {
        for dark in [false, true] {
            for scale in [1., 2.] {
                let mut p = Panel::new(w);
                p.scale(scale);
                let mut c = Comparison::default();
                let mut draw = |ui: &mut Ui| {
                    ui.ctx().style_mut(|s| s.animation_time = 0.);
                    ui.visuals_mut().dark_mode = dark;
                    c.show(ui);
                };
                p.section("Practice pair", "Worksheet", &mut draw);
                p.click("Load example", &mut draw);
                p.show(&mut draw);
                p.label("Conditions match as declared");
                p.label("SD unavailable · one pair");
                p.label("Mean ER · B − A   0.5");
                for (s, r, clip) in &p.labels {
                    assert!(
                        r.left() >= clip.left() - 1.
                            && r.right() <= clip.right() + 1.
                            && r.right() <= w + 1.,
                        "{w} {s} {r:?} {clip:?}"
                    );
                }
                p.click("RunB", &mut draw);
                p.show(&mut draw);
                p.key(egui::Key::ArrowDown, &mut draw);
                p.key(egui::Key::Enter, &mut draw);
                p.show(&mut draw);
                p.label("Different final concentration");
                p.label("Comparison withheld");
                p.click("Clear", &mut draw);
                p.show(&mut draw);
                p.label("Try a paired experiment");
                assert!(!p.labels.iter().any(|(s, _, _)| s == "Export worksheet…"));
            }
        }
    }
}

#[test]
fn difference_preserves_sign_below_rounded_mean_resolution() {
    let fixture = |a: &str, b: &str, c: &str, d: &str| {
        let mut s = part(0);
        for (run, ab, ba) in [("A", a, b), ("B", c, d)] {
            for (dir, v) in [("AB", ab), ("BA", ba)] {
                s+=&format!("\nOrigin{run},Run{run},M,F,human-BCRP,MDCK,P,7,7,raw,pass,5,nM,R1,{dir},{v},nm/s");
            }
        }
        input::parse(&s).unwrap()
    };
    let mut r = fixture("1000", "999.999999", "999.999999", "999.999998");
    assert_eq!(r.runs[0].spread.mean, r.runs[1].spread.mean);
    let delta = |r: &Review| {
        r.report()["comparison"]["differenceMeanER_BMinusA"]
            .as_f64()
            .unwrap()
    };
    let expected = -1. / (1_000_000_000. * 999_999_999.);
    assert!((delta(&r) - expected).abs() < 1e-32);
    r.selected.swap(0, 1);
    assert_eq!(delta(&r), -expected);
    assert_eq!(delta(&fixture("1", "1.5", "2", "3")), 0.);
}

#[test]
fn excluded_lines_are_keyboard_accessible_and_reset_on_import() {
    for width in [340., 619., 620.] {
        for dark in [false, true] {
            for scale in [1., 2.] {
                let mut panel = Panel::new(width);
                panel.scale(scale);
                let mut sheet = Sheet::default();
                sheet.import(Ok(format!(
                    "{}\n{}",
                    part(8),
                    EXAMPLE.lines().nth(2).unwrap()
                )));
                let focus = std::cell::Cell::new(false);
                {
                    let mut draw = |ui: &mut Ui| {
                        ui.visuals_mut().dark_mode = dark;
                        sheet.show(ui);
                        let key = egui::Id::new(("affected", 2usize));
                        let target = ui.data(|d| d.get_temp::<egui::Id>(key)).unwrap();
                        focus.set(ui.memory(|m| m.has_focus(target)));
                    };
                    panel.show(&mut draw);
                    panel.label("Excluded rows · 7");
                    panel.label("Comparison withheld");
                    assert!(panel
                        .labels
                        .iter()
                        .any(|(s, _, _)| s.starts_with("Line 10 · Duplicate")));
                    for _ in 0..14 {
                        panel.key(egui::Key::Tab, &mut draw);
                        if focus.get() {
                            break;
                        }
                    }
                    assert!(focus.get());
                    panel.key(egui::Key::Enter, &mut draw);
                    panel.show(&mut draw);
                    panel.label("Affected lines · 2–7, 10");
                    for (s, r, clip) in &panel.labels {
                        assert!(
                            r.left() >= clip.left() - 1.
                                && r.right() <= clip.right() + 1.
                                && r.right() <= width + 1.,
                            "{width} {s} {r:?} {clip:?}"
                        );
                    }
                }
                sheet.import(Ok(part(8)));
                panel.show(|ui| sheet.show(ui));
                panel.label("Conditions match as declared");
                assert!(sheet.expanded.is_empty());
                assert!(!panel
                    .labels
                    .iter()
                    .any(|(s, _, _)| s.starts_with("Affected lines")));
            }
        }
    }
}
#[cfg(target_os = "macos")]
#[test]
fn source_and_result_checks_are_separate() {
    assert_eq!(
        crate::document::source_hash("abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    let mut r = input::parse(EXAMPLE).unwrap();
    let original = String::from_utf8(provenance::export(&r.report())).unwrap();
    assert!(r
        .check(&original)
        .starts_with("CSV and current results match"));
    assert!(!original.contains("Lab1"));
    for s in [
        EXAMPLE.replace("Method1", "Method2"),
        format!("\u{feff}{EXAMPLE}"),
        EXAMPLE.replace('\n', "\r\n"),
    ] {
        let alt = input::parse(&s).unwrap();
        assert_eq!(alt.report()["runs"], r.report()["runs"]);
        assert!(alt.check(&original).starts_with("Source differs"));
    }
    let mut unbound: J = serde_json::from_str(&original).unwrap();
    unbound["exportedBy"] = json!({});
    assert!(r
        .check(&serde_json::to_string_pretty(&unbound).unwrap())
        .contains("exporter metadata"));
    let mut forged = r.report();
    forged["runs"][0]["pairs"][0]["ab"] = json!("0");
    assert!(r
        .check(&String::from_utf8(provenance::export(&forged)).unwrap())
        .starts_with("CSV matches ·"));
    assert!(r.check("{}").starts_with("Unverified"));
    assert!(r
        .check(&original.replace("assays/2", "assays/1"))
        .starts_with("Unverified"));
    assert!(r
        .check(&original.replacen('{', "{\"inputRows\":0,", 1))
        .starts_with("Unverified"));
    r.selected = [1, 0];
    assert!(r.check(&original).starts_with("CSV matches ·"));
    let mut sheet = Sheet::default();
    sheet.import(Ok(EXAMPLE.into()));
    sheet.check_report(Ok(original));
    assert!(!sheet.notice.is_empty());
    sheet.import(Ok("bad".into()));
    assert!(sheet.notice.is_empty());
}
