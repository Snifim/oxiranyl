use super::*;
use crate::ui_test::Panel;

#[test]
fn source_equality_conventions_all_relations() {
    use Side::*;
    // For each reported bound, classify only a wholly determined interval.
    let unknown = Indeterminate;
    for (m, cutoff, equal) in [
        (Pgp, 2500000, [Upper, Lower, unknown, Upper, Upper]),
        (Bcrp, 2500000, [Upper, Lower, unknown, Upper, Upper]),
        (Brain, 10000000, [Tie, Lower, unknown, unknown, Upper]),
    ] {
        for (n, expected) in [
            (cutoff - 1, [Lower, Lower, Lower, unknown, unknown]),
            (cutoff, equal),
            (cutoff + 1, [Upper, unknown, unknown, Upper, Upper]),
        ] {
            for ((rel, _), result) in RELATIONS.into_iter().zip(expected) {
                assert_eq!(classify(m, rel, n), Some(result), "{m:?} {rel:?} {n}");
            }
        }
    }
    let mut p = Pair::example(2);
    let a = p.assess();
    assert!(a.comparable && a.difference_b_minus_a.is_none() && a.same_side.is_none());
    p.rows[1].relation = Less;
    let a = p.assess();
    assert_eq!(a.same_side, Some(true));
    assert_eq!(a.difference_b_minus_a, None);
    let a = Pair::example(3).assess();
    assert_eq!(a.same_side, None);
    assert_eq!(a.difference_b_minus_a.as_deref(), Some("1"));
}

#[test]
fn method_and_provenance_rules_fail_closed() {
    for (a, _) in METHODS_LIST {
        for (b, _) in METHODS_LIST {
            let mut p = Pair::default();
            p.rows[0].method = a;
            p.rows[1].method = b;
            let r = p.assess();
            let valid = a == b && matches!(a, Pgp | Bcrp | Brain);
            assert_eq!(r.comparable, valid);
            assert_eq!(r.difference_b_minus_a.is_some(), valid);
            assert_eq!(r.same_side.is_some(), valid);
        }
    }
    for i in [1, 4, 5, 6] {
        assert!(!Pair::example(i).assess().comparable);
    }
    for protocol in 0..PROTOCOL.len() {
        for form in 0..FORM.len() {
            for origin in 0..ORIGIN.len() {
                let p = Pair {
                    protocol,
                    form,
                    origin,
                    ..Pair::default()
                };
                let r = p.assess();
                assert_eq!(
                    r.issues.len(),
                    [protocol, form, origin].iter().filter(|&&n| n != 0).count()
                );
                assert_eq!(r.comparable, protocol + form + origin == 0);
            }
        }
    }
    let mut p = Pair::example(2);
    p.rows[1].change_method(Brain);
    assert_eq!(p.rows[1].relation, Exact);
    assert!(p.rows[1].value.is_empty() && p.rows[1].concentration.is_empty());
    assert_eq!(p.assess().issues.len(), 3);
}

#[test]
fn invalid_inputs_never_leak_or_keep_previous_verdict() {
    let mut c = Comparison::default();
    assert_eq!(c.pair.assess().same_side, Some(false));
    for bad in [
        "",
        " ",
        ".",
        "1.",
        "1.0.0",
        "0",
        "-3",
        "+2",
        "NaN",
        "Inf",
        "2,5",
        "2e0",
        "3.0000001",
        "1000000000",
        "unrestricted-note",
    ] {
        assert_eq!(number(bad), None);
        c.pair.rows[0].value = bad.into();
        c.pair.rows[1].concentration = bad.into();
        let p = c.packet();
        let r = &p["inventedPair"]["assessment"];
        assert_eq!(r["issues"].as_array().unwrap().len(), 2);
        assert_eq!(r["comparable"], false);
        assert!(r["sameSide"].is_null() && r["differenceBMinusA"].is_null());
        assert!(r["a"]["value"].is_null() && r["b"]["concentrationUm"].is_null());
        assert!(!p.to_string().contains("unrestricted-note"));
    }
    let mut p = Pair::default();
    p.rows[0].value = "999999999.999999".into();
    p.rows[1].value = "0.000001".into();
    p.rows[1].concentration = " 010.00 ".into();
    assert_eq!(
        p.assess().difference_b_minus_a.as_deref(),
        Some("-999999999.999998")
    );
}

#[test]
fn practice_pair_survives_navigation_and_export() {
    let mut e = Evidence {
        page: 11,
        ..Default::default()
    };
    let mut status = String::new();
    let mut p = Panel::new(800.);
    e.assays.pair.rows[1].value.clear();
    {
        let mut draw = |ui: &mut Ui| {
            ui.ctx().style_mut(|s| s.animation_time = 0.);
            e.show(ui, &mut status);
        };
        p.show(&mut draw);
        p.label("Comparison withheld");
        p.type_in("ratio", 1, "2.45", &mut draw);
        p.key(egui::Key::Tab, &mut draw);
        p.show(&mut draw);
        p.label("Same side of cutoff");
        p.click("Swap A and B", &mut draw);
        p.show(&mut draw);
        p.label("B − A   -0.05  ·  ratio");
        p.section("Practice pair", "Public evidence", &mut draw);
        p.section("P-gp", "Retests", &mut draw);
        p.section("As printed", "Also omit single replicate", &mut draw);
        p.show(&mut draw);
        p.label("21 literature links · 15 distinct retests");
    }
    let packet = e.packet();
    let comparison = &packet["assayComparison"];
    assert_eq!(
        comparison["publicEvidence"]["retestFilter"],
        "alsoRemovingSingleReplicate"
    );
    assert_eq!(
        comparison["inventedPair"]["assessment"]["differenceBMinusA"],
        "-0.05"
    );
    assert_eq!(packet["primary"], "0.24");
    assert_eq!(packet["selection"]["page"], "Compare assays");
    assert_eq!(packet["independentValidation"], false);
    let mut draw = |ui: &mut Ui| e.show(ui, &mut status);
    p.section("Public evidence", "Practice pair", &mut draw);
    p.click("Restore example", &mut draw);
    p.show(&mut draw);
    p.label("Opposite sides of cutoff");
    assert_eq!(e.assays.packet()["inventedPair"]["edited"], false);
}

#[test]
fn compact_and_wide_layouts_keep_all_results_visible() {
    for w in [340., 619., 620., 900.] {
        for scale in [1., 2.] {
            for dark in [false, true] {
                let mut p = Panel::new(w);
                p.scale(scale);
                let mut c = Comparison::default();
                let mut verify = |c: &mut Comparison| {
                    p.show(|ui| {
                        ui.visuals_mut().dark_mode = dark;
                        ui.ctx().style_mut(|s| s.animation_time = 0.);
                        c.show(ui);
                    });
                    for (s, r, clip) in &p.labels {
                        assert!(
                            r.left() >= clip.left() - 1.
                                && r.right() <= clip.right() + 1.
                                && r.right() <= w + 1.
                                && r.left() >= -1.,
                            "{s} at {w} {scale} {r:?} {clip:?}"
                        );
                    }
                };
                for i in 0..EXAMPLES.len() {
                    c.example = i;
                    c.pair = Pair::example(i);
                    verify(&mut c);
                }
                c.view = 1;
                for i in 0..4 {
                    c.evidence.topic = i;
                    verify(&mut c);
                }
            }
        }
    }
}

#[test]
fn retest_filters_keep_fixed_source_counts_separate() {
    let mut c = Comparison {
        view: 1,
        ..Default::default()
    };
    c.evidence.topic = 2;
    for (filter, (links, retests, below)) in [(29, 18, 12), (22, 16, 12), (21, 15, 11)]
        .into_iter()
        .enumerate()
    {
        c.evidence.filter = filter;
        let packet = c.packet();
        let summary = packet["publicEvidence"]["summary"].to_string();
        for expected in [
            format!("{links} literature links · {retests} distinct retests"),
            format!("{below} of {retests} retests below"),
            "5 of 59 selected rows".into(),
            "9 of 9 historical no-inhibitor quotients".into(),
            "7 of 9 have S6 retest links".into(),
        ] {
            assert!(summary.contains(&expected), "{summary}");
        }
    }
    c.evidence.topic = 0;
    let p = c.packet();
    assert!(p["publicEvidence"]["retestFilter"].is_null());
    assert!(p["publicEvidence"]["summary"]
        .to_string()
        .contains("1 of 8 eligible structures"));
}

#[test]
fn edited_origin_and_restore_are_consistent_with_packet() {
    for width in [340., 620.] {
        for dark in [false, true] {
            let mut c = Comparison {
                example: 6,
                pair: Pair::example(6),
                ..Default::default()
            };
            let mut p = Panel::new(width);
            {
                let focused = std::cell::Cell::new(false);
                let mut draw = |ui: &mut Ui| {
                    ui.visuals_mut().dark_mode = dark;
                    ui.ctx().style_mut(|s| s.animation_time = 0.);
                    c.show(ui);
                    let key = egui::Id::new(("assay_control", "origin"));
                    let target = ui.data(|d| d.get_temp::<egui::Id>(key));
                    focused.set(target.is_some_and(|id| ui.memory(|m| m.has_focus(id))));
                };
                p.show(&mut draw);
                p.label("Comparison withheld");
                for _ in 0..24 {
                    p.key(egui::Key::Tab, &mut draw);
                    if focused.get() { break; }
                }
                assert!(focused.get(), "Origin must be reachable in both layouts");
                p.key(egui::Key::Enter, &mut draw);
                p.show(&mut draw);
                p.label("Distinct experiments");
                p.key(egui::Key::ArrowUp, &mut draw);
                p.key(egui::Key::Enter, &mut draw);
                p.show(&mut draw);
                p.label("Edited practice pair");
                p.label("Same tested form · Matched conditions · Distinct experiments");
                p.label("B − A   0  ·  ratio");
            }
            assert_eq!(c.packet()["inventedPair"]["edited"], true);
            let mut draw = |ui: &mut Ui| c.show(ui);
            p.click("Restore example", &mut draw);
            p.show(&mut draw);
            p.label("Original practice pair");
            p.label("Comparison withheld");
            let packet = c.packet();
            let pair = &packet["inventedPair"];
            assert_eq!(pair["edited"], false);
            assert!(
                pair["assessment"]["sameSide"].is_null()
                    && pair["assessment"]["differenceBMinusA"].is_null()
            );
        }
    }
}
