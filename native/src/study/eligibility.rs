//! Early, read-only subset of dynamics/dock_prepare.py. Never grants permission.
use super::*;

fn blockers(m: &J, review: Option<&J>) -> Vec<&'static str> {
    let mut issues = Vec::new();
    let rows = list(&m["rows"]);
    let names = list(&m["labels"]);
    let chain = rows.first().and_then(|r| r[0].as_str()).unwrap_or("");
    if chain.len() != 1
        || !chain.as_bytes()[0].is_ascii_alphanumeric()
        || rows.iter().any(|r| r[0] != chain)
    {
        issues.push("One continuous chain with a single letter or digit ID required");
    }
    if !(3..=500).contains(&rows.len())
        || !m["heavyAtoms"]
            .as_u64()
            .is_some_and(|n| (1..=4200).contains(&n))
    {
        issues.push("Requires 3–500 residues and at most 4,200 heavy atoms");
    }
    if rows.iter().enumerate().any(|(i, row)| {
        row[1].as_u64().is_none_or(|n| {
            !(1..=9999).contains(&n) || (i > 0 && rows[i - 1][1].as_u64() != Some(n - 1))
        })
    }) {
        issues.push("Nonconsecutive residue numbering or missing sequence");
    }
    let aa = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL";
    if names.len() != rows.len()
        || names.iter().any(|group| {
            !aa.split_whitespace().any(|a| group[0] == a)
                || ["N", "CA", "C", "O"]
                    .iter()
                    .enumerate()
                    .any(|(i, a)| group[i + 1] != *a)
        })
    {
        issues.push("Check standard residues and complete backbone labels");
    }
    if m["partialOccupancy"]
        .as_array()
        .is_none_or(|v| !v.is_empty())
    {
        issues.push("Partial occupancy or incomplete occupancy record");
    }
    if m["excluded"]
        .as_object()
        .is_none_or(|v| v.keys().any(|k| !matches!(k.as_str(), "HOH" | "WAT")))
    {
        issues.push("Excluded components beyond water or missing component inventory");
    }
    if let Some(r) = review {
        if r["inventory"]["omitted"]
            .as_array()
            .is_none_or(|v| !v.is_empty())
            || r["inventory"]["matched"] != m["heavyAtoms"]
        {
            issues.push("Full receptor atom coverage required");
        }
        if !r["heavyAtoms"]
            .as_u64()
            .is_some_and(|n| (2..=80).contains(&n))
        {
            issues.push("Ligand requires 2–80 mapped heavy atoms");
        }
    }
    issues
}
pub(super) fn show(ui: &mut Ui, m: &J, r: Option<&J>) {
    let issues = blockers(m, r);
    if let Some(first) = issues.first() {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            "Solvent MD · Preparation blocked",
        );
        ui.label(*first);
        if issues.len() > 1 {
            ui.collapsing(format!("{} more checks", issues.len() - 1), |ui| {
                for reason in issues.iter().skip(1) {
                    ui.label(*reason);
                }
            });
        }
        small(
            ui,
            "Docking is separate. Preserve essential chains and cofactors.",
        );
    } else {
        small(ui,"Solvent MD · Preliminary screen only. Mapping, chemistry and parameters require separate review.");
    }
}
#[test]
fn screen_uses_the_full_model_instead_of_the_preview() {
    let mut m = json!({"rows":[["A",1],["A",2],["A",3]],"heavyAtoms":15,
        "labels":vec![json!(["ALA","N","CA","C","O","CB"]);3],"partialOccupancy":[],
        "excluded":{"HOH":3}});
    let r = json!({"inventory":{"matched":15,"omitted":[]},"heavyAtoms":5});
    assert!(blockers(&m, Some(&r)).is_empty());
    m["rows"][2] = json!(["B", 3]);
    assert_eq!(blockers(&m, None).len(), 1);
    m["rows"][2] = json!(["A", 4]);
    m["excluded"]["ZN"] = 1.into();
    assert_eq!(blockers(&m, None).len(), 2);
    m["partialOccupancy"] = json!([["A", 1]]);
    assert_eq!(blockers(&m, None).len(), 3);
}
