//! Geometry screens annotate the complete, unfiltered pair records.
use super::*;

pub(super) const LABELS: [&str; 8] = [
    "H-bond candidate",
    "Hydrophobic",
    "Electrostatic",
    "Parallel rings",
    "Clash risk",
    "Proximity",
    "Mixed C···N/O",
    "Cation–π",
];

#[derive(Clone, Default, serde::Serialize)]
pub(super) struct Screen {
    pub overlap: Option<f32>,
    pub offset: Option<f32>,
    pub label: &'static str,
}

pub(super) fn nonpolar_carbons(m: &Molecule, evidence: &Evidence) -> Vec<bool> {
    // Do not call every carbon hydrophobic. Require a known carbon neighbor,
    // no bonded heteroatom, and no reported formal charge.
    let carbon = |i: usize| m.symbols.get(i).is_some_and(|s| mesh::symbol(s) == "C");
    let mut neighbor = vec![false; m.xyz.len()];
    let mut polar = vec![false; m.xyz.len()];
    for &[a, b] in &m.bonds {
        if a >= neighbor.len() || b >= neighbor.len() {
            continue;
        }
        for (i, j) in [(a, b), (b, a)] {
            if carbon(j) {
                neighbor[i] = true;
            } else if m.symbols.get(j).is_none_or(|s| mesh::symbol(s) != "H") {
                polar[i] = true;
            }
        }
    }
    (0..neighbor.len())
        .map(|i| {
            carbon(i)
                && neighbor[i]
                && !polar[i]
                && evidence.roles["charges"][i].as_i64().unwrap_or(0) == 0
        })
        .collect()
}

pub(super) fn atom(
    kind: &str,
    res: &str,
    name: &str,
    sym: &str,
    distance: f32,
    nonpolar: bool,
    h: Option<&geometry::Geometry>,
) -> Screen {
    if kind == EXTRA {
        return Screen {
            label: "Deposited site",
            ..Default::default()
        };
    }
    let element = name.get(..1).unwrap_or("");
    let ligand = mesh::symbol(sym);
    let overlap = crate::sterics::radius(element)
        .zip(crate::sterics::radius(ligand))
        .map(|(r, s)| r + s - distance);
    let polar = matches!(element, "N" | "O") && matches!(ligand, "N" | "O");
    let hydrophobic = matches!(
        res,
        "ALA" | "VAL" | "ILE" | "LEU" | "PHE" | "PRO" | "TRP" | "TYR" | "MET"
    ) && element == "C"
        && !matches!(name, "C" | "CA")
        && !matches!(
            (res, name),
            ("MET", "CG" | "CE") | ("PRO", "CD") | ("TYR", "CZ") | ("TRP", "CD1" | "CE2")
        )
        && nonpolar;
    let label = if h.is_some_and(|g| g.passes) {
        LABELS[0]
    } else if kind == ION {
        LABELS[2]
    } else if overlap.is_some_and(|v| v > 0.4 + 1e-6) && (!polar || distance < 2.) {
        LABELS[4]
    } else if kind==LABELS[6] {
        LABELS[6]
    } else if hydrophobic && distance <= 4. {
        LABELS[1]
    } else {
        LABELS[5]
    };
    Screen {
        overlap,
        offset: None,
        label,
    }
}

pub(super) fn rings(delta: Vec3, n: Vec3, n2: Vec3, angle: f32) -> Screen {
    let lateral = |axis: Vec3| (delta - axis * delta.dot(axis)).length();
    let offset = lateral(n).max(lateral(n2));
    let separation = delta.dot(n).abs().min(delta.dot(n2).abs());
    let parallel = angle <= 30. && offset <= 2. && separation >= 3. && delta.length() <= 5.5;
    Screen {
        offset: Some(offset),
        overlap: None,
        label: if parallel {
            LABELS[3]
        } else {
            "Ring proximity"
        },
    }
}

pub(super) fn filter(rows: &[Row], mode: usize) -> Option<Vec<Row>> {
    if mode < 6 && mode != 4 {
        return None;
    }
    let keep = |p: &Pair| {
        if mode == 4 {
            p.hydrogen_bond.is_some()
        } else {
            Some(&p.screen.label) == LABELS.get(mode - 6)
                || (mode == 11 && p.screen.label == "Ring proximity")
        }
    };
    Some(
        rows.iter()
            .filter_map(|row| {
                // A polar geometry match does not cancel a formal charge pair.
                if (mode == 8 && row.kind == ION) || (mode == 12 && row.kind==LABELS[6]) {
                    return Some(row.clone());
                }
                let mut view = Row {
                    residue: row.residue.clone(),
                    kind: row.kind,
                    a: row.a.iter().filter(|p| keep(p)).cloned().collect(),
                    b: row.b.iter().filter(|p| keep(p)).cloned().collect(),
                    ..Default::default()
                };
                if view.a.is_empty() && view.b.is_empty() {
                    return None;
                }
                // Filtering can hide evidence. Never reinterpret a hidden pair as a loss.
                view.change = row.change;
                Some(view)
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn screen_is_conservative_and_direction_independent() {
        let c = |d, n| atom("Carbon contact", "LEU", "CD1", "A", d, n, None);
        assert_eq!(c(3.8, true).label, "Hydrophobic");
        assert_eq!(c(3.8, false).label, "Proximity");
        assert_eq!(c(2.99, true).label, "Clash risk");
        assert_eq!(c(3., true).label, "Hydrophobic");
        assert_eq!(c(3.01, true).label, "Hydrophobic");
        assert_eq!(
            atom(POLAR, "ASP", "OD1", "N", 2.6, false, None).label,
            "Proximity"
        );
        assert_eq!(
            atom(ION, "ASP", "OD1", "N", 3.1, false, None).label,
            "Electrostatic"
        );
        assert!(atom(EXTRA, "ZN", "ZN", "O", 1.8, false, None)
            .overlap
            .is_none());
        let r = |delta, angle| rings(delta, Vec3::Z, -Vec3::Z, angle).label;
        assert_eq!(r(3.6 * Vec3::Z, 30.), "Parallel rings");
        assert_eq!(r(3.6 * Vec3::Z, 30.1), "Ring proximity");
        assert_eq!(r(3.6 * Vec3::Z + 2.1 * Vec3::X, 0.), "Ring proximity");
        assert_eq!(r(2. * Vec3::Z, 0.), "Ring proximity");
    }
    #[test]
    fn carbonyls_and_missing_graphs_do_not_support_hydrophobic_labels() {
        let m = Molecule {
            xyz: vec![Vec3::ZERO; 4],
            symbols: ["C", "C", "OA", "A"].map(str::to_owned).to_vec(),
            bonds: vec![[0, 1], [1, 2]],
            ..Default::default()
        };
        assert_eq!(
            nonpolar_carbons(&m, &Evidence::default()),
            [true, false, false, false]
        );
        assert_eq!(
            nonpolar_carbons(
                &m,
                &Evidence {
                    roles: json!({"charges":[1,0,0,0]}),
                    ..Default::default()
                }
            ),
            [false; 4]
        );
    }
}
