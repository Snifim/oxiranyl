//! Display-only geometry. Never add an H to a saved structure or score.
use super::*;

#[derive(Clone, serde::Serialize, Debug)]
pub(super) struct Geometry {
    pub direction: &'static str,
    pub source: &'static str,
    pub hydrogen: Vec3,
    pub h_acceptor: f32,
    pub dha_degrees: f32,
    pub passes: bool,
}

fn measure(
    d: Vec3,
    h: Vec3,
    a: Vec3,
    direction: &'static str,
    source: &'static str,
) -> Option<Geometry> {
    let ha = h.distance(a);
    if !(0.7..=1.25).contains(&h.distance(d)) || ha < 0.001 {
        return None;
    }
    let angle = (d - h).angle_between(a - h).to_degrees();
    if !angle.is_finite() || !ha.is_finite() {
        return None;
    }
    Some(Geometry {
        direction,
        source,
        hydrogen: h,
        h_acceptor: ha,
        dha_degrees: angle,
        passes: (2.0..=3.5).contains(&d.distance(a)) && ha <= 2.5 && angle >= 120.,
    })
}

// Exterior bisector on a supported secondary amide only. Independent of acceptor position.
fn amide(n: Vec3, c: Vec3, other: Vec3) -> Option<Vec3> {
    if !(1.15..=1.55).contains(&n.distance(c)) || !(1.2..=1.65).contains(&n.distance(other)) {
        return None;
    }
    let u = (c - n).try_normalize()?;
    let v = (other - n).try_normalize()?;
    if !(100.0..=140.0).contains(&u.angle_between(v).to_degrees()) {
        return None;
    }
    Some(n - (u + v).try_normalize()? * 1.01)
}

fn backbone_h(c: &Catalog, i: usize, n: Vec3) -> Option<Vec3> {
    let current = c.rows.get(i)?;
    let prev = c.rows.get(i.checked_sub(1)?)?;
    let parts = |id: &str| id.split_whitespace().last()?.parse::<i32>().ok();
    if prev.extra
        || prev.id.split_whitespace().next() != current.id.split_whitespace().next()
        || parts(&prev.id)?.checked_add(1)? != parts(&current.id)?
        || !matches!(
            residue_name(current),
            "GLY"
                | "ALA"
                | "LEU"
                | "ILE"
                | "MET"
                | "VAL"
                | "PHE"
                | "TYR"
                | "TRP"
                | "SER"
                | "THR"
                | "CYS"
                | "HIS"
                | "ASP"
                | "GLU"
                | "ASN"
                | "GLN"
                | "LYS"
                | "ARG"
        )
    {
        return None;
    }
    let get = |r: &Residue, name: &str| r.atoms.iter().find(|a| a.name == name).map(|a| a.xyz);
    amide(n, get(prev, "C")?, get(current, "CA")?)
}

fn imatinib_amide(m: &Molecule, e: &Evidence) -> bool {
    // Atom slots in the single, fixed 1IEP example, never matched by a user filename.
    e.identity == "builtin/1iep/imatinib"
        && m.symbols.len() == 37
        && m.symbols[4..8] == ["C", "N", "C", "O"]
        && [[4, 5], [5, 6], [6, 7]].iter().all(|b| m.bonds.contains(b))
}

pub(super) fn evaluate(
    c: &Catalog,
    i: usize,
    atom: &Atom,
    m: &Molecule,
    e: &Evidence,
    j: usize,
) -> Option<Geometry> {
    let r = &c.rows[i];
    if r.extra {
        return None;
    }
    let name = atom.name.as_str();
    let element = m.symbols[j].as_str();
    let l = m.xyz[j];
    let p = atom.xyz;
    let acceptor = name == "O"
        || matches!(
            (residue_name(r), name),
            ("ASP", "OD1" | "OD2") | ("GLU", "OE1" | "OE2") | ("ASN", "OD1") | ("GLN", "OE1")
        );
    if acceptor && matches!(element, "N" | "O" | "NA" | "OA" | "NS" | "OS") {
        let direction = "Ligand → protein";
        if let Some(best) = list(&e.donors)
            .iter()
            .filter(|h| h[0] == j && list(&h[1]).len() == 3 && list(&h[1]).iter().all(J::is_number))
            .filter_map(|h| measure(l, mesh::vec3(&h[1]), p, direction, "Prepared H"))
            .max_by(|a, b| {
                a.passes
                    .cmp(&b.passes)
                    .then(a.dha_degrees.total_cmp(&b.dha_degrees))
            })
        {
            return Some(best);
        }
        if j == 5 && imatinib_amide(m, e) {
            return measure(
                l,
                amide(l, m.xyz[6], m.xyz[4])?,
                p,
                direction,
                "Modeled amide H",
            );
        }
    }
    if name == "N" && (matches!(element, "OA" | "NA") || (j == 7 && imatinib_amide(m, e))) {
        return measure(
            p,
            backbone_h(c, i, p)?,
            l,
            "Protein → ligand",
            "Modeled backbone H",
        );
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cutoff_and_degeneracy() {
        let test = |h, a| measure(Vec3::ZERO, h, a, "test", "synthetic");
        let g = test(Vec3::X, Vec3::X * 3.5).unwrap();
        assert!(g.passes && (g.dha_degrees - 180.).abs() < 0.01);
        assert!(!test(Vec3::X, Vec3::X * 3.51).unwrap().passes);
        assert!(!test(Vec3::X, Vec3::new(1., 2., 0.)).unwrap().passes);
        assert!(test(Vec3::ZERO, Vec3::X).is_none());
        assert!(test(Vec3::X, Vec3::X).is_none());
        assert!(amide(Vec3::ZERO, Vec3::X * 1.3, -Vec3::X * 1.4).is_none());
    }
    #[test]
    fn no_h_across_a_gap_or_a_proline() {
        let residue = |id: &str, name: &str, xyz| Residue {
            id: id.into(),
            extra: false,
            atoms: vec![Atom {
                name: name.into(),
                xyz,
            }],
        };
        let mut c = Catalog {
            hash: String::new(),
            rows: vec![
                residue("A GLY 1", "C", Vec3::X * 1.33),
                residue("A GLY 2", "CA", Vec3::new(-0.7, 1.25, 0.)),
            ],
        };
        assert!(backbone_h(&c, 1, Vec3::ZERO).is_some());
        for bad in ["A PRO 2", "A GLY 3", "B GLY 2", "A UNK 2"] {
            c.rows[1].id = bad.into();
            assert!(backbone_h(&c, 1, Vec3::ZERO).is_none());
        }
    }
}
