//! Distances in the imported frame. No receptor coordinates are transformed.
use super::*;
use glam::DVec3;
use std::collections::BTreeSet;

struct Heavy<'a> {
    row: usize,
    chain: &'a str,
    number: i64,
    residue: &'a str,
    atom: &'a str,
    point: DVec3,
}

impl Heavy<'_> {
    fn label(&self) -> String {
        format!(
            "{} {} {} · {}",
            self.chain, self.residue, self.number, self.atom
        )
    }
}

fn heavy(m: &J) -> Option<Vec<Heavy<'_>>> {
    let rows = m["rows"].as_array()?;
    let labels = m["labels"].as_array()?;
    if rows.len() != labels.len() || rows.len() > 15000 {
        return None;
    }
    let roles = &m["receptorScope"]["selection"]["roles"];
    let mut out = Vec::new();
    for (row, (r, n)) in rows.iter().zip(labels).enumerate() {
        let chain = r[0].as_str()?;
        if roles.is_object() && roles[chain] != "retain" {
            continue;
        }
        let number = r[1].as_i64()?;
        let residue = n[0].as_str()?;
        let elements = r[2].as_array()?;
        if list(n).len() != elements.len() + 1 || list(r).len() != 3 + elements.len() * 3 {
            return None;
        }
        for (i, e) in elements.iter().enumerate() {
            if matches!(e.as_str()?, "H" | "D" | "T") {
                continue;
            }
            let k = 3 + i * 3;
            let point = DVec3::new(
                r[k].as_i64()? as f64,
                r[k + 1].as_i64()? as f64,
                r[k + 2].as_i64()? as f64,
            ) * 0.001;
            if point.abs().max_element() >= 100000. {
                return None;
            }
            out.push(Heavy {
                row,
                chain,
                number,
                residue,
                atom: n[i + 1].as_str()?,
                point,
            });
        }
    }
    (!out.is_empty()).then_some(out)
}

fn neighbors(atoms: &[Heavy], center: DVec3, radius: f64) -> (usize, f64, BTreeSet<usize>) {
    let mut best = (0, f64::INFINITY);
    let mut nearby = BTreeSet::new();
    for (i, atom) in atoms.iter().enumerate() {
        let d = atom.point.distance_squared(center);
        if d < best.1 {
            best = (i, d)
        }
        if d <= radius * radius {
            nearby.insert(atom.row);
        }
    }
    (best.0, best.1.sqrt(), nearby)
}

fn point(j: &J) -> Option<DVec3> {
    let p = DVec3::from_array(serde_json::from_value(j.clone()).ok()?);
    (p.is_finite() && p.abs().max_element() < 100000.).then_some(p)
}

struct Site {
    index: usize,
    size: f32,
    count: usize,
    chains: String,
    nearest: String,
}
pub(super) struct Suggestions {
    origin: J,
    eligible: usize,
    sites: Vec<Site>,
}
fn origin(m: &J) -> J {
    json!([
        m["sha256"],
        m["modelIndex"],
        m["receptorScope"]["selection"]
    ])
}
fn suggest(m: &J) -> Option<Suggestions> {
    let atoms = heavy(m)?;
    let mut candidates: Vec<_> = list(&m["components"])
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            let n = c["heavy"].as_u64()?;
            let extent = c["extent"].as_f64()? as f32;
            let name = c["name"].as_str()?.trim();
            if n < 6
                || name.is_empty()
                || name.eq_ignore_ascii_case("X5C")
                || extent <= 0.
                || !c["alt"].as_array()?.is_empty()
                || list(&c["occupancy"]).len() != 1
                || c["occupancy"][0].as_f64()? != 1.
            {
                return None;
            }
            Some((n, i, point(&c["center"])?, box_tools::fit(extent, 6.).ok()?))
        })
        .collect();
    candidates.sort_by_key(|c| std::cmp::Reverse(c.0));
    let eligible = candidates.len();
    let mut sites = Vec::new();
    for (_, index, center, size) in candidates.into_iter().take(32) {
        let (idx, d, near) = neighbors(&atoms, center, 8.);
        if near.is_empty() {
            continue;
        }
        let chains = near
            .iter()
            .filter_map(|&i| m["rows"][i][0].as_str())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>()
            .join(", ");
        sites.push(Site {
            index,
            size,
            count: near.len(),
            chains,
            nearest: format!("{}  {d:.2} Å", atoms[idx].label()),
        });
    }
    sites.sort_by_key(|s| std::cmp::Reverse(s.count));
    Some(Suggestions {
        origin: origin(m),
        eligible,
        sites,
    })
}

impl App {
    pub(super) fn suggest_sites(&mut self, ui: &mut Ui) {
        let m = &self.jobs.custom;
        let total = list(&m["components"]).len();
        if total == 0 {
            small(
                ui,
                "No deposited components. Search for a chain or residue below.",
            );
            return;
        }
        if !m["receptorScope"]["selection"]["roles"].is_object() {
            small(ui,"Chain roles unverified. Distances use source rows. Check the Protein step before review.");
        }
        let cache = &mut self.study.suggestions;
        if cache.as_ref().is_some_and(|s| s.origin != origin(m)) {
            *cache = None;
        }
        if ui.button("Suggest pockets").clicked() {
            *cache = suggest(m);
            if cache.is_none() {
                self.jobs.status =
                    "Cannot verify source coordinates and atom names for site suggestions.".into();
            }
        }
        let Some(result) = cache else { return };
        let mut selected = None;
        let mut close = false;
        ui.group(|ui|{
            ui.set_width(ui.available_width());
            ui.label(format!("{} sites · {} of {total} components eligible · {} examined",result.sites.len(),result.eligible,result.eligible.min(32)));
            small(ui,"Largest 32 eligible components first. Ordered by source model residues within 8 Å of each center. Includes possible additives. Check the identity and biological assembly.");
            small(ui,"Requires ≥6 heavy atoms, full recorded occupancy, no alternate sites and a box ≤32 Å with 6 Å padding. X5C excluded. Using a site resets padding and requires fresh review.");
            if result.sites.is_empty(){ui.label("No nearby site passed. Try the residue search below.");}
            egui::ScrollArea::vertical().id_salt("suggested_pockets").max_height(196.).show(ui,|ui|{
                for site in &result.sites{
                    ui.push_id(site.index,|ui|{
                        ui.strong(protocol::site_name(m,"component",Some(site.index)));
                        ui.label(format!("{} residues · chains {}",site.count,site.chains));
                        small(ui,&format!("Closest to center  {}",site.nearest));
                        if ui.button(format!("Use {:.1} Å box",site.size)).clicked(){selected=Some(site.index);}
                        ui.separator();
                    });
                }
            });
            close=ui.button("Dismiss suggestions").clicked();
        });
        if close || selected.is_some() {
            *cache = None
        }
        if let Some(index) = selected {
            self.study.box_tools = Default::default();
            self.anchor_site("component", index);
        }
    }
}

// Compute once when the worker response passes the parent-pose and atom checks.
pub(super) fn trace(m: &J, edit: &J) -> Option<J> {
    let atoms = heavy(m)?;
    let index = edit["binding"]["atom"].as_u64()? as usize;
    let frames = edit["frames"].as_array()?;
    let start = point(&frames.first()?["xyz"][index])?;
    let (fixed, initial, first) = neighbors(&atoms, start, 4.);
    let mut rows = Vec::new();
    for (step, frame) in frames.iter().enumerate() {
        let xyz = point(&frame["xyz"][index])?;
        let (i, nearest, near) = neighbors(&atoms, xyz, 4.);
        rows.push(json!({"frame":step,"shift":xyz.distance(start),"distanceToOriginalPartner":xyz.distance(atoms[fixed].point),
            "nearest":atoms[i].label(),"distance":nearest,"residues":near.len(),
            "gained":near.difference(&first).count(),"lost":first.difference(&near).count()}));
    }
    Some(
        json!({"units":"Å","atom":index,"radius":4,"referenceFrame":0,"originalPartner":atoms[fixed].label(),
        "initialDistance":initial,"frames":rows,"chainRolesRecorded":m["receptorScope"]["selection"]["roles"].is_object(),"scope":"One edited atom to source protein heavy atoms in the selected model. Fixed receptor. Proximity only."}),
    )
}

pub(super) fn display(ui: &mut Ui, trace: &J, frame: usize) {
    let row = &trace["frames"][frame];
    if !row.is_object() {
        small(ui, "Edited-atom distances unavailable for this source.");
        return;
    }
    ui.group(|ui|{
        ui.set_width(ui.available_width());
        if trace["chainRolesRecorded"]!=true {small(ui,"Chain roles unverified · using source rows.");}
        ui.strong(format!("Edited atom · frame {frame} · moved {:.2} Å",num(&row["shift"])));
        ui.label(format!("Original neighbor   {}   {:.2} → {:.2} Å",trace["originalPartner"].as_str().unwrap_or("?"),num(&trace["initialDistance"]),num(&row["distanceToOriginalPartner"])));
        ui.label(format!("Nearest now   {}   {:.2} Å",row["nearest"].as_str().unwrap_or("?"),num(&row["distance"])));
        ui.label(format!("{} residues within 4 Å · {} gained · {} lost",row["residues"],row["gained"],row["lost"]));
        small(ui,"Compared with frame 0 after substitution. One atom to fixed protein heavy atoms. Proximity alone cannot establish bonding.");
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> J {
        json!({"sha256":"a".repeat(64),"rows":[["A",1,["O","H"],0,0,0,1750,0,0],["B",3,["N"],8000,0,0]],
        "labels":[["SER","OG","HG"],["ALA","N"]],"components":[{"chain":"C","number":4,"name":"LIG",
        "heavy":7,"extent":2.4,"center":[1,0,0],"alt":[],"occupancy":[1.]}]})
    }
    #[test]
    fn filters_and_rechecks_scope() {
        let mut m = fixture();
        let result = suggest(&m).unwrap();
        assert_eq!(result.sites[0].count, 2);
        assert_eq!(result.sites[0].size, 16.8);
        m["receptorScope"] = json!({"selection":{"roles":{"A":"retain","B":"exclude"}}});
        assert_ne!(origin(&m), result.origin);
        assert_eq!(suggest(&m).unwrap().sites[0].count, 1);
        let edit = json!({"binding":{"atom":0},"frames":[{"xyz":[[7.5,0,0]]}]});
        let geometry = trace(&m, &edit).unwrap();
        assert_eq!(geometry["chainRolesRecorded"], true);
        assert_eq!(geometry["frames"][0]["nearest"], "A SER 1 · OG");
        assert_eq!(geometry["frames"][0]["residues"], 0);
        assert_eq!(
            trace(&fixture(), &edit).unwrap()["chainRolesRecorded"],
            false
        );
        for (key, v) in [
            ("extent", json!(10.1)),
            ("center", json!([1, 0])),
            ("name", json!("X5C")),
            ("heavy", json!(1)),
            ("occupancy", json!([0.5])),
            ("alt", json!(["A"])),
        ] {
            let mut bad = m.clone();
            bad["components"][0][key] = v;
            assert_eq!(suggest(&bad).unwrap().eligible, 0);
        }
        m["rows"][0][3] = J::Null;
        assert!(suggest(&m).is_none());
    }
    #[test]
    fn rejected_candidates_and_search_consent_are_independent() {
        let mut m = fixture();
        let single = m["components"][0].clone();
        m["components"] = json!(vec![single; 33]);
        let summary = suggest(&m).unwrap();
        assert_eq!(summary.eligible, 33);
        assert_eq!(summary.sites.len(), 32);
        assert_eq!(summary.sites[31].index, 31);
        let mut wizard = Wizard::default();
        wizard.approved = true;
        wizard.site_confirmed = true;
        wizard.review = json!({"review":"previous"});
        wizard.suggestions = Some(summary);
        let jobs = Jobs::default();
        wizard.invalidate();
        let request = wizard.payload(&jobs, "study_dock");
        assert_eq!(request["confirmed"], false);
        assert!(request["review"].is_null());
        let draft = serde_json::to_value(&wizard).unwrap();
        assert!(draft.get("suggestions").is_none() && draft.get("edit_trace").is_none());
    }
    #[test]
    fn switching_neighbor_preserves_original_pair_and_boundary() {
        let edit = json!({"binding":{"atom":0},"frames":[{"xyz":[[1.75,0,0]]},{"xyz":[[4,0,0]]},{"xyz":[[6.5,0,0]]}]});
        let out = trace(&fixture(), &edit).unwrap();
        let rows = &out["frames"];
        assert_eq!(out["originalPartner"], "A SER 1 · OG");
        assert_eq!(rows[1]["residues"], 2);
        assert_eq!(rows[2]["nearest"], "B ALA 3 · N");
        assert_eq!(rows[2]["distance"], 1.5);
        assert_eq!(rows[2]["distanceToOriginalPartner"], 6.5);
        assert_eq!(rows[2]["shift"], 4.75);
        assert_eq!(rows[2]["gained"], 1);
        assert_eq!(rows[2]["lost"], 1);
        assert!(trace(
            &fixture(),
            &json!({"binding":{"atom":1},"frames":[{"xyz":[[1,0,0]]}]})
        )
        .is_none());
    }
}
