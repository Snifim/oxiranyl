//! Descriptive paired site localization. These are supplied measurements, never docking results.
use super::*;
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(super) struct Trial {
    roster: String,
    methods: [String; 2],
    fixed: Option<J>,
    outcomes: String,
    confirm_reset: bool,
    scored: Option<Result<J,String>>,
    error: String,
}
fn id(value: &str) -> bool {
    (1..=48).contains(&value.len())
        && value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
}
fn plan(methods: &[String; 2], roster: &str) -> Result<J, String> {
    if !methods.iter().all(|v| id(v)) || methods[0].eq_ignore_ascii_case(&methods[1]) {
        return Err("Give both methods distinct IDs, up to 48 letters, digits, dots, underscores or hyphens.".into());
    }
    if roster.len() > 65536 {
        return Err("Roster exceeds 64 KiB.".into());
    }
    let mut rows = BTreeMap::new();
    for (i, line) in roster.lines().enumerate() {
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.is_empty() {
            continue;
        }
        if fields.len() != 3
            || !id(fields[0])
            || !id(fields[1])
            || !matches!(fields[2], "paired" | "no-reference" | "withheld")
        {
            return Err(format!(
                "Roster line {} needs case, family and status.",
                i + 1
            ));
        }
        let key = fields[0].to_ascii_lowercase();
        let family = fields[1].to_ascii_lowercase();
        if rows
            .insert(key, json!({"family":family,"status":fields[2]}))
            .is_some()
        {
            return Err(format!("Repeated case on line {}.", i + 1));
        }
    }
    if !(1..=500).contains(&rows.len()) {
        return Err("Enter 1–500 cases.".into());
    }
    Ok(
        json!({"schema":"oxiranyl.site-pairs.v1","methods":methods,"cases":rows,
        "criterion":{"rank":"first eligible per method","centroidMaxAngstrom":6,
        "minimumHeavyAtomBoxMarginAngstrom":2,"noCenter":"failure"},
        "scope":"Descriptive only. User-supplied statuses, grouping and geometric measurements. No proof of blinding, transfer accuracy, independence or biological relevance."}),
    )
}
fn measurement(distance: &str, margin: &str) -> Option<J> {
    if (distance, margin) == ("-", "-") {
        return Some(json!({"noCenter":true,"pass":false}));
    }
    // Limit decimal resolution so values on either side of 2 or 6 cannot round onto the boundary.
    let decimal = |s: &str| {
        if s.contains(['e','E']) || s.split_once('.').is_some_and(|(_,fraction)| fraction.len()>12) {
            return None;
        }
        s.parse::<f64>().ok()
    };
    let d = decimal(distance)?;
    let m = decimal(margin)?;
    if !(0.0..=10000.0).contains(&d) || !(-10000.0..=10000.0).contains(&m) {
        return None;
    }
    Some(json!({"noCenter":false,"centroidAngstrom":d,"marginAngstrom":m,"pass":d<=6. && m>=2.}))
}
// Numbers are case counts, not independent samples. Keep families separate in the report.
#[derive(Default)]
struct Counts {
    total: usize,
    missing: usize,
    held: usize,
    paired: usize,
    hits: [usize; 2],
    none: [usize; 2],
    gains: usize,
    losses: usize,
}
impl Counts {
    fn add(&mut self, status: &str, pair: &J) {
        self.total += 1;
        match status {
            "no-reference" => self.missing += 1,
            "withheld" => self.held += 1,
            _ => {
                self.paired += 1;
                for i in 0..2 {
                    self.hits[i] += usize::from(pair[i]["pass"] == true);
                    self.none[i] += usize::from(pair[i]["noCenter"] == true);
                }
                self.gains += usize::from(pair[0]["pass"] == false && pair[1]["pass"] == true);
                self.losses += usize::from(pair[0]["pass"] == true && pair[1]["pass"] == false);
            }
        }
    }
    fn summary(&self) -> J {
        json!({"attempts":self.total,"missing":self.missing,"withheld":self.held,
        "paired":self.paired,"hits":self.hits,"noCenter":self.none,"gains":self.gains,"losses":self.losses,
        "bothPass":self.hits[0]-self.losses,"bothFail":self.paired-self.hits[0]-self.gains})
    }
}
fn score(plan: &J, input: &str) -> Result<J, String> {
    if input.len() > 65536 {
        return Err("Results exceed 64 KiB.".into());
    }
    let mut report = plan.clone();
    let rows = report["cases"].as_object_mut().ok_or("Missing plan")?;
    let mut seen = BTreeSet::new();
    for (i, line) in input.lines().enumerate() {
        let f: Vec<_> = line.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        let invalid = || {
            format!("Line {} needs a paired ID and two distance/margin pairs (decimal, up to 12 places). Use - - for no center.",i+1)
        };
        if f.len() != 5 {
            return Err(invalid());
        }
        let key = f[0].to_ascii_lowercase();
        let row = rows.get_mut(&key).ok_or_else(invalid)?;
        if row["status"] != "paired" || !seen.insert(key) {
            return Err(invalid());
        }
        let a = measurement(f[1], f[2]).ok_or_else(invalid)?;
        let b = measurement(f[3], f[4]).ok_or_else(invalid)?;
        row["results"] = json!([a, b]);
    }
    let mut all = Counts::default();
    let mut groups = BTreeMap::<String, Counts>::new();
    for (key, row) in rows.iter() {
        let status = raw(&row["status"]);
        if status == "paired" && !seen.contains(key) {
            return Err(format!("Missing paired case {key}."));
        }
        all.add(status, &row["results"]);
        groups
            .entry(raw(&row["family"]).into())
            .or_default()
            .add(status, &row["results"]);
    }
    report["overall"] = all.summary();
    report["families"] = json!(groups
        .into_iter()
        .map(|(k, v)| (k, v.summary()))
        .collect::<BTreeMap<_, _>>());
    Ok(report)
}

fn counts(ui: &mut Ui, c: &J) {
    ui.label(format!(
        "{} attempts · {} missing reference · {} withheld",
        c["attempts"], c["missing"], c["withheld"]
    ));
    if c["paired"] == 0 {
        ui.label("No comparable cases");
        return;
    }
    ui.strong(format!(
        "{} pairs · A {} hits · B {} hits",
        c["paired"], c["hits"][0], c["hits"][1]
    ));
    ui.label(format!(
        "B gained {} · lost {} · both passed {} · both failed {}",
        c["gains"], c["losses"], c["bothPass"], c["bothFail"]
    ));
    small(
        ui,
        &format!(
            "No center (failure) · A {} · B {}",
            c["noCenter"][0], c["noCenter"][1]
        ),
    );
}
const SAVED: &str = include_str!("../../../benchmarks/nearby-results-0152.json");
fn previous() -> J {
    let mut counts = Counts::default();
    for row in list(&data::json(SAVED)["rows"]) {
        let v = &row["variants"][0];
        let status = if row["reference"] != true {
            "no-reference"
        } else if v["hold"].is_string() || v.is_null() {
            "withheld"
        } else {
            "paired"
        };
        let pair = ["before", "after"].map(|key| {
            let first = &v[key]["first"];
            json!({"noCenter":first.is_null(),"pass":first["success"]==true})
        });
        counts.add(status, &json!(pair));
    }
    counts.summary()
}
impl Trial {
    pub(super) fn show(&mut self, ui: &mut Ui, status: &mut String) {
        ui.strong("Saved development panel · original (A) and nearby (B)");
        static SUMMARY: OnceLock<J> = OnceLock::new();
        counts(ui, SUMMARY.get_or_init(previous));
        small(ui,"First eligible center · ≤6 Å from transferred centroid · ≥2 Å box margin on every ligand heavy atom. Retrospective geometry only.");
        if ui.button("Save original panel data…").clicked() {
            *status = save("site-panel.json", SAVED.as_bytes());
        }
        ui.collapsing("Compare your own paired measurements",|ui|{
            if let Some(plan)=&self.fixed{
                ui.label(format!("A {}   ·   B {}",raw(&plan["methods"][0]),raw(&plan["methods"][1])));
                let edit = ui.horizontal_wrapped(|ui|{
                    if ui.button("Save plan…").clicked(){*status=save("site-plan.json",&crate::provenance::export(plan));}
                    ui.button("Edit plan and clear results").clicked()
                }).inner;
                if edit { self.confirm_reset=true; }
                if self.confirm_reset {
                    let clear=self.outcomes.is_empty() || ui.horizontal_wrapped(|ui|{
                        if ui.button("Keep results").clicked(){self.confirm_reset=false;}
                        ui.button("Discard entered results").clicked()
                    }).inner;
                    if clear {
                        self.fixed=None;
                        self.outcomes.clear();
                        self.scored=None;
                        self.confirm_reset=false;
                        return;
                    }
                }
                small(ui,"Paired cases only. Enter ID, A distance, A margin, B distance, B margin in Å. Same reference and frame. Use - - only if no center was proposed.");
                let changed=ui.add(egui::TextEdit::multiline(&mut self.outcomes).hint_text("case1  4.8  2.1  -  -").desired_rows(3)).changed();
                if changed || self.scored.is_none(){self.scored=Some(score(plan,&self.outcomes));}
                match self.scored.as_ref().expect("scored above"){
                    Ok(r)=>{
                        counts(ui,&r["overall"]);
                        ui.collapsing("By family",|ui|{
                            if let Some(groups)=r["families"].as_object(){for (name,summary) in groups{ui.strong(name);counts(ui,summary);}}
                        });
                        if ui.button("Save paired report…").clicked(){*status=save("paired-sites.json",&crate::provenance::export(r));}
                    },
                    Err(e)=>{ui.label(e);}
                }
            }else{
                small(ui,"Before viewing outcomes, enter method IDs and the full roster. Session lock only. Use one line per case with ID, family ID and status (paired, no-reference or withheld).");
                for (label,method) in ["Method A","Method B"].into_iter().zip(&mut self.methods){
                    ui.add(egui::TextEdit::singleline(method).hint_text(label).char_limit(49));
                }
                ui.add(egui::TextEdit::multiline(&mut self.roster).hint_text("case1 kinase paired\ncase2 kinase withheld").desired_rows(3));
                if ui.button("Lock roster").clicked(){match plan(&self.methods,&self.roster){
                    Ok(p)=>{self.fixed=Some(p);self.error.clear();}
                    Err(e)=>self.error=e
                }}
                if !self.error.is_empty(){ui.label(&self.error);}
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn methods() -> [String; 2] {
        ["original".into(), "nearby".into()]
    }
    #[test]
    fn includes_unlocalized_cases_and_both_margins() {
        let p = plan(
            &methods(),
            "A x paired\nB X paired\nC x no-reference\nD y withheld\nE y paired\nF y paired",
        )
        .unwrap();
        let r = score(&p, "a - - 6 2\nB 4 3 6.0001 2\nE 0 1.999 0 -1\nF 1 2 2 2").unwrap();
        assert_eq!(
            r["overall"],
            json!({"attempts":6,"missing":1,"withheld":1,"paired":4,"hits":[2,2],
            "noCenter":[1,0],"gains":1,"losses":1,"bothPass":1,"bothFail":1})
        );
        assert_eq!(r["families"]["x"]["paired"], 2);
        assert_eq!(r["families"]["y"]["hits"], json!([1, 1]));
        assert!(p["cases"]["a"]["results"].is_null());
    }
    #[test]
    fn rejects_changed_roster_and_partial_comparisons() {
        assert!(plan(&methods(), "a x paired\nA x paired").is_err());
        assert!(plan(&["X".into(), "x".into()], "a x paired").is_err());
        let p = plan(&methods(), "a x paired\nb x withheld").unwrap();
        for s in [
            "",
            "a NaN 4 5 4",
            "a 5 inf 4 3",
            "a - 2 3 4",
            "a -1 3 2 4",
            "a 1 2 3 4\na - - - -",
            "b 4 4 4 4",
            "c 3 4 3 2",
            "a 3 4 5 6 7",
        ] {
            assert!(score(&p, s).is_err(), "{s}");
        }
        let p = plan(&methods(), "a x no-reference").unwrap();
        assert_eq!(score(&p, "").unwrap()["overall"]["paired"], 0);
    }
    #[test]
    fn underflow_cannot_create_a_gain() {
        let p = plan(&methods(), "a x paired").unwrap();
        for v in ["-1e-999","1e-999","6.000000000000000001"] {
            assert!(score(&p,&format!("a - - {v} 2")).is_err());
        }
        assert_eq!(score(&p,"a - - 0 2").unwrap()["overall"]["gains"],1);
    }
    #[test]
    fn known_replay_is_retained_with_failures() {
        assert_eq!(
            previous(),
            json!({"attempts":12,"missing":6,"withheld":2,"paired":4,"hits":[0,0],"noCenter":[2,2],"gains":0,"losses":0,"bothPass":0,"bothFail":4})
        );
    }
}
