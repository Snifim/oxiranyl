//! Reviewed aggregates only. Never infer study counts from links or structures.
use super::*;

fn panels() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| {
        data::json(include_str!(
            "../../../../../benchmarks/membrane-panels.json"
        ))
    })
}
fn retests() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| {
        data::json(include_str!(
            "../../../../../benchmarks/efflux-retests.json"
        ))
    })
}
fn reference() -> &'static J {
    static DATA: OnceLock<J> = OnceLock::new();
    DATA.get_or_init(|| {
        data::json(include_str!(
            "../../../../../benchmarks/efflux-reference.json"
        ))
    })
}
const TOPICS: [&str; 4] = ["P-gp", "BCRP", "Retests", "Brain PAMPA"];
const FILTERS: [(&str, &str); 3] = [
    ("allPrinted", "As printed"),
    ("documentedNonexcluded", "Nonexcluded MDR1"),
    ("alsoRemovingSingleReplicate", "Also omit single replicate"),
];
const STUDY: &str = "Kotze et al. · DOI 10.3390/pharmaceutics17111455";
const LIMIT:&str="Screening leads only. The selected studies do not establish independent replication. No measurements entered model training or validation.";

#[derive(Default)]
pub(super) struct Selection {
    pub(super) topic: usize,
    pub(super) filter: usize,
}

impl Selection {
    fn summary(&self) -> Vec<String> {
        let p = panels();
        let mut lines = Vec::new();
        match self.topic {
            0 | 1 => {
                let g = &p["panelCounts"][if self.topic == 0 { "MDR1/Pgp" } else { "BCRP" }];
                let screen = &g["singleComponentNoStereoFlag"];
                let review = &g["protocolReviewAfterScreen"];
                let flags = &review["flags"];
                lines.push(format!(
                    "{} rows · {} parsed · {} failed · {} distinct structures",
                    g["rows"], g["parsedRows"], g["failedGraphs"], g["graphs"]
                ));
                lines.push(format!(
                    "Upper group starts at 2.5. {} reported rows equal the cutoff.",
                    g["ties"]
                ));
                for (label, subset, key) in [
                    ("At least two papers", g, "distinctReferences"),
                    (
                        "Also match explicit concentration",
                        g,
                        "sameNominalConcentration",
                    ),
                    (
                        "Also one component, no stereo flag",
                        screen,
                        "sameNominalConcentration",
                    ),
                ] {
                    let splits = format!("{key}SplitAt2p5");
                    lines.push(format!(
                        "{label} · {} of {} eligible structures span 2.5.",
                        subset[&splits], subset[key]
                    ));
                }
                lines.push("A structure counts once if a qualifying pair straddles the cutoff. Filters change which structures remain. Fewer disagreements alone cannot establish better reliability.".into());
                lines.push(format!(
                    "{} links between structures and pairs of papers remain.",
                    review["referencePairGraphLinks"]
                ));
                lines.push(if self.topic==0 {
                    format!("Check parental normalization for {} links and confirm original assay arms for {} others.",flags["normalizationReview"],flags["otherUnverified"])
                }else{
                    format!("{} link mixes mouse and human. {} involve an edited cell background. Check transporter species and host cells.",flags["mouseVersusHuman"],flags["editedBackgroundStudy"])
                });
                lines.push(STUDY.into());
            }
            2 => {
                let c = &retests()["counts"];
                let g = &c[FILTERS[self.filter].0];
                let l = &g["linkedConcentrations"];
                let r = reference();
                let selected = &c["selectedRows"];
                let total = selected["MDR1/Pgp"]
                    .as_u64()
                    .and_then(|x| x.checked_add(selected["BCRP"].as_u64()?));
                let Some(total) = total else {
                    return vec!["Source counts unavailable. Check the evidence inventory.".into()];
                };
                lines.push(format!(
                    "{} literature links · {} distinct retests",
                    g["literatureLinks"], g["retests"]
                ));
                lines.push(match self.filter {
                    0=>"All printed retests, including observations flagged for review.",
                    1=>"Require a documented MDR1 decision with no exclusion.",
                    _=>"Require a documented MDR1 decision with no exclusion and omit the single-replicate result."
                }.into());
                lines.push(format!("{} of {} retests below 2.5. Selected outliers cannot estimate the general disagreement rate.",g["below2p5"],g["retests"]));
                lines.push(format!("{} of {} links match a single explicit concentration. {} differ, {} assumed, {} ambiguous.",l["matched"],g["literatureLinks"],l["different"],l["assumed"],l["ambiguous"]));
                lines.push(format!("{} of {total} selected rows across both transporters lack a documented decision. Repeated links can refer to the same retest.",c["missingDecisionRows"]));
                lines.push(format!("Separate source check · {} of {} historical no-inhibitor quotients reproduced. {} of {} have S6 retest links.",r["directionalQuotientsReproduced"],r["matchedNames"],r["tableS6WorkbookLinks"], r["matchedNames"]));
                lines.push("Loratadine · The 10 µM final concentration differs from the 10 mM stock. The historical ratio was above 2.5 and the retest below. Agitation differed (150 vs 450 rpm). Causation remains unresolved.".into());
                lines.push(STUDY.into());
                lines.push("Obradović et al. · DOI 10.1007/s11095-006-9149-4".into());
            }
            _ => {
                let n = &p["ncats"];
                let controls = &p["outsideControls"]["secondOverFirst"];
                lines.push(format!(
                    "{} shared structures · {} on the same side of 10 · {} on opposite sides",
                    n["shared"], n["comparisons"]["sameSide"], n["comparisons"]["oppositeSides"]
                ));
                lines.push(PAMPA.into());
                lines.push("Both NCATS screens came from the same program. Shared controls and protocols leave lab independence unresolved.".into());
                lines.push(format!("Two separate external panels both ranked verapamil above theophylline. Second / first mean ratios were {} and {} respectively.",controls["Verapamil"].as_str().unwrap_or("unavailable"),controls["Theophylline"].as_str().unwrap_or("unavailable")));
                lines.push("Different protocols can preserve rank while changing scale. Do not combine GI permeability with a brain-lipid assay.".into());
                lines.push(
                    "NCATS · 10.3389/fphar.2023.1291246 and 10.1038/s41598-025-90888-2".into(),
                );
                lines.push(
                    "External controls · 10.3390/ijms25010479 and 10.1016/j.bioorg.2025.109190"
                        .into(),
                );
            }
        }
        lines
    }
    pub(super) fn packet(&self) -> J {
        let filter = (self.topic == 2).then(|| FILTERS[self.filter].0);
        json!({"topic":TOPICS[self.topic],"retestFilter":filter,"summary":self.summary(),"limitation":LIMIT,
            "panels":panels(),"retests":retests(),"reference":reference()})
    }
    pub(super) fn show(&mut self, ui: &mut Ui) {
        appearance::sections(ui, "assay_sources", "Panel", &mut self.topic, &TOPICS);
        if self.topic == 2 {
            let options = FILTERS.map(|x| x.1);
            appearance::sections(ui, "retest_filters", "Retests", &mut self.filter, &options);
        }
        ui.add_space(6.);
        block(ui, |ui| {
            for (i, line) in self.summary().into_iter().enumerate() {
                if i == 0 {
                    ui.strong(line);
                } else {
                    ui.label(line);
                }
                ui.add_space(4.);
            }
        });
        small(ui, LIMIT);
    }
}
