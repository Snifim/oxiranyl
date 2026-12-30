//! Display the pinned, reproducible audit. A geometric pass never unlocks chemistry.
use super::*;
mod site_pairs;
use std::sync::OnceLock;
pub(crate) const PROTOCOL: &str = include_str!("../../docs/scientific-validation.md");
const AUDIT: &str = include_str!("../../benchmarks/pose-audit.json");

#[derive(Default)]
pub struct Dashboard {
    pub panel: bool,
    pub(crate) inventory: bool,
    pub(crate) evidence: research_data::Evidence,
    sites: site_pairs::Trial,
    current: bool,
    external: External,
    cp: bool,
    selected: [usize; 2],
}

fn raw(value: &J) -> &str { value.as_str().unwrap_or("") }

fn report() -> &'static J {
    static REPORT: OnceLock<J> = OnceLock::new();
    REPORT.get_or_init(|| data::json(AUDIT))
}

fn plot(ui: &mut Ui, errors: &[J]) {
    if errors.is_empty(){return;}
    small(ui,"Atom displacement · Å     /     dashed line at 2 Å");
    let (rect, response) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 92.), egui::Sense::hover());
    let scale = errors.iter().map(num).fold(2.5, f64::max) as f32;
    let x = rect.width() / errors.len() as f32;
    let y = |v: f32| rect.bottom() - v * rect.height() / scale;
    for (i, v) in errors.iter().enumerate() {
        let d = num(v) as f32;
        let bar = egui::Rect::from_min_max(
            egui::pos2(rect.left() + i as f32 * x, y(d)),
            egui::pos2(rect.left() + (i + 1) as f32 * x - 1., rect.bottom()),
        );
        let color = if d > 2. {
            crate::chart::ink(ui).threshold
        } else {
            crate::chart::ink(ui).primary
        };
        ui.painter().rect_filled(bar, 2., color);
    }
    ui.painter().extend(egui::Shape::dashed_line(&[egui::pos2(rect.left(),y(2.)),egui::pos2(rect.right(),y(2.))],egui::Stroke::new(1.5_f32,crate::chart::ink(ui).second),5.,3.));
    if let Some(p) = response.hover_pos() {
        let index = (((p.x - rect.left()) / x) as usize).min(errors.len() - 1);
        ui.painter().vline(rect.left()+(index as f32+0.5)*x,rect.y_range(),(1.,crate::appearance::colors(ui).accent));
        response.on_hover_text(format!(
            "Atom {}   ·   {:.3} Å",
            index + 1,
            num(&errors[index])
        ));
    }
}

impl Dashboard {
    pub fn show(&mut self, ui: &mut Ui, status: &mut String) -> Option<(usize, usize)> {
        title(ui, "Scientific validation");
        ui.collapsing("Compare site localization", |ui| self.sites.show(ui, status));
        ui.collapsing("Validation protocol  ·  Revision 2", |ui| {
            if ui.button("Save protocol…").clicked() {
                *status = save("scientific-validation.md", PROTOCOL.as_bytes());
            }
            for line in PROTOCOL.lines().skip(1).take_while(|l| !l.starts_with("## References")) {
                if let Some(heading) = line.strip_prefix("## ") {
                    ui.strong(heading);
                } else if !line.is_empty() {
                    ui.label(line);
                }
            }
        });
        small(ui,"Saved public studies   /   2 retrospective cases   /   0 independent held-out complexes");
        ui.add_space(3.);
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.cp, false, "Imatinib · 1IEP");
            ui.selectable_value(&mut self.cp, true, "CP-17 · 8P0T");
            if ui.button("Save audit JSON…").clicked() {
                *status = save("pose-audit.json", &crate::provenance::export(report()));
            }
        });
        let cp = self.cp;
        let case = &report()[if cp { "cp" } else { "abl" }];
        let trials = list(&case["runs"]);
        let hits = trials
            .iter()
            .filter(|t| t["leader"]["passed"] == true)
            .count();
        let selected = &mut self.selected[cp as usize];
        ui.separator();
        let verdict = if case["passed"] == true {
            "Recovered"
        } else {
            "Missed"
        };
        ui.heading(format!(
            "{verdict}   ·   {hits}/{} top poses · 1 complex",
            trials.len()
        ));
        if cp {
            ui.label("Free ligand against a modified receptor. The catalytic residue was omitted. Only the three leaders were saved.");
            small(
                ui,
                "44 shared atoms   ·   ≤2 Å RMSD   ·   No pairs below 2 Å   ·   Required 2 of 3",
            );
        } else {
            ui.label("Known pocket and bound starting geometry. Both search settings use the same complex.");
            small(ui,"37 heavy atoms   ·   ≤2 Å RMSD   ·   ≥70% contact recall   ·   Required 2 of 3 per setting");
        }
        let rows = trials
            .iter()
            .map(|t| {
                let p = &t["leader"];
                let rmsd = format!("{:.3}", num(&p["rmsd"]));
                if cp {
                    vec![
                        t["seed"].to_string(),
                        rmsd,
                        format!("{:.3}", num(&t["pymol"])),
                        p["clashes"].to_string(),
                    ]
                } else {
                    vec![
                        format!("{} / {}", t["effort"], t["seed"]),
                        rmsd,
                        format!("{:.3}", num(&t["best"])),
                        format!("{:.0}%", 100. * num(&p["precision"])),
                        format!("{:.0}%", 100. * num(&p["recall"])),
                        p["clashes"].to_string(),
                    ]
                }
            })
            .collect::<Vec<_>>();
        if cp {
            table::show(
                ui,
                "cp-audit",
                &["Seed", "RMSD · Å", "PyMOL · Å", "Close pairs"],
                &rows,
                Some(selected),
            );
        } else {
            table::show(
                ui,
                "abl-audit",
                &[
                    "Effort / seed",
                    "RMSD · Å",
                    "Best · Å",
                    "Precision",
                    "Recall",
                    "Close pairs",
                ],
                &rows,
                Some(selected),
            );
        }
        let trial = &trials[*selected];
        let mut open = None;
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("Seed {}   ·   Atom displacement", trial["seed"]));
            if ui.button("Open 3D comparison").clicked() {
                open = Some((if cp { 0 } else { 2 }, *selected));
            }
        });
        plot(ui, list(&trial["leader"]["errors"]));
        small(ui,"Hover for displacement in Å. The line marks 2 Å for context. Recovery uses whole-pose RMSD in the protein frame.");
        ui.separator();
        if cp {
            ui.strong("Covalent recovery   ·   Blocked");
            let record: J = data::json(include_str!("../../benchmarks/cp17-identity.json"));
            ui.collapsing("Inspect the X5C discrepancy", |ui| {
                ui.label("All four copies in 8P0T agree. They share one experimental model.");
                for (label,key) in [("Deposited X5C","observed"),("Proposed sum","expected")] {
                    let e=&record[key];
                    ui.label(format!("{label}   ·   C{}  N{}  O{}",e["C"],e["N"],e["O"]));
                }
                ui.label("C46 connects to C45 and three hydrogens. The deposited protein link is at C51 to Thr 2 N in author numbering. That link cannot resolve the C46 identity.");
                small(ui,"The free ligand and prepared receptor differ from the product. Product stereochemistry, density, correspondence and parameters need independent review.");
                if ui.button("Save identity evidence…").clicked(){
                    *status=save("cp17-identity.json",&crate::provenance::export(&record));
                }
            });
            small(ui,"Try a separate synthetic disulfide in Dynamics → Refine → Fixed product.");
            ui.label("X5C records C46 bonded to C45. Under the proposed atom mapping this position would be oxygen. The experimental product needs independent review.");
            small(ui,"PyMOL measured the same coordinates. No second search, ligand fitting or atom substitution.");
        }
        ui.collapsing("Evidence and limitations",|ui|{
            ui.label(format!("Translation control   ·   {:.2} Å measured for a 3 Å shift",num(&case["shift"])));
            ui.label("No confidence interval from replicate seeds. Strain, stereochemistry, receptor sensitivity, prospective accuracy and affinity remain unassessed.");
            ui.label("The independent review is pending. All pilot results remain exploratory.");
            if cp {ui.label("Archive summary for L / DA   ·   Inclusion 0.7193   ·   Q-score 0.533. Local density has not been independently reviewed.");}
        });
        ui.separator();
        open
    }
}

#[test]
fn selection_is_separate_and_uses_original_trial_order() {
    let mut panel = ui_test::Panel::new(710.);
    let mut d = Dashboard::default();
    let mut status = String::new();
    let mut action = None;
    let mut show = |ui: &mut Ui| {
        if let Some(a) = d.show(ui, &mut status) {
            action = Some(a)
        }
    };
    panel.click("CP-17 · 8P0T", &mut show);
    panel.click("17002", &mut show);
    panel.click("Open 3D comparison", &mut show);
    assert_eq!(action, Some((0, 2)));
    let data = Data::new();
    for (case, runs) in [
        ("cp", &data.cp["variants"]["parent"]["runs"]),
        ("abl", &data.abl["results"]["runs"]),
    ] {
        assert_eq!(list(runs).len(), list(&report()[case]["runs"]).len());
        for (i, t) in list(runs).iter().enumerate() {
            let row = &report()[case]["runs"][i];
            assert_eq!(row["seed"], t["seed"]);
            assert_eq!(row["effort"], t["effort"]);
        }
    }
}

#[derive(Default)]
struct External {
    synthetic: bool,
    plan: String,
    ranked: String,
    expected: String,
    error: String,
    case: usize,
    report: J,
}

impl Dashboard {
    pub fn checked_synthetic_panel(&self) -> bool {
        let r = &self.external.report;
        r["n"] == 1 && r["recovered"] == 0 && r["cases"][0]["runs"][2]["missing"] == true
    }
    pub fn ready(&mut self, output: J, message: &str) {
        self.external.case = 0;
        self.external.error = if output.is_null() {
            message.to_owned()
        } else {
            String::new()
        };
        self.external.report = output;
    }
    pub fn controls(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        use appearance::Pane;
        let current = if self.inventory {3} else if self.current {2} else {usize::from(self.panel)};
        let mut views = vec![Pane::new(0, "Public pilots", "Inspect the saved reference comparisons")];
        if jobs::extended_reader() {
            views.push(Pane::new(1, "External panel", "Review an external comparison"));
            views.push(Pane::new(2, "Current study", "Inspect evidence for the active docking study"));
        }
        views.push(Pane::new(3, "Data & evidence", "Browse source and model audits"));
        if let Some(page) = appearance::views(ui, "validation_view", "Validation view", current, &views) {
            if page == 2 { self.open_current(); }
            else {
                self.panel = page != 0;
                self.current = false;
                self.inventory = page == 3;
            }
        }
        if self.inventory {
            self.evidence.show(ui, &mut jobs.status);
        } else if self.current {
            study::dashboard(ui,&jobs.custom,&mut jobs.status);
        }else if self.panel {
            self.external.show(ui, jobs);
        }
    }
}

impl Dashboard {
    pub fn open_evidence(&mut self) {
        self.panel = true;
        self.current = false;
        self.inventory = true;
        self.evidence.page = 0;
    }

    pub fn open_cp(&mut self){
        self.panel=false;
        self.current=false;
        self.inventory=false;
        self.cp=true;
    }

    pub fn open_current(&mut self){
        self.panel=true;
        self.current=true;
        self.inventory=false;
    }

    pub fn check_trio(&mut self, jobs:&mut Jobs, start:bool) -> bool {
        if start {
            self.panel=true;
            self.current=false;
            self.inventory=false;
            self.external.load_three();
            self.external.evaluate(jobs);
            return false;
        }
        if jobs.busy() {return false}
        let study=&self.external.report["study"];
        assert_eq!(study["summary"]["trajectory"]["recovered"],1,"{}",self.external.error);
        assert_eq!(study["summary"]["minimization"]["ties"],1);
        assert_eq!(study["custodyVerified"],false);
        true
    }
    pub fn check_rerank(&mut self,jobs:&mut Jobs,start:bool)->bool{
        if start{
            self.panel=true;
            self.current=false;
            self.inventory=false;
            self.external.load_rerank();
            self.external.evaluate(jobs);
            return false;
        }
        if jobs.busy(){return false}
        let o=&self.external.report["cases"][0]["outcomes"];
        assert_eq!(o["first"],1,"{}",self.external.error);
        assert_eq!(o["rescoredFirst"],2);
        assert_eq!(o["missing"],1);
        true
    }
    pub fn try_example(&mut self, jobs: &mut Jobs) {
        self.panel = true;
        self.current = false;
        self.inventory=false;
        self.external.load_example();
        self.external.evaluate(jobs);
    }
}

impl External {
    fn replace_input(&mut self, plan:bool, result:Result<String,String>) {
        self.report=J::Null;
        self.error.clear();
        self.case=0;
        self.ranked.clear();
        if plan || self.synthetic {
            self.expected.clear();
            self.plan.clear();
        }
        self.synthetic=false;
        match result {
            Ok(text) if plan => self.plan=text,
            Ok(text) => self.ranked=text,
            Err(error) => self.error=error,
        }
    }
    fn load_example(&mut self) {
        self.synthetic=true;
        self.plan = include_str!("../../examples/validation/plan.json").into();
        self.expected = include_str!("../../examples/validation/plan.sha256")
            .trim()
            .into();
        self.ranked = include_str!("../../examples/validation/ranked.json").into();
    }
    fn load_rerank(&mut self) {
        self.synthetic=true;
        self.plan = include_str!("../../examples/validation/rerank.json").into();
        self.expected = include_str!("../../examples/validation/rerank.sha256").trim().into();
        self.ranked = include_str!("../../examples/validation/rerank-poses.json").into();
    }
    fn load_three(&mut self) {
        self.synthetic=true;
        self.plan = include_str!("../../examples/validation/trio-plan.json").into();
        self.expected = include_str!("../../examples/validation/trio.sha256").trim().into();
        self.ranked = include_str!("../../examples/validation/trio-results.json").into();
    }
    fn evaluate(&mut self, jobs: &mut Jobs) {
        self.error.clear();
        self.report = J::Null;
        jobs.submit(serde_json::json!({"action":"study_panel","plan":self.plan,"expected":self.expected.to_ascii_lowercase(),"ranked":self.ranked}));
    }

    fn show(&mut self, ui: &mut Ui, jobs: &mut Jobs) {
        title(ui, "External pose audit");
        small(ui,"Post-disclosure audit for public or synthetic results. Keep references with the custodian until all predictions have been locked.");
        let mut run = false;
        ui.add_enabled_ui(!jobs.busy(), |ui| {
            ui.horizontal_wrapped(|ui| {
                if ui.button("Try synthetic panel").clicked() {
                    self.load_example();
                    run = true;
                }
                if ui.button("Try synthetic reranking").on_hover_text("Synthetic scores on the same coordinates. No docking.").clicked(){
                    self.load_rerank();
                    run=true;
                }
                if ui.button("Try synthetic three-way comparison").on_hover_text("Synthetic example. Uses supplied scores only.").clicked() {
                    self.load_three();
                    run=true;
                }
                for (plan, label) in [(true, "Open plan…"), (false, "Open ranked results…")] {
                    if ui.add_enabled(plan || (!self.synthetic && !self.plan.is_empty()),egui::Button::new(label)).clicked() {
                        pick(&["json"], 24_000_000, move |app, choice| {
                            app.dashboard.external.replace_input(plan,choice.map(|(_,text)|text));
                        });
                    }
                }
            });
            if self.synthetic {
                ui.strong("Bundled synthetic example   ·   No experimental outcomes");
            } else if !self.plan.is_empty() {
                ui.strong("Imported plan   ·   Independent review pending");
            }
            ui.label(format!(
                "Plan   ·   {} bytes      Ranked results   ·   {} bytes",
                self.plan.len(),
                self.ranked.len()
            ));
            if appearance::entry(
                ui,
                ui.available_width(),
                egui::TextEdit::singleline(&mut self.expected).char_limit(64),
                "Frozen plan SHA-256",
                false,
            )
            .changed()
            {
                self.report = J::Null;
                self.error.clear();
            }
            let valid = !self.plan.is_empty()
                && !self.ranked.is_empty()
                && self.expected.len() == 64
                && self.expected.bytes().all(|b| b.is_ascii_hexdigit());
            if ui
                .add_enabled(valid, egui::Button::new("Evaluate panel"))
                .clicked()
            {
                run = true;
            }
        });
        if run {
            self.evaluate(jobs);
        }
        if jobs.busy() && jobs.action == "study_panel" {
            ui.spinner();
        }
        if !self.error.is_empty() {
            ui.colored_label(appearance::error(ui.visuals().dark_mode), &self.error);
        }
        let report = &self.report;
        if report.is_null() {
            return;
        }
        ui.separator();
        ui.heading(format!(
            "Docking   ·   {} of {} cases met numeric criteria",
            report["recovered"], report["n"]
        ));
        ui.label(format!(
            "{}   ·   {}   ·   {}",
            report["engine"].as_str().unwrap(),
            report["task"].as_str().unwrap(),
            report["chemistry"].as_str().unwrap()
        ));
        if let [lo, hi] = list(&report["familyInterval95"]) {
            ui.label(format!(
                "Family bootstrap   ·   95% interval   {:.1}–{:.1}%",
                num(lo) * 100.,
                num(hi) * 100.
            ));
        } else {
            small(
                ui,
                "Confidence interval withheld for fewer than 10 families.",
            );
        }
        small(ui,"At least two thirds of planned top poses must pass. Missing runs count as failures. Chemical checks and contact sets are supplied by the evaluator. Independent review remains required.");
        ui.label(format!("Any rank   {} / {} cases    ·    Missing runs   {}",report["sampledRecovered"], report["n"], report["missingRuns"]));
        let pair = &report["comparison"];
        let study=&report["study"];
        if study.is_object() {
            show_rankings(ui,study,report);
        } else if pair.is_object() {
            ui.group(|ui| {
                ui.strong(format!("Same poses   ·   Docking {} / {}    →    Reranked {} / {}",
                    report["recovered"],report["n"],pair["alternateRecovered"],report["n"]));
                ui.label(format!("Both {}    ·    Gained {}    ·    Lost {}    ·    Neither {}",
                    pair["both"],pair["gained"],pair["lost"],pair["neither"]));
                ui.label(format!("Change {:+.1} percentage points    ·    {} families    ·    {} failed scoring runs",
                    num(&pair["delta"])*100.,pair["families"],pair["scoringFailures"]));
                if let [lo,hi] = list(&pair["familyDelta95"]) {
                    small(ui,&format!("Paired family bootstrap   ·   95% interval {:+.1} to {:+.1} percentage points",num(lo)*100.,num(hi)*100.));
                } else {small(ui,"Paired interval withheld below ten families.");}
                small(ui,if report["poolMatched"]==true {"Pose pool matches the plan digest. Provenance requires separate verification."}
                    else {"No frozen pool digest. Treat changes as descriptive only."});
                small(ui,"Each case needs passes in at least two thirds of planned runs. A failed score withholds that entire reranking and counts against its success rate.");
            });
        }
        ui.collapsing("Pose pool SHA-256",|ui| {
            ui.label(egui::RichText::new(raw(&report["poolSHA256"])).monospace());
            if study.is_object() {
                for key in ["designSHA256","scoresSHA256"] {
                    ui.label(key);
                    ui.label(egui::RichText::new(raw(&study["receipt"][key])).monospace());
                }
            } else {
                small(ui,"Freeze the baseline digest before supplying alternative scores. It excludes alternateScore and alternateFailure.");
            }
        });
        let cases = list(&report["cases"]);
        if cases.len() > 1 {
            let mut number = self.case + 1;
            ui.add(egui::Slider::new(&mut number, 1..=cases.len()).text("Case"));
            self.case = number - 1;
        }
        let case = &cases[self.case];
        ui.strong(case["id"].as_str().unwrap());
        let o=&case["outcomes"];
        ui.label(format!("Top rank {} / {}    ·    Any rank {} / {}",o["first"],o["planned"],o["anyRank"],o["planned"]));
        small(ui,&format!("Only lower ranks {}    ·    No returned pass {}    ·    Missing {}",o["lowerOnly"],o["noReturnedPass"],o["missing"]));
        small(ui,"Any-rank successes set the reranking ceiling on these returned poses. An absent pass cannot diagnose the search alone.");
        if report["chemistry"]=="covalent"{
            ui.label(format!("Fixed atoms excluded {}   ·   Free atoms {}",case["excludedAtoms"],case["evaluatedAtoms"]));
            small(ui,if case["evidenceDeclared"]==true{"Product hashes supplied. Independent review pending."}else{"Legacy inputs without product evidence · geometry only, covalent validation withheld."});
        }
        if study.is_object() {
            for run in list(&case["runs"]) {
                ui.strong(format!("Seed {}",run["seed"]));
                if run["missing"]==true { ui.label("Missing from all rankings"); continue; }
                for key in ["docking","minimization","trajectory"] {
                    let choice=&run["rankings"][key];
                    if let Some(failures)=choice["failures"].as_array().filter(|a|!a.is_empty()) {
                        for f in failures {
                            ui.label(format!("{key} withheld   ·   rank {}   ·   {}",f["rank"],raw(&f["reason"])));
                        }
                        continue;
                    }
                    let pose=if key=="docking" {&run["leader"]} else {&choice["selected"]};
                    let why=list(&pose["failedChecks"]).iter().map(raw).collect::<Vec<_>>().join(", ");
                    ui.label(format!("{key}   ·   rank {}   ·   {:.2} Å   ·   {}{}",
                        pose["rank"],num(&pose["rmsd"]),if why.is_empty(){"Pass"}else{&why},
                        if choice["tied"]==true {"   ·   tied"} else {""}));
                }
            }
        } else if report["rescore"].is_object(){
            ui.label(format!("{}   ·   {} / {} after reranking   ·   {} tied", report["rescore"]["method"].as_str().unwrap_or("Second method"),o["rescoredFirst"],o["planned"],o["ties"]));
            small(ui,"Same coordinates. Ties retain original order.");
            ui.collapsing("Rank choices and failed checks", |ui| {
                for run in list(&case["runs"]) {
                    if run["missing"] == true { ui.label(format!("Seed {}   ·   Missing",run["seed"])); continue; }
                    let failed = |pose:&J| list(&pose["failedChecks"]).iter().map(raw).collect::<Vec<_>>().join(", ");
                    ui.label(format!("Seed {}   ·   {} returned   ·   Original rank 1   {}",
                        run["seed"],run["returned"],failed(&run["leader"])));
                    if run["scoringFailures"].is_array() {
                        for f in list(&run["scoringFailures"]) {
                            ui.label(format!("Reranking withheld   ·   Rank {}   ·   {}", f["rank"],raw(&f["reason"])));
                        }
                    } else {
                        ui.label(format!("Reranked choice   ·   Rank {}   {}",
                            run["rescoredRank"],failed(&run["alternate"])));
                    }
                }
            });
        }
        let rows = list(&case["runs"])
            .iter()
            .map(|r| {
                if r["missing"] == true {
                    return vec![
                        r["seed"].to_string(),
                        "Missing".into(),
                        "—".into(),
                        "—".into(),
                        "—".into(),
                        "—".into(),
                    ];
                }
                let p = &r["leader"];
                let verdict = if r["passed"] == true {
                    "Pass"
                } else if r["anyPassed"] == true {
                    "Lower rank only"
                } else {
                    "Miss"
                };
                vec![
                    r["seed"].to_string(),
                    verdict.into(),
                    format!("{:.3}", num(&p["rmsd"])),
                    format!("{:.3}", num(&r["best"])),
                    format!("{:.0}%", 100. * num(&p["recall"])),
                    p["clashes"].to_string(),
                ]
            })
            .collect::<Vec<_>>();
        table::show(
            ui,
            "panel-trials",
            &[
                "Seed",
                "Outcome",
                "Top · Å",
                "Best · Å",
                "Recall",
                "Clashes",
            ],
            &rows,
            None,
        );
        if ui.button("Save panel report…").clicked() {
            jobs.status = save(
                "external-audit.json",
                &crate::provenance::export(report),
            );
        }
    }
}

#[cfg(test)]
#[test]
fn failed_panel_import_clears_stale_results() {
    let mut panel=External::default();
    panel.load_three();
    assert!(panel.synthetic);
    panel.replace_input(true,Ok("plan".into()));
    assert!(!panel.synthetic && panel.expected.is_empty() && panel.ranked.is_empty());
    panel.replace_input(false,Ok("ranked".into()));
    panel.report=serde_json::json!({"n":1});
    panel.replace_input(false,Err("Unreadable".into()));
    assert!(panel.report.is_null() && panel.ranked.is_empty());
    assert_eq!(panel.plan,"plan");
    panel.load_rerank();
    panel.replace_input(true,Err("Unreadable".into()));
    assert!(!panel.synthetic && panel.plan.is_empty() && panel.ranked.is_empty());
}

fn show_rankings(ui:&mut Ui, study:&J, report:&J) {
    ui.group(|ui| {
        ui.heading("Three rankings of the original poses");
        ui.label("Checksums match. Independent custody and timing remain unverified.");
        for (name,key) in [("Minimization","minimization"),("Trajectory","trajectory")] {
            let s=&study["summary"][key];
            ui.strong(format!("{name}   ·   {} / {} cases",s["recovered"],report["n"]));
            small(ui, &format!("{} failed scoring runs   ·   {} tied selections",s["failedSeeds"],s["ties"]));
        }
        for x in list(&study["contrasts"]) {
            ui.separator();
            ui.strong(format!("{}   ·   {} minus {}",
                if x["primary"]==true {"Primary"}else{"Exploratory"},raw(&x["candidate"]),raw(&x["baseline"])));
            ui.label(format!("{:+.1} percentage points   ·   {} gained   ·   {} lost   ·   {} both   ·   {} neither",
                num(&x["delta"])*100.,x["gained"],x["lost"],x["both"],x["neither"]));
            if let [a,b]=list(&x["familyDelta95"]) {
                small(ui,&format!("Paired family interval   ·   {:+.1} to {:+.1} percentage points",100.*num(a),100.*num(b)));
            } else { small(ui,"Interval withheld below ten families."); }
        }
        small(ui,"Ties retain original order. One failed score forfeits that method’s seed. No simulation is run here. These comparisons cannot establish affinity.");
    });
}
