//! Page history holds destination IDs only. Never reopen a file or repeat an action.
use super::*;
pub(crate) const QUICK: &[(usize, &str)] = &[
    (40, "BBB comparison  ·  False positives and recall"),
    (41, "Series study  ·  My Projects"),
    (42, "Studies and saved poses  ·  My Projects"),
    (43, "Measurements  ·  My Projects"),
    (44, "Local studies  ·  Solvent MD"),
    (45, "Linked batches  ·  Current docking pose"),
    (46, "Evidence  ·  Current solvent batch"),
    (47, "BBB forms  ·  My Projects"),
    (48, "Compare in 3D  ·  Solvent MD"),
    (49, "BBB lab exercise  ·  Validation"),
    (50, "Inspect β5 copies  ·  8P0T adduct"),
    (51, "Custom docking  ·  Choose protein or resume setup"),
    (52, "ChEMBL exposure  ·  Brain and plasma"),
    (53, "ZINC-22 learning  ·  BBB comparison"),
    (54, "Endpoint guide  ·  BBB evidence"),
    (55, "Compare assays  ·  BBB evidence"),
    (56, "Assay worksheet  ·  BBB evidence"),
    (57, "Model errors  ·  BBB evidence"),
    (58, "Research overview  ·  My Projects"),
];

fn aliases(id: usize) -> &'static str {
    match id {
        0 => "vina receptor docking box new dock study",
        1 => "molecule open mol sdf",
        2 => "descriptors lipophilicity molecular weight",
        3 => "reaction yield worksheet",
        4 => "structure activity potency",
        5 => "blood brain barrier predict permeability logd",
        6 => "science confidence validation data",
        9 => "binding interactions contacts residues",
        10 => "reopen docking archive saved studies",
        13 => "md molecular dynamics simulation trajectory",
        14 => "my projects compounds registry",
        40 => "bbb benchmark compare errors specificity sensitivity precision",
        41 => "receptor ensemble campaign starting conformers series",
        42 => "archives poses docking evidence project",
        43 => "assays experimental observations",
        44 => "md local history saved batches molecular dynamics",
        45 => "docking md solvent links evidence pose",
        46 => "md diagnostics evidence",
        47 => "ionization protonation charge",
        48 => "trajectory replay dynamics compare md",
        49 => "training invented bbb example",
        50 => "beta5 beta 5 b5 proteasome subunit",
        51 => "new docking study receptor site",
        52 => "bbb bpr k(p,uu,brain) kpuu kp uu brain exposure unbound partition rat mouse total",
        58 => "compare analogues matched states workspace overview project evidence",
        57 => "bbb errors paired false positives deferrals recall coverage",
        56 => "bbb csv permeability replicate worksheet efflux ratios papp",
        55 => "bbb compare assays pampa efflux mdr1 pgp bcrp permeability bounds retests",
        54 => "perfusion transport efflux kp passive pampa permeability unbound brain guide",
        53 => "zinc22 representation learning fingerprint encoder neural model",
        _ => "",
    }
}
pub(crate) fn matches(id: usize, name: &str, query: &str) -> bool {
    let words = format!("{} {}", name.to_lowercase(), aliases(id));
    query.split_whitespace().all(|word| words.contains(word))
}

#[derive(Default)]
pub(crate) struct History {
    visits: Vec<usize>,
    cursor: usize,
}
impl History {
    pub(crate) fn visit(&mut self, page: usize) {
        if self.visits.get(self.cursor) == Some(&page) {
            return;
        }
        self.visits.truncate(self.cursor + 1);
        self.visits.push(page);
        if self.visits.len() > 32 {
            self.visits.remove(0);
        }
        self.cursor = self.visits.len() - 1;
    }
    pub(crate) fn peek(&self, forward: bool) -> Option<usize> {
        self.visits
            .get(if forward {
                self.cursor + 1
            } else {
                self.cursor.checked_sub(1)?
            })
            .copied()
    }
    pub(crate) fn go(&mut self, forward: bool) -> Option<usize> {
        let target = self.peek(forward)?;
        if forward {
            self.cursor += 1
        } else {
            self.cursor -= 1
        }
        Some(target)
    }
}
impl App {
    pub(crate) fn record_view(&mut self) {
        let page = match self.tab {
            0 if self.binding_page() => 9,
            8 => 13,
            9 => 200 + self.projects.current_page(),
            6 if self.dashboard.inventory => 100 + self.dashboard.evidence.location(),
            other => other,
        };
        self.shell.history.visit(page);
    }

    pub(crate) fn navigate_history(&mut self, forward: bool) {
        if let Some(id) = self.shell.history.go(forward) {
            if (100..200).contains(&id) {
                self.dashboard.open_evidence();
                self.dashboard.evidence.restore_location(id-100);
                self.destination(6);
            } else if id >= 200 {
                self.projects.jump(id-200);
                self.destination(14);
            } else if id==6 {
                self.dashboard.inventory=false;
                self.destination(6);
            } else if id == 9 && self.disabled_reason(id).is_some() {
                self.destination(0);
            } else {
                self.destination(id);
            }
        }
    }

    pub(crate) fn can_jump(&self, id: usize) -> bool {
        match id {
            41 | 42 | 43 | 47 | 58 => self.projects.supports_jump(),
            50 | 51 => {
                !self.jobs.busy()
                    && !self.study.preview.active()
                    && (id == 50 || jobs::extended_reader())
            }
            44 => jobs::extended_reader() && self.motion.solvent.available(),
            45 => {
                jobs::extended_reader()
                    && self.system == 4
                    && self.study.page == 4
                    && !self.jobs.busy()
                    && !self.motion.refine.in_progress()
                    && !self.study.preview.active()
                    && self.motion.solvent.can_filter(&self.jobs.custom, self.pose)
            }
            46 | 48 => jobs::extended_reader() && self.motion.solvent.can_show_result(id == 48),
            _ => true,
        }
    }
    pub(crate) fn jump(&mut self, id: usize) {
        if !self.can_jump(id) {
            return;
        }
        match id {
            50 | 51 => {
                self.destination(0);
                let system = if id == 50 { 3 } else { 4 };
                if self.system != system {
                    self.system = system;
                    self.changed_docking_system();
                }
                if id == 50 {
                    self.site = 0;
                    self.pocket.active = false;
                }
                self.inspector = true;
            }
            40 | 49 | 52 | 53 | 54 | 55 | 56 | 57 => {
                self.dashboard.open_evidence();
                if matches!(id, 55 | 56) {
                    self.dashboard.evidence.open_assays(id == 56);
                } else {
                    self.dashboard.evidence.page = match id { 40 => 7, 52 => 8, 53 => 9, 54 => 10, 57 => 12, _ => 6 };
                }
                self.destination(6);
            }
            41 | 42 | 43 | 47 | 58 => {
                self.projects.jump(match id {
                    41 => 8,
                    58 => 9,
                    42 => 2,
                    43 => 3,
                    _ => 7,
                });
                self.destination(14);
            }
            44 | 45 | 46 | 48 => {
                if id == 45 {
                    self.motion
                        .solvent
                        .filter_pose(&self.jobs.custom, self.pose);
                    self.shell.close_left();
                    return;
                }
                if id == 44 {
                    self.motion.solvent.open_local();
                } else {
                    self.motion.solvent.show_result(id == 48);
                }
                self.motion.page = 5;
                self.destination(13);
            }
            _ => (),
        }
    }
}

#[test]
fn history_is_bounded_and_never_replays_actions() {
    let mut h = History::default();
    for _ in 0..5 {
        h.visit(0);
    }
    assert_eq!(h.go(false), None);
    h.visit(13);
    h.visit(14);
    assert_eq!(h.go(false), Some(13));
    h.visit(13);
    assert_eq!(h.go(true), Some(14));
    assert_eq!(h.go(false), Some(13));
    h.visit(5);
    assert_eq!(h.go(true), None);
    for i in 0..100 {
        h.visit(i % 8);
    }
    assert_eq!(h.visits.len(), 32);
    assert_eq!(h.go(false), Some(2));
}
#[test]
fn task_search_handles_aliases_and_word_order() {
    for (id, q) in [
        (40, "false positives"),
        (41, "ensemble"),
        (42, "saved pose"),
        (44, "md history"),
        (45, "md linked"),
        (46, "diagnostics"),
        (48, "3d compare"),
        (52, "brain exposure"),
        (52, "chembl kpuu"),
        (52, "k(p,uu,brain)"),
        (52, "bpr"),
        (53, "zinc22 representation"),
        (54, "bbb perfusion"),
        (54, "pampa guide"),
        (55, "efflux retests"),
        (56, "csv papp"),
        (57, "bbb errors"),
        (58, "compare analogues"),
    ] {
        let name = QUICK.iter().find(|p| p.0 == id).unwrap().1;
        assert!(matches(id, name, q));
        assert!(!matches(id, name, "unrelated"));
    }
}
