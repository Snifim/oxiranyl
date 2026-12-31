//! Reading the guide never starts a job. Example actions require explicit selection.
use super::*;
const TOPICS: &[(&str,&[&str])] = &[
    ("Research workspace",&[
        "Projects opens saved work. Switch project preserves the open record until you choose Open. Saved Studies and recovery copies are separate from project snapshots.",
        "Drop a molecule or choose Open structure… (⌘O on Mac, Ctrl+O elsewhere). Use UTF-8 up to 8 MiB. The basic reader supports V2000 MOL and SDF. The extended reader adds V3000 and CDXML.",
        "Molecules shares one record between Structure and Properties. Use ⌘E to preview the named result export. ADME uses the current Workspace record. Use project selection loads the selected state only after confirmation. Open SAR uses a chosen measurement or the only observation for that state. Choose a reference explicitly for multiple observations or another state. Request optional calculations explicitly.",
        "Docking → Contacts keeps the same pose. Docking pose cloud shows pose overlap, colored by local mean Vina score. It has no time axis. Experimental density uses separate controls.",
        "Dynamics → Prepare sets up a system. Runs lists local batches. Analyze inspects results or imported coordinates. Use ⌘K → Elastic modes for a structural model without elapsed time.",
        "Projects → Studies → Check study links rechecks a saved summary. Resume requires the original checkpoint. Descriptive replicate comparisons need complete diagnostics and distinct seeds for each temperature. Equilibration still needs scientific review.",
        "A current run must retain its scheduled NVT and NPT readings. An incomplete older result stays readable. Production readings cannot replace missing preparation evidence.",
    ]),
    ("Navigation",&[
        "Use Help or F1 for the current task. Escape closes the guide. A rounded group switches views. Use Tab to focus a view, then the left and right arrows to select its neighbors. If space is limited, the same views appear in a menu.",
        "Hover at the left or right edge to reveal a hidden panel. Pin keeps it visible. Use ⌘1 and ⌘2 to toggle panels or ⌘K to find commands. Use − and + below Guide for text size. Drag the inspector edge to resize it.",
    ]),
    ("Void search",&[
        "Voids are empty regions in a 2 Å grid. Rank depends on orientation, missing atoms and retained chains. A clear center alone cannot identify a binding site.",
        "An original heavy atom closer than 3.25 Å blocks use, even on an excluded chain. Retained and original clearances can have different nearest atoms. Verify the entire box.",
        "The projected cross is the original center. Circles mark waters, squares mark other obstructions and a diamond marks the nearby alternative. Rotate to inspect depth. Clear marker restores box handles.",
        "A nearby point is a comparison only. Water occupancy cannot establish displacement or conservation. The original hold remains. Files → Check comparison rechecks the saved evidence against this structure.",
        "Protein previews stay available on Site for the same selection. A proposal must be reviewed there before use.",
    ]),
    ("Select a region",&[
        "Drop one PDB or mmCIF in an empty New study. For a saved study use Open saved study. Retain the chains needed for the biological interface.",
        "In Find region, try ATP pocket, active site, a site ID or sites to browse file annotations. Review the source and chain before selecting a member. Author and software labels describe origin only. Confirm the biological role separately.",
        "If the mmCIF contains direct SIFTS residue mappings, Load UniProt features accepts a matching local UniProtKB JSON entry. Only exact supported features are listed. Reopen the file to restore these session hints. Review the evidence codes and coverage.",
        "In Site, search by subunit (β5), chain:A, MET318, A:318, A:310–325 or component code. Match the author chain and assembly to your experiment. Browse residues to narrow a chain. A proposed residue starts at Cα. Pick a named atom in its menu and inspect the box in 3D. Apply center commits it. Cancel restores the previous choice.",
        "Review Thr OG1 shows a proposed oxygen position. Verify the mature N-terminus, gaps and biological assembly. Choose Apply center only after checking the chain and coordinates.",
        "The center of a residue uses Cα. The surface is an interpolated envelope with no unique atom identity. Use a labeled anchor to place the box. Verify the box size.",
    ]),
    ("Published references",&[
        "SAR shows reported assays and their conditions. Open project SAR switches to your own registered states and observations. Check target, construct, endpoint, units and qualifiers before comparing.",
        "Optional regression opens a separate tool. Its estimates are distinct from the published measurements. Check the called fraction and the error on called records together.",
    ]),
    ("Assay readiness",&[
        "Projects → SAR. Choose a reference observation to match the target and assay conditions. A countertarget adds a second IC₅₀ for each compatible pair. Open Review observations to check exclusions.",
        "Before exclusions counts primary records, exact measurements and registered states. The graph count groups matching connectivity without stereochemistry. Different states can share a graph. Source labels cannot establish replication.",
        "Ranges summarize labeled observations without pooling. A reported value can already summarize several measurements. Limits bound a ratio and stay out of point estimates and activity cliffs.",
    ]),
    ("Research overview",&[
        "Choose My Projects and a state. Review measured observations separately from saved predictions and simulation evidence. A saved MD record contains diagnostic traces. Keep the local trajectory for playback.",
        "Plan a series using matched assays, exact chemical states and reviewed receptor settings. Record exclusions before interpreting results.",
        "In My Projects, choose Open next to an existing project. If a project is active, choose Switch project first. Guide → Examples → SAR practice creates a separate fictional series. Choose Compare series, then pick a point. Use this state opens its registry entry.",
        "Measurements can describe one state or the whole compound. Include the material, assay, species, construct, conditions, time and source. SAR lists exclusions and compares exact compatible observations.",
        "Choose a registered compound in My Projects and use Dock in saved pocket to review another ligand at the same receptor and box. For a new structure, search annotated chain names and pick a bound component or a residue in Site.",
        "Ionization shows a one-site scenario from your own inputs. BBB forms compares saved predictions and separates similarity from overlap. Export research report includes the entire project. Keep the portable snapshot for recovery.",
        "My Projects → Create project keeps your molecular records, measured rows and portable docking archives together. Open a saved pose in Studies and use Linked batches to return to solvent results. Project & history exports a snapshot or restores a revision.",
    ]),
    ("What counts as evidence?",&[
        "First check the site, then whether any returned pose recovers the reference, then the top-ranked pose. Repeated searches on one complex are dependent. Scores cannot establish affinity.",
        "Validation → Compare site localization uses the first eligible prediction for each method. Enter precomputed centroid distances and minimum signed box margins in Å from one common reference frame. A negative margin means at least one heavy atom lies outside the box. Save a roster before scoring. Session locking cannot prove prospective blinding.",
        "The saved nearby comparison recovered 0 of 4 comparable sites in both arms. Two lacked usable centers. Two missed. None of these familiar development pairs can serve as independent validation.",
        "Fragments compares poses. Flexibility exaggerates a mode. Refine can show geometric edits. Solvent MD uses an explicit prepared starting pose. A saved simulation can be complete while diagnostic evidence remains incomplete.",
    ]),
    ("Save and recover",&[
        "Saved Studies → Save copy keeps a local snapshot. Resume checks the molecule, record, selected atom and any study before replacing your view. Use Cancel to keep the current session. Export a separate archive for long-term storage.",
        "Use the sidebar or ⌘K to export the current study, worksheet, properties or BBB record. Check the source and file type before choosing a location. In Dynamics, export inside the active study.",
    ]),
    ("Structure Library",&[
        "Structure Library starts offline. For public queries only, uncheck Offline, review the recipients and confirm the search. Try 4HHB or EMD-1003, select a record, then Preview or Download. Save record stores metadata only. Use My Library for offline files.",
    ]),
    ("Create a study on Mac",&[
        "Docking → Custom study. Open a model or use Guide → Examples → Synthetic peptide in an empty setup. Keep or exclude each chain, then apply the selection. For complete standard chains, choose each histidine state, prepare the receptor and check the assumptions before accepting. You can also import a reviewed rigid PDBQT. In Site, choose a chain to preview it. Search for a residue or component and choose Apply center. The full receptor stays loaded. Check the chain, box size and position. Review preparation, seeds and limits before running. Save the study before starting over. Open Validation → Current study for recurrence and reference ranks. Scores are exploratory.",
        "Review a residue and choose Apply center, then choose a specific atom if needed. Fit side to selection adds padding on each face. Drag an amber corner for manual sizing. Save box keeps coordinates for the same file and model. Verify the site and authorize the search separately.",
        "Generate 3D checks specified stereo and tries up to three embedding starts. Select Source XY to inspect flat input after a failure. The coordinate table follows the selected view. Inspection ZIP keeps the original source.",
    ]),
    ("Whole-complex refinement on Mac",&[
        "Docking → Refine pose opens a copy of the selected noncovalent pose. For imatinib use 1IEP dynamics… → Open prepared complex. Authorize Release & relax, choose End and run Short MD. Select a residue to track a specific pair. Explore geometric contacts or match an independently reviewed AMBER pair. Use Guide → Examples → Helix + ligand for a fully synthetic demonstration. Choose the mobile region and drag the gold ligand. Minimize, play recorded iterations, then Release & relax. Only a converged, released result enables short MD. Use End before editing and save branches before switching.",
        "Review → Add reviewed state to ensemble stages up to four separately reviewed receptors. Verify the common frame, then Dock ensemble. Save each study independently. No score is transferred to a moved pose.",
        "Validation → CP-17 → Inspect the X5C discrepancy explains the chemistry hold. External panel compares top and lower ranks on the same returned poses.",
    ]),
    ("Dynamics on Mac",&[
        "Under Prepare, choose a setup tool. Under Analyze, choose Batch results to review saved runs. Use Batch view for Summary, Evidence, Contacts, Motion or Compare in 3D. Inspector needs a selected residue.",
        "Dynamics → Prepare → Solvent MD → Choose saved study… opens Saved Studies. Open a mapped Mac study JSON or use Return to open study. Select an original pose. Linked batches filters Local studies to that exact archive and pose.",
        "Solvent MD → Evidence shows the docking source, planned temperature and seed pairs, partial runs and warnings. Keep the study files with the exported index. Validation includes the review protocol.",
        "Docking → Send to Dynamics copies the selected pose. Use a complete single chain and one noncovalent ligand. Review the drawn protonation and each histidine, then Prepare complex. Check the atom types, charges and any warnings before authorizing a batch. The original pose stays unchanged.",
        "Solvent MD → Mac compute compares the CPU and available GPU on a synthetic helix. Choose Use Automatic to select the fastest passing device for a new batch. Set Pause after to limit a session. Resuming keeps the original device.",
        "Solvent MD → Atom analysis compares one residue across two runs. Pick a gain or loss to pin the preceding sample. Dihedrals follows four bonded atoms. Residue motion uses the local N–CA–C frame to follow side chains and polar hydrogens.",
        "View vectors in 3D draws arrows from the pinned reference to the displayed frame. Toggle Polar H or select a hydrogen. Pick torsion accepts four bonded atoms in order. All views use the saved solute coordinates.",
        "Solvent MD → Motion → Ligand motion separates heavy-atom centroid translation, net best-fit rotation and residual deformation. Pick two runs. Enter a sample and choose Pin current sample, then step forward. Each run uses its own reference.",
        "Choose View sample in 3D. Original, Centered and Best fit move the violet reference only. The recorded pose stays in the protein frame. Follow ligand moves the camera. Use Fit both to judge displacement in context.",
        "Docking → Ligand strain and torsions measures an isolated ligand. Pick an axis to scan, then drag across the plot. Compare contacts has Cation–π and Mixed filters. Solvent MD → Summary links back to a matching loaded archive.",
        "Atom analysis → Pin sample, advance one frame, then Freeze partners. The two middle rows move one partner while holding the other at the reference. They are coordinate substitutions only.",
        "Find (⌘K) opens tasks by name. Try custom docking, saved poses, BBB comparison, or MD history. Back and Forward revisit pages without reopening files.",
        "Dynamics → Analyze → Contacts shows the spread across complete runs for each residue. Compare matched seeds at two temperatures. Check diagnostics and pending runs first.",
        "Docking → Validation → Current study separates recovery at the top rank from recovery in lower ranks when a reference is available. A recovery score cannot establish binding affinity.",
        "Dynamics → Runs reopens a saved batch. Select a Summary row for temperature and density checks. A short run cannot establish equilibrium. Motion → Fragments & RMSF shows fragment RMSD from the input pose and atomic fluctuations about each atom’s mean.",
        "New batch uses 1 fs by default. Switching to 2 fs keeps preset durations and sample times. The experimental 4 fs option changes solute hydrogen masses and requires separate consent. Compare against 1 fs before interpreting changes.",
        "Contacts outlines the highest occupancy in each run. Sort by temperature and seed, then click a residue name to inspect it across runs. Select a sample on the strip or plots. View sample in 3D opens that exact snapshot. Focus contact zooms into the nearest recorded pair.",
        "In Compare in 3D, use Fit both for a shared scale or Follow ligand to center each ligand. Overlay A/B adds the other pose in teal. Input pose shows violet carbons. Centroid trail and Analysis → Migration track the ligand center after protein fitting. Periodic images can cause apparent jumps.",
        "In Contacts, search for MET 318 by number. Select H geometry and use First switch or click a timeline. In Compare in 3D, choose Pairs to follow a specific hydrogen or pin the nearest pair. Cyan marks qualifying H geometry, rose marks a nearest contact, and violet marks a pin. Click Analysis to compare distances and angles, then click a trace to open a saved sample.",
        "Save your current result, then choose Guide → Examples → Water replay · 350 K. Step from frame 32 to 33 with the right arrow and jump to 48. Violet dashes mark the frames that meet the geometric criteria. Teal H1 and amber H2 stay on the same water. Use H bonds on other trajectories with qualifying contacts.",
        "In Dynamics → Analyze → Fragments, open CP-17 and choose Trp 1 or Trp 2. Turn on Reference. The mapped comparison covers 44 atoms. Select Use current as baseline and Overlay to keep a violet copy of a pose. Click the plot to change frames. Three independent search results have no time axis. Use Current study to inspect your own saved poses.",
        "Elastic modes show a scaled spring motion. Dynamics → Analyze → Trajectories reads ordered PDB models and replays MD records. Review the water demo under Guide → Examples. Prepared AMBER inputs require a matching topology and coordinates. Short vacuum checks cannot establish binding or equilibrium. Save JSON before switching results. Trace CSV includes selected atom IDs.",
    ]),
    ("Blood–brain barrier",&[
        "Validation → Data & evidence → BBB lab exercise uses invented scores. Select a count to inspect a decision, then copy a practice matrix or export just the exercise.",
        "ADME → Reliability → Research and logD separates distribution at pH 7.4 from the historical class. Validation → Data & evidence compares six development rules, logD controls and study limits. The 0.91 score cannot support a negative decision.",
        "In ADME, open a public or synthetic molecule and select the record. Choose optional evidence before Predict BBB. Only the 0.24 classifier runs by default. The research candidate, transporter and exposure estimates and measured neighbors answer separate questions. Training overlap limits interpretation. Scores are exploratory. Withheld means no call.",
        "Performance identifies your candidate score range. The tick is its mean and the bar shows how often those records carried a BBB+ label. Expand Calls, deferrals and denominators to compare all eligible cases with the cases that received calls.",
    ]),
    ("Layer colors",&[
        "Docking → Layers. Pick opens the color picker. Hex accepts six digits such as #398A82. Apply commits a typed value. Choose Reset this layer from the color menu to clear a custom value or preset. Opacity remains independent.",
        "Molecules → 3D colors changes ligand carbon. In Structure Library choose Custom and use the swatch or hex field. Reset color restores By chain.",
        "Ribbons and tubes share one backbone color. Choose Original for segment colors. Reset colors keeps opacity. Lighting and shading affect the displayed color. Cut faces remain gray.",
        "Carbon can change color. Other elements, comparison poses, contact marks and quantitative bond colors keep their own colors. Choose a carbon shade distinct from the elements and the background.",
    ]),
    ("Read the molecular viewer",&[
        "Ribbons are the initial protein view. Layers can add pocket wires or a translucent surface. Contact atom labels follow the selected comparison. Ligand only hides receptor annotations until you return to a protein view.",
        "In Molecular Workspace, select an atom for its available hybridization and charge. Two or three lanes show double or triple bonds. A solid and a dashed lane mark aromatic bonds. Thin links in older docking studies show connectivity only.",
        "The imatinib example compares repeated searches with a crystal pose. MMFF94 stretch is an isolated bond term. A substitution preview shows a separate optimization. Neither is a binding energy.",
    ]),
    ("Compare poses",&[
        "Choose Wireframe or Layers → Surface + wire. Pocket wires can also be combined with Ribbons or Both. Adjust each opacity separately. Select a contact to emphasize residue bonds.",
        "Compare contacts uses rose bonds for A and cyan for B. Atom colors show elements. Each row starts with the closest pair per pose. Use the pair arrows or Draw all pairs. Several nearby atoms can describe the same contact. Conserved means the same atom pairs. Shifted means the same residue and class with changed pairs. Gained and Lost refer to B.",
        "Choose an interaction filter, then By residue to inspect a single group. Clear Show lines to hide the guides. Counts can include correlated pairs and cannot measure affinity. Layers offers separate color choices and a Sticks option in Wire settings.",
        "H geometry shows donor direction, hydrogen source, distances and angle. Modeled hydrogens are estimates. Meeting the limits does not establish a bond.",
        "On the Box step, Include exact inputs keeps unencrypted source and prepared files with the study. Reopen a portable record to verify and review it again. Regroup saved poses changes families without starting a search.",
    ]),
    ("Edit a molecule",&[
        "Click an atom in the Workspace coordinate view. Choose an element, then Preview. Replay shows the isolated molecule relaxing. Apply as copy uses the final frame. Relaxation steps have no elapsed physical time. New study results can be compared with Set reference pose.",
    ]),
    ("Reaction worksheet",&[
        "Choose Stoichiometry → Try practice worksheet to load a synthetic example. Undo restores the previous sheet. You can also drop a worksheet JSON file directly onto Stoichiometry.",
        "Fill blank equivalents uses reactant coefficients and the reference ratio. Reconcile accepts active mole amounts, gross masses or volumes. Active stock molarity already includes assay.",
        "In Stoichiometry, open a structured reaction or paste Reaction SMILES. Review each group and append it. In Plan, choose a reference reactant, set its mmol and fill blank equivalents. Confirm the roles, coefficients, desired product and material details. Reconcile uses measured amounts and units instead.",
        "For the practice worksheet in Reconcile, enter 1.5 mmol for #1 and 1200 µmol for #2. Review the equation. In #3, enter 85 in Isolated mg and 100 in Assay % to see 80.40% yield. This example assumes 100% assay. Leave unknown assay values blank in other worksheets.",
        "Expand Source and annotations to review linked arrow text. Verify every suggestion. Save worksheet keeps inputs and history. Export CSV gives a report of every step.",
    ]),
    ("Inspect a binding pocket",&[
        "Analysis shows the Vina plot. On smaller screens open Scores for the plot and pose list. Each row identifies a pose even when scores tie. Scores cannot establish affinity.",
        "The row count includes hidden entries inside the radius and enabled layers. Nearest labels shows up to three ordinary labels in small views or eight in larger views. Pins, occlusion and available space can change the number drawn.",
        "Repeated searches on one complex do not measure performance across proteins.",
        "Use Actions for pose refinement or Dynamics on compact displays. Pinning, changing layers and camera controls do not change a stored pose.",
        "Drag to rotate, right-drag to pan and pinch to zoom. Assembly shows the complete model. Reset view returns to the pocket and keeps both opacities.",
        "Layers opens in the right inspector. Scroll over the model to zoom in Whole, move the front plane in Cutaway or change width in Slice. Shift-scroll moves the slice. Option-scroll zooms in any mode. A shaded cut face shows where the front plane meets the protein envelope.",
        "Hide all residues clears markers, labels and measurements from view. Show residues restores them. Ligand only also hides the protein. Choose Pinned to see just the residues you pin.",
        "Pin a residue for more markers. Measure offers Pin, Distance and Angle. Changing modes clears picked atoms. Choosing the active mode keeps them.",
        "Contacts uses nearest heavy atoms. The distance filter uses the smaller of 4 Å and the display radius. Nearest labels limits clutter while pins retain individual residues. Proximity alone cannot establish a bond. Click a residue to center it. Pin markers and name the pocket to save a selection. For angles, pick the vertex second.",
        "CP-17 edits load saved searches. Carfilzomib distance guides use the reacted positions in CP-17. Choose the experimental study to inspect its deposited bonds.",
    ]),
    ("Work with your own files",&[
        "Use Open structure… in Molecular Workspace for V2000 or V3000 MOL/SDF and expanded CDXML on Mac. Verify the filename and record. Choose Generate 3D for a separate preview of a flat drawing. Use Properties for descriptors, or Stoichiometry to review a reaction and export CSV. New study accepts fitted atomic models and a reviewed rigid receptor for docking.",
        "Use the layout icon beside the sidebar button to switch between Compact, Expanded and Hidden or restore the default layout. Drag panel edges to resize. Click a table heading to sort. Click a third time for source order. Analysis opens the lower plots in supported views.",
        "On Mac, choose Oxiranyl → Settings… for System, Light or Dark appearance. In Stoichiometry, File → Open… accepts worksheet JSON. In Molecular Workspace it accepts MOL, SDF or CDXML. The installer includes offline file inspection and RDKit properties.",
    ]),
    ("Presentation and recovery",&[
        "Use ⇧⌘P for presentation, Esc to return and ⇧⌘E to export a PNG of the viewer. Select Focus cloud to dim the protein temporarily. Selecting a residue centers it without resetting rotation.",
        "Saved Studies (⌘J) contains up to six local recovery copies. Resume loads a copy and clears any earlier approvals. Autosave can be turned off there. Export JSON separately for a permanent record.",
        "Use Switch study to change examples. In custom Results, open Run details and comparison to check a second Vina file. Save your results before closing. See Validation for the limits of each control.",
    ]),
];
impl App {
    pub(crate) fn task_help(&mut self, focus: Option<egui::Id>) {
        if self.guide { return; }
        self.guide_return = focus;
        self.guide_query.clear();
        self.guide_examples = false;
        self.guide_fresh = true;
        self.guide = true;
    }
}

fn relevant(tab:usize)->&'static str {
    match tab {
        0=>"Select a region",1|2=>"Edit a molecule",3=>"Reaction worksheet",
        4=>"Published references",9=>"Research overview",5=>"Blood–brain barrier",6=>"What counts as evidence?",
        8=>"Dynamics on Mac", 10=>"Inspect a binding pocket",11=>"Create a study on Mac",_=>"Navigation"
    }
}
fn matches(title:&str,body:&[&str],query:&str)->bool {
    let text=format!("{} {}",title,body.join(" ")).to_lowercase();
    query.split_whitespace().all(|word|text.contains(&word.to_lowercase()))
}
#[derive(Clone, Copy)]
pub(super) enum Example {
    Practice,
    Aster,
    Acid,
    Peptide,
    Water,
    WaterSetup,
    Helix,
}
pub(super) fn show(
    ctx: &egui::Context,
    open: &mut bool,
    query: &mut String,
    reveal_examples: bool,
    tab: usize,
    fresh: bool,
) -> Option<Example> {
    if !*open {
        query.clear();
        return None;
    }
    let mut choice = None;
    egui::Window::new("Oxiranyl guide").fade_in(false).fade_out(false)
        .open(open).default_width(460.).show(ctx,|ui|{
            ui.horizontal(|ui|{
                let w=(ui.available_width()-62.).max(100.);
                let search=appearance::entry(ui,w,egui::TextEdit::singleline(query).char_limit(80),"Find a topic or term",false);
                if fresh { search.request_focus(); }
                if ui.button("Clear").clicked(){query.clear();}
            });
            egui::CollapsingHeader::new("Examples · public and synthetic")
                .open(if fresh {Some(false)} else {reveal_examples.then_some(true)}).show(ui,|ui|{
                ui.label("Preview here. Copying a molecule replaces the Workspace document. Practice creates a separate project.");
                for (label,info,action) in [
                    ("SAR practice","Fictional IC₅₀ in nM · Mock A / B. Parent 120 / 240, methyl 40 / 600, ethyl 12 / 120, propyl 240 / 320. Anion has no observations.",Example::Practice),
                    ("Aster-01","Synthetic MOL · Workspace drawing",Example::Aster),
                    ("Benzoic acid","MOL · C₇H₆O₂ · neutral acid",Example::Acid),
                    ("Synthetic peptide","Complete teaching receptor · new empty custom study only",Example::Peptide),
                    ("Water replay · 350 K","Saved synthetic trajectory · three waters in vacuum",Example::Water),
                    ("Water setup","Synthetic TIP3P in vacuum · no automatic simulation",Example::WaterSetup),
                    ("Helix + ligand","Synthetic refinement control · isolated example",Example::Helix)]{
                    ui.push_id(label,|ui|{ui.collapsing(label,|ui|{
                        ui.label(info);
                        let caption=match action {
                            Example::Practice=>"Create practice copy",
                            Example::Aster|Example::Acid=>"Copy to Workspace",
                            Example::Peptide=>"Use in Docking",
                            _=>"Open example"
                        };
                        if ui.button(caption).clicked(){choice=Some(action);}
                    });});
                }
            });
            let context=relevant(tab);
            egui::ScrollArea::vertical().id_salt(("guide",tab,query.as_str())).max_height((ctx.screen_rect().height() - 180.).clamp(160.,560.)).show(ui,|ui|{
                let mut count=0;
                for first in [true,false] {
                    for &(title,body) in TOPICS{
                        if (title==context)!=first || !matches(title,body,query){continue}
                        count+=1;
                        egui::CollapsingHeader::new(title).id_salt((title,tab,query.as_str()))
                            .open(fresh.then_some(first)).default_open(first||!query.trim().is_empty()).show(ui,|ui|{
                                if fresh && first {ui.scroll_to_cursor(Some(egui::Align::TOP));}
                                for line in body{
                                    if query.trim().is_empty() || matches(title,&[*line],query) || !body.iter().any(|v|matches(title,&[*v],query)) {
                                        ui.label(*line);ui.add_space(5.);
                                    }
                                }
                            });
                    }
                }
                if count==0 {ui.label("No matching topic. Try a shorter term.");}
                ui.collapsing("About Oxiranyl",|ui|{ui.heading(RELEASE);provenance::show(ui);});
            });
        });
    if choice.is_some() {
        *open = false;
    }
    choice
}
#[test]
fn find_scientific_conditions(){
    assert!(TOPICS.iter().any(|(t,b)|matches(t,b,"water 3.25")));
    assert!(TOPICS.iter().any(|(t,b)|matches(t,b,"β5")));
    for tab in 0..=11 {
        assert_eq!(TOPICS.iter().filter(|(title,_)| *title == relevant(tab)).count(), 1);
    }
}
