# Oxiranyl 0.200.0 · Research workspace

Build 85 is a development build for public and invented inputs. Its scientific purpose is to keep a comparison attached to its evidence when you move between tools. It introduces no new fitted model, force field or docking algorithm.

## Working with a molecule

Start in **Projects**. Choose **Open** next to a saved record. Use **Switch project** to get back to that list. Archived projects, an unreadable index, and a search with no matches have different states. Refresh keeps the draft. Reloading a changed revision replaces it.

For a single file, open **Molecules**. Switch between **Structure** and **Properties** without registering anything. A drawing, a generated geometry and a docked pose answer different questions. Check the label above the viewer. If generation fails, keep the drawing and review the input. A flat drawing cannot support 3D interpretation. After editing a molecule, check the new identity before assigning a measured material or selecting it for docking.

Choose **Guide → Examples** for the fictional SAR series, Aster, benzoic acid, peptide, water and helix controls. Read the description before copying. The creation action makes a separate practice project. Copying a molecule replaces the Workspace input. Close a Dynamics example to restore the retained Dynamics workspace. A backup of the app does not contain your projects.

## What a linked result supports

1. In **Projects → Studies**, choose **Check study links**. Confirm the state, revision, archive and exact run and pose. An empty link list says nothing about physical stability. Revisions of one batch can repeat observations.
2. In **Docking**, prefer the annotated component, region or explicit residues to a void proposal. Check assembly, copies, chains, waters and the entire box. The original hold survives a shifted-center comparison. A cloud is a display of docking samples. Its color encodes local mean Vina score in kcal/mol and its opacity depends on pose overlap and rendering settings. Neither represents temperature, probability or affinity.
3. Use **Contacts** for one pose and **Compare** for pinned contacts or fragments. A displacement in the receptor frame includes motion that fragment alignment can remove. A ligand-only relaxation keeps the receptor fixed. Its horizontal axis tracks iterations. Physical time applies only to a trajectory with verified timing.
4. In **Dynamics**, **Prepare** reviews the system and protocol. **Runs** opens saved batches. **Analyze** offers the active batch, trajectories, fragments and elastic modes. A mode is a deformation at an arbitrary amplitude. Advanced AMBER input retains its nonperiodic restrictions.
5. Look at **Run health** before plots. Opening an old summary is separate from resuming a calculation. Resume requires the original checkpoint. Current execution checks the scheduled NVT and NPT readings before sampling and on restart. No estimate fills missing readings. A historical one-of-five late window stays incomplete.
6. A checked report permits only descriptive comparison when every scheduled run was recorded without flags, with all five late readings and at least two distinct seeds per temperature. Imported or historical summaries and schedules with unresolved evidence are withheld. This rule does not establish equilibrium, independence, power or convergence. Advanced residue pair terms in kJ/mol exclude solvent, periodic images, PME and entropy. Whole-system potential and binding free energy are different quantities.

## Assays, predictions and material balance

**SAR** opens the active project series when available. Record the material and chemical form, target, protocol, units, qualifier and replicate. Compare only compatible observations. Published reference rows preserve the reported aggregate. Do not count an aggregate as extra independent observations. For prediction evaluation, inspect coverage and error per series before interpreting the pooled value. Fewer than three series, or coverage below 80% in a scheduled series, fails the development coverage rule.

**ADME → Predict BBB** uses the primary 0.24 classifier. Its raw score concerns a historical binary label. Similarity, fitting overlap, the decision band and the reason matter. An uncertain prediction has a score. A withheld prediction has no score. A component marked *Not requested* was skipped. *Unavailable* means requested evidence could not be produced.

Choose optional evidence **before** predicting. Each selection applies to one request. Neighbors are observations. Transport and exposure covers GI PAMPA, transporter classifications, total logBB and rat unbound exposure, each with its own support rule. GI PAMPA uses a gastrointestinal membrane. A measured neighbor is not an experimental result for a new query. The 0.25 and 0.91 research calculations remain optional. Never average scores for protonation states to approximate physiological pH. Review historical error counts, thresholds and representation learning in **Validation**.

**Stoichiometry** keeps Plan and Reconcile separate. For a 1 mmol plan and 0.5 mmol of pure product, the result is 50% of plan. If a measured limiting reagent allows 0.5 mmol under a verified 1:1 equation, the same product is 100% yield on measured input. Confirm identity, equivalents, purity and units first.

## Navigation and compatibility

Use the Mac **Go** menu for the sidebar destinations or search with ⌘K. Use ⌘[ and ⌘] for history. ⌘E previews the current result where a single export exists. The app checks the preview again before saving. An archive exports the complete study. A properties export covers the source file. A BBB export covers one source record. Use the local report action for a project, a saved batch or a comparison. Never overwrite a source with a derived result.

| Previous command | Current owner and prerequisites | Effect or fallback | Software control |
| --- | --- | --- | --- |
| My Projects, Saved Studies | Projects, local tools for project content | Open by ID, recovery remains available | keyboard_opens_saved_project, open_duplicate_by_id_and_reach_archived_without_creating |
| Molecular Workspace, Properties | Molecules, readable document | Structure and all-record properties, preserves direct file access | late_reply_even_after_round_trip_cannot_replace_current_properties |
| Structure Library, Flexibility | Structures, Mac local tools | Same offline library, secondary click or ⌘K for Elastic modes | check_library_search, check_library_async, task_search_handles_aliases_and_word_order |
| Docking, Binding Analysis | Docking, available result for Contacts | Setup, Results and Contacts share the view. Finish docking if unavailable | history_separates_sections_from_commands_and_ignores_actions |
| Thermal cloud | Docking pose cloud, scored poses | Display with scope and score legend. Original display flags remain readable | Mac design display |
| Fragments, Simulate, Refine, Solvent MD, Trajectory | Dynamics, compatible system or file | Prepare, Runs and Analyze. Running sessions take priority | active_run_controls_take_priority_over_fragments, return_to_docking_checks_provenance_chemistry_and_pose |
| SAR, Measurements | SAR or Projects with registered states | Read-only published references remain available | studies_reopen_exact_pose_and_offer_checked_export |
| BBB | ADME, selected state | Primary by default. Read prior reports without re-predicting | shared_component_fixtures, test_selection_never_calls_unrequested_models |
| Compute, Validation | Settings or Validation | Local configuration or archived evidence | palette_preserves_shortcuts_independently_of_sidebar_layout |
| Stoichiometry | Stoichiometry, valid worksheet for export | Plan percentage and yield retain distinct denominators | same_product_different_denominators |
| Export Results | Active result with verified context | Preview or refusal. Use the local report for multiple targets | active_context_never_falls_back_to_a_different_study |
| Guide, example actions | Guide, idle tools for copies | Explicit choice. Reading help alone starts no work | find_scientific_conditions |

## Compatibility and verification boundary

The BBB worker writes `oxiranyl-bbb/5`. The version 4 reader still expects the original combined evidence unless the report or panel explicitly withheld it. Section availability cannot turn an absent endpoint into a zero. The application and worker share invented cases for archive state and summary permissions, with separate checks in each implementation. A software control verifies behavior only. No new chemistry, model accuracy, MD convergence or docking performance was measured for this build. Scientific and independent release holds continue.
