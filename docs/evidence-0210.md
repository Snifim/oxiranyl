# Find a site and return to a pose · 0.210.0

## Choose a site without typing coordinates

1. In **Docking → Custom study**, review the protein model, assembly, retained chains and ligand. Open **Site**.
2. In **Find region**, type a subunit annotation such as **β5**, a chain such as **chain:A**, a residue such as **MET318**, an author range such as **A:310–325**, or a component code such as **STI**. A typed search includes residues and components. Use **Clear filters** to remove an earlier chain restriction. Chain IDs distinguish upper and lower case.
3. Check the author chain and any file label. If multiple copies match, choose the copy at the relevant interface. **Browse residues** narrows the list. **View chain in 3D** changes the preview only. Without a reliable name annotation, use the source chain and residue assignment. A chain number alone cannot identify β5.
4. Select a row to preview the center. For a residue, use the proposed center menu to choose Cα or an individual atom. **Review Thr … OG1** is available for an eligible first observed Thr. Check for missing sequence, maturation and the correct copy. A coordinate match cannot resolve covalent chemistry.
5. Inspect the preview and side length in Å. **Applied** identifies the existing site while you inspect another proposal. **Cancel** keeps that choice. **Apply center** changes it. The untouched model midpoint cannot advance to review. Use **Manual coordinates** for an explicit whole-model center or your own coordinates.
6. Check the side, ligand coverage and nearby chains before **Check inputs and review**. Cα counts describe coverage only. A fitted box can miss important interactions. Review the named site, preparation, search plan and reference frame separately. Recovered drafts require a fresh center choice. A saved box never carries consent to run.

**Rank component sites** checks a stricter subset than browsing. A deposited molecule can be an additive. Verify identity, occupancy and biological context. **Explore voids without a bound ligand** uses geometry and retains the original obstruction checks. Neither a clear point nor a nearby alternate establishes a biological pocket. Waters remain untouched. X5C remains blocked.

## Compare and resume

* **Docking → Switch study** holds the four examples and the custom study. **Saved Studies** handles archive loading and recovery. Save before replacing a study. Moving between Results and Contacts keeps the same viewer. Use **Compare contacts** directly in the comparison controls.
* With the original supported archive open, **Show starting pose in Docking** checks the linked archive and pose again. A valid return shows the selected pose and leaves the cloud view. A mismatch requires the exact source archive. An active preview or running task can prevent a switch. Older archives without a unique pose identity cannot establish this link.
* In **Dynamics → Analyze → Fragments**, explicitly choose the saved example or current study. Pose order and elastic modes have no physical time axis. **Trajectories** hosts imported models and recorded MD. Reopening a saved motion record chooses the view from its type. Return to the retained result for its JSON or trace export. Check the title and recorded method.
* **Guide → Examples** separates synthetic water setup from replay of a saved 350 K trajectory. Advanced AMBER needs a matching topology and coordinates. Changing the setup requires a new settings check.

This is a software workflow update. It adds no new engine or prediction model. It provides no new pose recovery, affinity or dynamics evidence. See the [development roadmap](ROADMAP.md) for future comparison criteria.
