# Prepare a rigid receptor on Apple Silicon

Oxiranyl 0.111.0 lets you prepare a supported protein inside **Docking → New study**. The result is an input for a rigid Vina search. Its suitability for a particular biological question still needs chemical and structural review. Use public or synthetic examples only.

## An offline practice study

1. Choose **Try synthetic peptide** in an empty study. The included [five-residue model](../examples/tutorial/08-complete-peptide.pdb) is Gly–Ala–His–Ser–Gly with free ends. In the Protein inspector, choose **Keep** for chain A and **Apply chain selection**.
2. For this exercise, select **HID** for A:3, then **Prepare receptor**. HID places the ring proton on ND1, HIE on NE2 and HIP on both with a positive charge. This example makes no claim about the predominant microstate at a given pH.
3. Inspect the 30 heavy atoms, nine polar hydrogens, near-zero net charge, termini and excluded components. Expand **Templates and provenance**. Confirm your review and choose **Use receptor**. The proposed file stays separate until you accept. To save a copy, expand **Current receptor · recorded assumptions**.
4. Choose **Continue with current receptor**. Open [03-ligand.mol](../examples/tutorial/03-ligand.mol). In Site, use HIS A:3 as the residue anchor. Check the box visually. The software control uses a 14 Å side. Only the separate review and run action starts Vina. Save with inputs to preserve the exact protein, receptor and preparation remarks for replay.

If you select another histidine state, the current receptor remains unchanged until you accept another preparation. Discarding, failing or cancelling a proposal retains the current receptor. Applying a different chain selection clears the previous receptor and site. Reopening a portable study verifies file consistency. Remarks alone cannot authenticate an imported file.

## When to use a separately reviewed receptor

The local route accepts complete standard protein chains from one selected PDB or mmCIF model. Use one-character alphanumeric chain IDs and consecutive positive residue numbers up to 9999. The limit is 1,500 retained residues and 15,000 heavy atoms. Each chain needs at least two residues, a complete backbone and side chains, a terminal OXT and no input hydrogens. Review the assembly, biological roles and chain breaks before choosing what to keep. A peptide annotated as protein might be a ligand.

The worker uses the bundled Meeko templates and Gasteiger charges, keeps polar hydrogens and preserves heavy-atom positions to PDBQT precision. It assumes charged free termini, negative Asp/Glu, positive Lys/Arg and neutral cysteine. Histidines require explicit choices. No pH inference, hydrogen network optimization, missing-atom repair, structural relaxation or force-field parameterization is performed.

It excludes waters and nonprotein components. Stop if these matter to the binding site. Explicit connectivity, suspected covalent links, metals, disulfides, nonstandard residues, incomplete or ambiguous atoms, unsuitable stereochemistry and unsupported templates can block local preparation. The 2.1 Å check for nearby excluded nonwater atoms, 2.5 Å sulfur screen and backbone continuity checks are conservative filters. They cannot establish the full chemical graph. Review an appropriate matching PDBQT externally when needed. Never delete a chemically important component or fabricate terminal atoms just to pass a check. The existing 01-model.pdb exercise keeps its separate 02-receptor.pdbqt.

## Evidence boundary

The invented peptide has no experimental affinity, biological pocket or reference pose. A successful search and verified archive establish software behavior only. The [build record](roadmap-0111-spec.md) distinguishes the checks from the remaining evidence needed for research use. Docking scores cannot establish affinity. Dynamics still requires its own verified topology and parameters.
