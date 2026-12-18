# Oxiranyl 0.9.3 · Pocket tools

Development build 31. The Mac instructions below use the guided study worker. All illustrations use saved public or synthetic data. The rules describe geometric screens and their assumptions. Independent scientific validation remains pending.

## Read one contact before counting lines

Open **Docking → Imatinib → Run 1 → Pose 1**. Select **Compare contacts**, advance B to pose 2 and select **Wireframe → H geometry → A ASP 381**. Read the chain, residue, protein atom name, ligand element and one-based ligand index, separation and hydrogen source. These are two saved alternatives in one frame. A shift of the nearest pair between poses cannot establish two simultaneous bonds.

![Atom identity and hydrogen geometry in the saved comparison](figures/mac-093-contacts.png)

Rose and cyan identify A and B on bonds and guides. Element-colored spheres keep oxygen red, nitrogen blue, sulfur yellow and hydrogen white. The text inspector remains available with any representation. In 0.10.3, **Contact atom labels** follows the selected pair across protein views. Ordinary pocket pins also reveal the closest pair. Amber emphasizes a selected residue's carbon bonds.

- **Interaction filters** selects qualifying pairs within rows. **H geometry** includes measurable failures. **H-bond candidate** requires a pass. **By residue** shows pair counts for A and B. Choosing a residue limits the list to its classes. The change label always describes the unfiltered class.
- Read the nearest qualifying pair per pose first. The pair arrows and **Draw all pairs** expose alternatives. Drawing all is limited to groups with at most 64 pairs per side. **Show lines** toggles comparison guides. Clear ordinary pocket contact lines separately.
- **Export contacts** keeps all underlying pairs, rules, elements, coordinates, hydrogen geometry, available origin information and exporter metadata regardless of grouping. A comparison over 12,000 entries on either side stops rather than exporting a partial list.
- Several neighbors can approach the same atom. Ring faces, two carboxylate oxygens or consecutive chain atoms can yield correlated distances. More lines can reflect size or a cutoff boundary. They cannot determine strength, energy, occupancy, affinity or binding. Use several lines to investigate specific alternatives, then return to a single representative pair.

### Screen definitions

Distances are in Å in the original receptor frame. For positions a, b use d = ‖a − b‖₂. The heavy-pair list uses d ≤ 4.0 and excludes ligand H and D. Below 2.0, flag a short approach for review. A polar pair requires N/O at both ends and d ≤ 3.5. Carbon proximity alone is insufficient for the narrower hydrophobic screen. Water and ions are separate display sites.

| Screen | What qualifies | Main uncertainty |
|---|---|---|
| Hydrogen-bond candidate | Supported donor–acceptor roles, D–H 0.7–1.25, D–A 2.0–3.5, H···A ≤ 2.5, angle D–H···A ≥ 120°. The angle is arccos of the normalized dot product of D−H and A−H. | Use prepared donor H when available. Only supported backbone amides and the mapped example amide permit a modeled 1.01 Å exterior bisector. Missing geometry stays unassessed. No hydrogen is written into a pose. |
| Hydrophobic candidate | d ≤ 4.0 between a selected side-chain carbon and a ligand carbon with a carbon neighbor, no bonded heteroatom and no reported formal charge. Exclude backbone C and Cα. | Restrict to Ala, Val, Ile, Leu, Phe, Pro, Trp, Tyr and Met with exclusions for directly polar neighbors. An incomplete or inferred graph limits confidence. No solvent or desolvation term. |
| Electrostatic candidate | 2.0 ≤ d ≤ 4.0 for a reported ligand formal charge opposite an assumed Asp/Glu carboxylate O or Lys NZ / Arg NE, NH1 or NH2. | Conventional residue ionization only. No pH, dielectric, charge delocalization or electrostatic energy model. A compatible hydrogen bond can also qualify here. |
| Parallel rings | Ring centers ≤ 5.5 apart. Acute normal angle ≤ 30°, lateral offset ≤ 2.0 in both planes, normal separation ≥ 3.0 for each. | Requires a recorded ligand five- or six-member aromatic ring and the supported Phe, Tyr, His or Trp ring. Other geometries remain ring proximity. No edge-to-face or cation–π assignment. |
| Clash risk | Positive overlap r₁ + r₂ − d > 0.4, allowing 10⁻⁶ Å numerical tolerance. Radii for C, N, O, S are 1.70, 1.55, 1.52, 1.80. Exclude N/O pairs at ≥ 2.0 from this warning. | Heavy atoms only. H-bond and charge classifications take priority. Covalent links, protonation, structural uncertainty and unsupported elements require inspection. No all-atom clashscore. |

For each supported ring, c is the arithmetic mean of ring atoms. Normalize (p₀−c) × (p₁−c) to obtain n. Reject degenerate rings or deviations above 0.3 Å from this plane. With Δ = c₁−c₂, separation is |Δ·n| and offset is ‖Δ−(Δ·n)n‖. Use arccos |n₁·n₂| to ignore arbitrary normal direction. These are local conservative heuristics. The JSON screen version is 1. It preserves the broader pair class alongside each screen label.

The [Baker and Hubbard study](https://pubmed.ncbi.nlm.nih.gov/6385134/) and [MDTraj implementation](https://mdtraj.org/1.2.0/api/generated/mdtraj.baker_hubbard.html) motivate directional tests. Our inclusive bounds and additional D–A check differ. [BINANA](https://pubmed.ncbi.nlm.nih.gov/21310640/) and its [interaction definitions](https://durrantlab.pitt.edu/apps/binana/docs/INTERACTIONS.html) motivate carbon and ring geometry. [PLIP](https://pubmed.ncbi.nlm.nih.gov/25873628/) describes chemical typing and [filtering redundant contacts](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md). Oxiranyl uses its own restricted rules. [Atomic radii](https://pubmed.ncbi.nlm.nih.gov/19382751/) and [MolProbity](https://pmc.ncbi.nlm.nih.gov/articles/PMC2803126/) motivate overlap inspection. MolProbity explicitly treats hydrogens and chemical exclusions, so its results cannot be inferred from this warning.

## Combine representations

Use **Both → Layers → Pocket wires**. Under **Wire settings**, choose **Thin wires** or **Sticks**. Try 30% surface, 70% ribbon and 100% wire opacity. Surface, ribbon and wire carbon have separate Original, Graphite, Sage and Sand choices. Carbon tint affects ordinary receptor wires. Element colors and selection accents remain distinct. An opaque surface hides buried geometry. **Cutaway** and **Slice** change the display, preserving the input coordinates. Use **Pocket labels** to isolate a pocket or hide individual residues. With a comparison row selected, **Selected residue only** narrows the wire layer.

![Mixed layers and independent controls on Apple Silicon](figures/mac-093-layers.png)

The surface is a smoothed display envelope. Wire connections use named residue templates with distance guards. A wire is no proof of a chemical bond. The renderer caps the visible wire shell at the nearest 240 sites. Color and opacity changes use GPU uniforms. A padded ligand bounding box skips distant atoms before exact squared-distance tests. This reduces unnecessary work on large assemblies but does not establish a measured speedup.

## Set a box in the guided Mac study

1. Load a verified assembly and its matching prepared receptor. In **New study → Box**, use **All chains** to filter by subunit. Preview a chain or search for a residue such as `A:381`. A click chooses the nearest projected residue. Confirm its label. Projection cannot resolve all depth ambiguities.
2. A residue uses its Cα. **Center on an atom** selects one named heavy atom instead. **Ligands & extras** uses a deposited component's heavy-atom centroid, displayed to coordinate-file precision limits. Check the identity of the reference ligand. This list can include additives and cofactors. A separately imported evaluation reference is never aligned or used silently to set a site.
3. Inspect the neighboring chain counts and verify that the full assembly is present. **Find Thr1** returns literal THR number 1 matches across chains. Check the organism, sequence, annotations, mature N-terminus and symmetry-related copy before assigning β1, β2 or β5. Numbering can include a propeptide or an offset. [Groll et al.](https://pubmed.ncbi.nlm.nih.gov/10500111/) characterized catalytic subunits and maturation in yeast. The app makes no automatic species or chain mapping.
4. **Fit side to selection** uses the selected heavy-atom set S and center c. For padding p, calculate h = max over x in S and axes k of |xₖ−cₖ|, then L = max(8, ceil(20(h+p))/10). The cube has limits cₖ ± L/2. Initial padding is 6 Å on each face, adjustable from 0 to 12. A single atom has h = 0. Oversize fits above 32 Å block review. Reduce padding, choose another site or explicitly switch to manual sizing. The 8–32 Å bounds are application limits. [Vina guidance](https://autodock-vina.readthedocs.io/en/latest/faq.html) discusses the tradeoff between search volume and sampling.
5. Drag an amber corner to resize about the fixed center or adjust **Side** numerically. Either chooses manual sizing. **Manual coordinates** clears the association with the original anchor. Confirm enough space for the *proposed* ligand and the poses of interest. Fitting a residue alone does not locate a cavity or guarantee ligand coverage.
6. **Save box** writes a versioned JSON preset. **Load box** checks units, file and model SHA-256, model index, finite limits, selected center and any fitted side. An exact input match is required. Reimport original coordinates if an older saved study lacks the component extent. A preset carries no permissions. A model-center preset without an atom group reopens as explicit coordinates.
7. **Check inputs and review** checks the prepared receptor separately. Verify the site, chain, coordinate frame and box. The app requires a second confirmation for the searches. Changes invalidate review. Reopening a draft or a saved study never restores approval.

![A synthetic example with the first residue selected and adjustable padding](figures/mac-093-box.png)

No chain is excised or assembly generated during site selection. Cα counts can miss side chains. Selecting a deposited ligand introduces prior location information. Label such a test as site-informed. There is no blind pocket prediction, confidence score or automated claim about a catalytic site.

## Record and reproduce

The sidebar shows version and build. **View information** and **Guide** include the Git revision, UTC build date and a modified-source indicator when applicable. A source archive without Git history reports an unknown revision. The build honors `SOURCE_DATE_EPOCH`. Exported comparisons, validation reports, manifests, box presets and derived analyses distinguish the exporter from the study creator. The Mac package copies the compiler's manifest into the local worker. Stored original archives retain their own producer records. Preserve original structures, prepared inputs, exact recipe, checksums and failed runs with the exported report.

Run `python tests/verify_phase1.py` from the repository root for offline software controls. The native tests exercise synthetic contacts, frame checks, corner dragging, authorization invalidation and older camera state. The optional Mac app flag `--check-093` renders the saved public comparison and synthetic box into an unused local directory. No new docking is needed. See [dynamics feasibility](dynamics-feasibility.md) and [validation gates](validation.md).
