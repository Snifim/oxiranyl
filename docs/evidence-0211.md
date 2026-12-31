# Find a named region · Oxiranyl 0.211.0

In **Docking → Custom study**, import a local PDB or mmCIF file. Check the assembly and retain the chains needed for the pocket. Open **Site → Find region**.

1. Type **sites** to browse the annotations, or try **ATP pocket**, **active site**, **allosteric site** or an exact site ID. The search matches whole words in a description in any order. Pocket and site are treated as synonyms. Read the complete description, including any qualifiers or negation.
2. Expand **Named regions**. Check the source, site ID and each copy. A software assignment can describe the neighborhood of a deposited ligand. An author annotation alone cannot establish catalytic activity. Neither designation measures affinity.
3. Choose **Review** beside a residue. The button uses the author's chain and residue number. A separate **Label** uses mmCIF numbering. The proposed center starts at Cα. Select another named atom if appropriate.
4. Inspect the box in 3D. Check the surrounding chains, solvent, missing residues and coverage of the whole intended pocket. A single member can lie near the edge. **Apply center** commits that anchor. **Cancel** retains the previous choice. The [site guide](evidence-0210.md) covers manual coordinates, box size and returning to a pose.

For a safe example, use the repository's `examples/tutorial/09-named-region.pdb` with `03-ligand.mol`. Search **ATP pocket** and review **A HIS 3** or **A SER 4**. The tiny peptide and the annotation are synthetic. Stop at the preview. They provide no biological evidence.

### If nothing matches

Clear the chain filter. Search by residue number, chain, subunit or component code. **Explore voids** is a separate geometric search. An unannotated file can still contain a binding site.

The importer reads [PDB SITE and REMARK 800](https://www.wwpdb.org/documentation/file-format-content/format33/sect7.html) and mmCIF [struct_site](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_site.html) with [struct_site_gen](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_site_gen.html). It checks membership before chain exclusions. Atom-specific, alternate, insertion, unknown symmetry and transformed copies cannot supply a residue anchor. The record can include waters, nonprotein components and unavailable members. The existing structure import restrictions still apply.

### Optional UniProt features

When **Load UniProt features…** appears, the selected mmCIF includes direct residue correspondences from [SIFTS](https://www.ebi.ac.uk/pdbe/news/sifts-data-now-included-pdbe-mmcif-files). Choose a single local UniProtKB JSON entry up to 4 MB. Search the same field for a ligand name, feature type or description. Check the accession, UniProt position, chain and [feature evidence](https://www.uniprot.org/help/sequence_annotation). A domain or motif can span many possible pockets.

Only exact observed matches to the entry sequence are offered. The mapping uses the [residue-level SIFTS category](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_sifts_xref_db.html). Missing or conflicting mappings, isoform-specific locations and uncertain boundaries are withheld. Features can come from different experiments or sequence-based inference. Sequence agreement alone cannot verify function in the imported construct. The file fingerprint identifies local content and cannot authenticate its source.

**Remove UniProt features** clears imported hints. Keep the original file with your research records if its evidence matters. The study retains the applied geometric choice through the existing protocol. Reopen the feature file for a new session or changed receptor selection.

### Verification boundary

The development checks use invented annotations and the synthetic tutorial. They exercise indexing, identity, missing members, selection and preview. They do not test biological site identification or docking accuracy. Coverage across real structures remains unmeasured.
