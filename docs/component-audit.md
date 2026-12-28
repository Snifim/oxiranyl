# Receptor component audit · development protocol 1

This software control covers a gap in [the acceptance plan](validation.md). The chain picker cannot distinguish a reference inhibitor recorded as part of the protein. A preparer must supply an independent inventory of the retained and excluded components before inspecting the export. Never use the export to create the expected inventory.

The [comparison code](../benchmarks/component_audit.py) and [invented cases](../tests/test_component_audit.py) are a separate validation tool. The installed Mac app remains at 0.95.0. Run `python -B -S -m unittest discover -s tests -p test_component_audit.py -v` from the root for the synthetic software check.

The checker compares two explicit, mapped representations. It cannot perceive chemistry, reconstruct missing bonds, confirm biological identity or authorize an export. No reference PDB, inhibitor or private study is needed to exercise it. Only invented inputs are enabled in this build. The native viewer continues to report both assembly and graph as unverified.

## Freeze first

The custodian retains the source inventory, an immutable digest of the underlying file, the schema and reader versions, the assembly, operator instances, model, coordinate frame and decision for every component. Each exclusion needs a reason. The analyst retains the exact plan digest separately from the export. The control checks byte identity before it parses the comparison. This does not authenticate a custodian or verify the contents of a claimed source. Real use requires independently derived evidence from the original and exported bytes, external custody and human review.

## Comparison rules

* Use unique component and atom maps that remain stable across reordered records. Record author and label chain identifiers, assembly operator instance, author and label residue numbers, insertion code, residue name, alternate location and atom name. Compare the full mapped identity. Treat ATOM and HETATM as file classifications only.
* Require a one-to-one correspondence between retained and observed atoms. Include nonprotein components such as waters, metals and modified residues. Reject duplicate names within a residue, unknown maps and extra atoms from any excluded component. Full occupancy and resolved alternate locations are required in this first protocol.
* Use explicit mapped hydrogens only. Check parent bonds, formal charges, isotopes, aromaticity, bond types and declared stereochemistry in the same atom map. Record tetrahedral parity relative to neighbors in sorted map order. Represent double-bond geometry with mapped reference substituents. A change of encoding, proton transfer or a graph cut across the boundary requires a separately reviewed protocol. Coordination and covalent edges are distinct.
* Declare each component a connected, complete graph or a supported monatomic ion. Only Na⁺, Cl⁻, Mg²⁺ and Zn²⁺ use the monatomic exception. Hydrogen must have a single mapped parent. A tetrahedral parity requires four mapped single bonds. Use `na` only for explicitly inapplicable stereochemistry. The test cannot determine whether an assignment was chemically justified. It never derives a chemical graph from PDBQT.
* Compare positions in the declared source frame, in Å, at full supplied precision. The upper tolerance is 0.02 Å inclusive. Never superimpose structures to make this check pass. Check coordinate bounds and report the maximum and affected atom IDs.
* Require finite coordinates within 100,000 Å of the origin along each axis, with at most 18 decimal places. Maximum displacement is a decimal string, and comparisons use the exact squared threshold. Keep missing evidence distinct from a measured disagreement. Unsupported or incomplete records leave the test unassessed. Any disagreement blocks downstream use. An exact match covers the supplied inventory only.

## Test before use

Exercise a clean reordered export and deliberate failures involving a shared-chain peptide labeled as protein, a retained excluded H, a lost modified residue, missing metal, wrong assembly or chain, a frame shift, graph edits, ambiguous identity, missing graph evidence and a changed plan. Retain all failures with the source revision. No production exporter or eligibility decision is provided.
