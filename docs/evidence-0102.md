# Oxiranyl 0.102.0 · Mac lab guide

## Read the pocket

In **Docking** select **Ribbons** or **Both**, open **Layers**, then select **Tubes**. In **Both**, start with **Translucent surface · 35%**. Adjust surface and backbone opacity and tints independently. Return to **Ribbons** for the wider secondary structure depiction. The new Ice, Plum, Coral and Sea glass tints are visual aids. Segment colors can repeat. A tube follows a smoothed Cα path of constant display radius, so its thickness carries no uncertainty or atomic-radius information. Gaps separate segments. Where no backbone segment is available the inspector exposes the fallback surface. Cut faces stay neutral.

To identify an atom, read its symbol. Fluorine, chlorine, bromine and iodine have separate display colors. Tints on the protein leave the ligand, contact markers and thermal field on their own color scales.

## Change a ligand and keep the parent

1. Open a custom saved study in **Docking**. A portable study can supply its verified ligand. For an older archive, open the exact original file and matching record in **Molecular Workspace**. Finish any pending Workspace substitution with **Apply as copy** or **Discard**.
2. Under **Preview an atom change**, choose **Pick in ligand view**, click the atom or use its number, choose an element, then select **Preview in pocket**. The initial frame is the selected pose geometry with the edited element. Play or scrub through isolated MMFF94 minimization steps. The receptor is a fixed visual reference. Any changed contacts are geometric observations.
3. Use **Save parent study…**, **Save variant MOL…** and **Save edit record…** as needed. Keep the three files together. The JSON record stores the parent identifiers, record and pose, prepared atom, substitution, RDKit version and a hash of the exact variant MOL. The UI uses one-based atom numbers. JSON atom and record indices start at zero. Run and rank retain the archive convention. Symmetric maps leave the matching record atom blank. A legacy archive without an original record index cannot disambiguate chemically identical records in one file. A file digest checks content equality, not authorship.
4. **Review variant as new ligand** offers a second confirmation before replacing the active results. **Cancel** keeps the preview. **Return to saved pose** restores the parent. With no reviewed receptor available, import the variant MOL into a fresh study. Review the chemical form, stereochemistry, receptor and site, then explicitly start a new search. Treat an elemental substitution as a new compound.
5. To examine coupled motion, select a newly docked variant pose, send it to Dynamics and review the chemistry and prepared complex before starting Solvent MD. Check atom mapping, parameter coverage and equilibration for the new system. No parent score, trajectory or force-field parameters constitute evidence for the variant.

Supported sites are neutral C, N, O, F, Cl or Br, with single bonds and implicit hydrogens. Additional valence, stereo, mapping, parameter and convergence checks can withhold the result. The preview has no protein or solvent forces, elapsed physical time or binding-energy interpretation. Editing protein residues and live coupled simulation are outside this workflow. A scientifically interpretable extension needs a fresh mapped topology, explicit parameter and protonation review, clash checks, relaxation, equilibration and replicated sampling after each accepted change.

## Evaluate the neural comparison

Open **Validation → Data & evidence → BBB comparison → Neural network · Research only**. The export includes the frozen plan, aggregate transitions and failures. The active predictor remains 0.24. The 0.92 comparator below is a development procedure. None of these comparisons measures performance against the installed predictor on new data.

| Method | True positives | False positives | True negatives | False negatives | Deferred | Brier | ROC AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.92 raw | 102 | 9 | 0 | 0 | 21 | 0.1010 | 0.6740 |
| Matched logistic | 40 | 4 | 11 | 13 | 64 | 0.2188 | 0.6930 |
| Neural ensemble | 89 | 8 | 7 | 8 | 20 | 0.1371 | 0.6501 |
| Calibrated neural ensemble | 99 | 10 | 4 | 2 | 17 | 0.1159 | 0.6092 |

These are grouped development estimates on 132 previously examined parents across 108 groups. Eligible recall uses 114 positives. Eligible false-positive rate uses 18 negatives, so a single call moves the rate by 5.56 percentage points. Brier and AUC include all 132. The baseline predicting fit-set prevalence had Brier 0.1180. Lower Brier is better.

Of the nine prior false positives, the neural ensemble retained eight and deferred one. Seven previously deferred negatives became correct negative calls. The ensemble's false-positive rate difference versus 0.92 ranged from −19.05 to 0.00 percentage points in a paired 95% interval. Against logistic regression the interval was +5.00 to +45.45 points. The logistic run deferred nearly half the set and detected only 40 positives. These 10,000 group resamples condition on fitted predictions and exclude variability from refitting. Three neural initializations disagreed on 30 decisions. One calibration fold reversed direction. No alternative qualified.

For future work, prioritize independent negatives from compatible assays, record-level provenance and permission to reuse the data. Keep permeability, transport and brain exposure as distinct endpoints. Separate related molecules and study sources before choosing a new model. Keep independent assessment sets sealed until the protocol, power, custody and review requirements are met. No trained weights ship with this comparison.
