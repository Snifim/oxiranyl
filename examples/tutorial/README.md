# Oxiranyl · Tutorial Study

This self-contained example uses invented coordinates and a two-atom ligand. It is for practicing the Mac interface. The model is deliberately tiny and chemically artificial. Its scores have no biological interpretation.

## Practice receptor preparation on Mac

Select **Try synthetic peptide** in a new study or open **08-complete-peptide.pdb**. This separate model includes terminal OXT and a histidine for explicit review. Follow the [preparation guide](../../docs/evidence-0111.md). Keep **02-receptor.pdbqt** paired with **01-model.pdb** only.

## Explore a repeated study in 0.8.0

1. Choose **Docking → New study → Open saved study…** and select **07-repeated-study.json**. It opens without running Vina.
2. In **All poses** choose **F1**. The three members are 1.1, 2.1 and 3.2. The viewer selects the central pose, 2.1.
3. Open **Validation → Current study**. There are 30 poses in 14 families. F1 occurs in all three searches and leads the first two. These invented inputs have no experimental reference. Accuracy is unknown.
4. To review the exact setup using the first three files, select **A GLY 2** under **Find residue or ligand** and set the side to 12 Å. The example uses three searches starting at seed 1701, ten requested modes, effort four, two CPU threads and a 2 Å family cutoff. This is separate from the legacy example below.

## See the earlier single-search result

1. In Oxiranyl, choose **Docking → New study**. If the page already says **Choose a protein**, you are there.
2. Click **Open saved study…** and choose **04-saved-study.json**. Opening the JSON replays the existing result offline.
3. Select any of the five poses. Drag to rotate and scroll to zoom. Turn on **Thermal cloud** and **Show pocket labels**. The two example labels belong to chain A. The cloud visualizes pose overlap.
4. **05-poses.pdbqt** contains the same exported poses. The JSON is the file that restores the complete viewer.

## Practice the setup

1. Return to an empty study with **Start another study… → Clear and start over**. Save any work you want to keep first. Clearing the example leaves the files in this folder intact.
2. Choose **Open protein file…** and select **01-model.pdb**. In the inspector choose **Open reviewed PDBQT…** and select **02-receptor.pdbqt**. These two files match the artificial test fixture. The placeholder charges and coordinates are unsuitable for research.
3. Choose **Continue to ligand → Import MOL, SDF or SMI…** and select **03-ligand.mol**. This example has no stereocenter.
4. Choose **Configure box**. The saved example uses X, Y and Z of **0 Å** and a side of **12 Å**. Click each number to type a value.
5. In 0.8.0 choose **0.7 defaults** to match the saved example or **Repeatability** to review three seed values. Leave the optional reference empty. Click **Check inputs and review**. Expect eight matched heavy atoms, formula CH4O and charge 0. Stop here to practice without starting another calculation. Only **Run docking** starts a new search after you confirm.

## See stereochemistry

In **Molecular Workspace**, open **06-stereo-demo.mol** and click **Generate 3D**. Select **Both** and **Stereo labels**. The wedge drawing and a rotatable conformer with one S label should appear side by side. This separate synthetic example lets you practice the stereo controls without changing the study.
