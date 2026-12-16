# Oxiranyl · Tutorial Study

This self-contained example uses invented coordinates and a two-atom ligand. It is for practicing the Mac interface. The model is deliberately tiny and chemically artificial. Its scores have no biological interpretation.

## See the result first

1. In Oxiranyl, choose **Docking → New study**. If the page already says **Choose a protein**, you are there.
2. Click **Open saved study…** and choose **04-saved-study.json**. Opening the JSON replays the existing result offline.
3. Select any of the five poses. Drag to rotate and scroll to zoom. Turn on **Thermal cloud** and **Show pocket labels**. The two example labels belong to chain A. The cloud visualizes pose overlap.
4. **05-poses.pdbqt** contains the same exported poses. The JSON is the file that restores the complete viewer.

## Practice the setup

1. Return to an empty study with **Start another study… → Clear and start over**. Save any work you want to keep first. Clearing the example leaves the files in this folder intact.
2. Choose **Open protein file…** and select **01-model.pdb**. In the inspector choose **Open reviewed PDBQT…** and select **02-receptor.pdbqt**. These two files match the artificial test fixture. The placeholder charges and coordinates are unsuitable for research.
3. Choose **Continue to ligand → Import MOL, SDF or SMI…** and select **03-ligand.mol**. This example has no stereocenter.
4. Choose **Configure box**. The saved example uses X, Y and Z of **0 Å** and a side of **12 Å**. Click each number to type a value.
5. Click **Check inputs and review**. Expect eight matched heavy atoms, formula CH4O and charge 0. Stop here to practice without starting another calculation. Only **Run docking** starts a new search after you confirm.

## See stereochemistry

In **Molecular Workspace**, open **06-stereo-demo.mol** and click **Generate 3D**. Select **Both** and **Stereo labels**. The wedge drawing and a rotatable conformer with one S label should appear side by side. This separate synthetic example lets you practice the stereo controls without changing the study.
