# Steps 06-13 with the new group names (2026-11-10)

Same analyses, figures and tables as the numbered folders in the project root, re-run with the new names.
The data, statistics and gene lists are unchanged; only the group names differ.

| Old name | New name | Meaning |
|---|---|---|
| Cardiac | CV | cardiovascular mesoderm (cardiac protocol), day 4 |
| Gut Mesoderm (Cardiac + RA) | pSp-LPM | posterior splanchnic lateral plate mesoderm (cardiac protocol + RA), day 4 |
| Cardiac+RAA | CV+RAA | cardiac protocol + RA antagonist, day 4 |
| LBM+RA | Forelimb | limb bud mesoderm protocol + RA, day 4 |
| hPSC, LPM, LPM+RA, LPM+RAA, LBM, LBM+RAA | unchanged | |

Lineage labels follow the same names (Cardiac -> CV, Gut Mesoderm -> pSp-LPM).
In the clean marker list (08_.../clean_marker_list), "Forelimb / proximal limb" is a group of marker
genes (TBX5, SHOX2, MEIS1, MEIS2); "Forelimb" is the sample group.

Not re-run: the trajectory PCA (06_.../PCA_trajectory), which was dropped on 2026-11-02.

`_inputs/` holds the renamed sample sheet, gene lists and annotation tables, plus the renamed copies of
the scripts that made these outputs. Created by `scripts/new_names/run_new_names.R`. After a change to an
original script, run that again to update this folder.
