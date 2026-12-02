# Step 9c: the HOX heatmaps and gene status of 01_hox_heatmaps.R without the three +RAA groups (user, 2026-12-01).
#   7 groups / 28 samples: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm. z-scores over these samples only;
#   "differs" uses an LRT refitted on these samples, so no gene counts as differing because of the +RAA groups.
# Outputs: 09_Hox_genes/without_RAA/ (same files as 09_Hox_genes/).
no_raa <- TRUE
source(file.path("D:/Users/Shelly/RNA sequencing Exp 114", "scripts/09_Hox_genes/01_hox_heatmaps.R"))
