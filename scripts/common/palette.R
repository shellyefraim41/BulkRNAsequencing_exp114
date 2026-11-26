# Shared colours for all Exp 114 figures (Nature Publishing Group-style, muted).
# One hue per lineage: untreated = base tone, +RA = deeper shade, +RAA = pastel tint.

group_levels <- c("hPSC", "LPM", "LPM+RA", "LPM+RAA", "LBM", "LBM+RA", "LBM+RAA",
                  "Cardiac", "Gut Mesoderm", "Cardiac+RAA")   # Gut Mesoderm = Cardiac protocol + RA

# culture day of each group (used in figure labels, e.g. "LPM / Day 2" on two lines)
group_day <- c("hPSC" = 0, "LPM" = 2, "LPM+RA" = 2, "LPM+RAA" = 2, "LBM" = 4, "LBM+RA" = 4, "LBM+RAA" = 4,
               "Cardiac" = 4, "Gut Mesoderm" = 4, "Cardiac+RAA" = 4)
group_title <- function(g) paste0(g, "\nDay ", group_day[g])

group_pal <- c("hPSC"         = "#7E6148",
               "LPM"          = "#4DBBD5", "LPM+RA"  = "#2C8DA6", "LPM+RAA"     = "#AADDEA",
               "LBM"          = "#00A087", "LBM+RA"  = "#00705F", "LBM+RAA"     = "#91D1C2",
               "Cardiac"      = "#E64B35", "Gut Mesoderm" = "#A8341F", "Cardiac+RAA" = "#F39B7F")

# gene categories in the marker lists (same hues as the matching cell groups)
lineage_pal <- c("hPSC" = "#7E6148", "LPM" = "#4DBBD5", "Cardiac" = "#E64B35",
                 "Gut Mesoderm" = "#A8341F", "LBM" = "#00A087", "RA response" = "#E5A13B")

day_pal <- c("0" = "#EDEAE4", "2" = "#C9C2B6", "4" = "#8F8677")

# heatmaps: diverging for z-scores, sequential for distances / expression
z_cols    <- c("#3C5488", "#A5B4D6", "#F7F7F5", "#F2AE98", "#C2402B")   # at -2, -1, 0, 1, 2
seq_cols  <- c("#F7F7F5", "#C9D3E8", "#8491B4", "#3C5488", "#1F2D4F")   # low -> high
