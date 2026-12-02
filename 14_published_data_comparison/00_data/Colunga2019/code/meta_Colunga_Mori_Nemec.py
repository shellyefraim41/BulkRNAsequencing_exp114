import pandas as pd, sys
B = sys.argv[1]
cols = ["sample", "population", "day", "condition", "replicate", "our_group", "role", "notes"]

def w(rows, path, extra=()):
    df = pd.DataFrame(rows, columns=cols + list(extra))
    df.to_csv(path, sep="\t", index=False)
    print(path, df.shape)

# ------------------------------------------------------------------ Colunga2019
STAGE = "Stage caveat: MesoT is d18-22 (SplM d4 + 14-18 d RA), far later than our day-4 pSp-LPM; mesenchymal (post-EMT) WT1/TBX18/TCF21+ mesothelium-lineage progenitor."
MESO_COND = "WA09; SplM (CDM + 25 ng/ml WNT3a + 100 ng/ml BMP4, d0-4) then CDM + WNT3a 25 + BMP4 50 + 4 uM all-trans RA without re-plating"
MLC_COND = "WA09; SplM d4 passaged, then CDM without FGF2/Activin A + WNT3a 25 + BMP4 50 + 20 uM SB431542 + 4 uM RA for 18 d (paper Methods)"
A = "Batch A = GSE113090_Dalton_HumanCounts.txt (4 MesoT + 2 MLC; the set used for Fig. 1D clustering)."
Bb = "Batch B = single-sample count files (the set used for Fig. 2E PCA); different gene annotation/processing run from batch A."
DUP = "GEO lists GSM{g} for BOTH {a} (batch A) and {b} (batch B): probably the same biological sample processed twice (not identical counts, r~0.93 on log counts); do not count A and B as independent replicates."
r = []
r += [["MesoT_d18_rep1_A", "MesoT (migratory mesothelium)", "18", MESO_COND, "1", "pSp-LPM", "match",
       f"GSM3096389 'MesoT Day 18 rep1'; source column hPSC.MesoT_Rep1. {A} " + DUP.format(g="3096389", a="hPSC.MesoT_Rep1", b="Dalton_MesoT_day18_counts_rep1") + " " + STAGE, "expr.tsv"],
      ["MesoT_d22_rep1", "MesoT (migratory mesothelium)", "22", MESO_COND, "1", "pSp-LPM", "match",
       f"GSM3096391 'MesoT Day 22 rep1'; source column hPSC.MesoT_Rep2. {A} {STAGE}", "expr.tsv"],
      ["MesoT_d18_rep2_A", "MesoT (migratory mesothelium)", "18", MESO_COND, "2", "pSp-LPM", "match",
       f"GSM3096390 'MesoT Day 18 rep2'; source column hPSC.MesoT_Rep3. {A} " + DUP.format(g="3096390", a="hPSC.MesoT_Rep3", b="Dalton_MesoT_day18_counts_rep2") + " " + STAGE, "expr.tsv"],
      ["MesoT_d22_rep2", "MesoT (migratory mesothelium)", "22", MESO_COND, "2", "pSp-LPM", "match",
       f"GSM3096392 'MesoT Day 22 rep2'; source column hPSC.MesoT_Rep4. {A} {STAGE}", "expr.tsv"],
      ["MLC_A_rep1", "MLC (mesothelium-like cells, epithelial)", "22", MLC_COND, "1", "none", "other",
       f"GSM3096395, GEO title 'MesoT-derived MLC rep1' (paper text instead derives MesoT from MLCs; title ambiguous); source column hPSC.MLCs_Rep1. {A} Epithelial RA-induced mesothelium (WT1+); arguably related to pSp-LPM but late stage.", "expr.tsv"],
      ["MLC_A_rep2", "MLC (mesothelium-like cells, epithelial)", "22", MLC_COND, "2", "none", "other",
       f"GSM3096396, GEO title 'MesoT-derived MLC rep2'; source column hPSC.MLCs_Rep2. {A} See MLC_A_rep1.", "expr.tsv"],
      ["MesoT_d18_rep1_B", "MesoT (migratory mesothelium)", "18", MESO_COND, "1", "pSp-LPM", "match",
       f"GSM3096389; file GSE113090_Dalton_MesoT_day18_counts_rep1.txt.gz. {Bb} Possibly same biological sample as MesoT_d18_rep1_A. {STAGE}", "expr.tsv"],
      ["MesoT_d18_rep2_B", "MesoT (migratory mesothelium)", "18", MESO_COND, "2", "pSp-LPM", "match",
       f"GSM3096390; file GSE113090_Dalton_MesoT_day18_counts_rep2.txt.gz. {Bb} Possibly same biological sample as MesoT_d18_rep2_A. {STAGE}", "expr.tsv"],
      ["MesoT_FBS_p4_rep1", "MesoT self-renewing in serum (passage 4)", "NA (>18; MesoT expanded 4 passages)", "MesoT passaged into alpha-MEM + 10% FBS + 8 ng/ml FGF2 (GEO: 'MesoT FCS p4')", "1", "pSp-LPM", "other",
       f"GSM3096393; file GSE113090_Dalton_MesoT_FCS_counts_rep1.txt.gz. {Bb} Serum-expanded MesoT; even further from our day-4 cells than d18/d22 MesoT, so role=other.", "expr.tsv"],
      ["MesoT_FBS_p4_rep2", "MesoT self-renewing in serum (passage 4)", "NA (>18; MesoT expanded 4 passages)", "MesoT passaged into alpha-MEM + 10% FBS + 8 ng/ml FGF2 (GEO: 'MesoT FCS p4')", "2", "pSp-LPM", "other",
       f"GSM3096394; file GSE113090_Dalton_MesoT_FCS_counts_rep2.txt.gz. {Bb} See MesoT_FBS_p4_rep1.", "expr.tsv"],
      ["MLC_B_rep1", "MLC (mesothelium-like cells, epithelial)", "22", MLC_COND, "1", "none", "other",
       f"GSM3096397 'MLC rep1' (NextSeq 500, GPL18573); file GSE113090_Dalton_MLC_counts_rep1.txt.gz. {Bb} ~2x deeper than other libraries.", "expr.tsv"],
      ["MLC_B_rep2", "MLC (mesothelium-like cells, epithelial)", "22", MLC_COND, "2", "none", "other",
       f"GSM3096398 'MLC rep2' (NextSeq 500, GPL18573); file GSE113090_Dalton_MLC_counts_rep2.txt.gz. {Bb}", "expr.tsv"],
      ["SplM_SMC_rep1", "Splanchnic mesoderm-derived smooth muscle cells", "NA", "hPSC-derived SplM differentiated to SMC (GEO; PCA comparison sample)", "1", "none", "other",
       f"GSM3096403 'Splanchnic mesoderm-derived smooth muscle'; file GSE113090_Dalton_ESC_der_SMC_counts_rep1.txt.gz; single replicate. {Bb}", "expr.tsv"],
      ["WA09_hESC", "hESC (WA09)", "0", "CDM (Activin A, FGF2, IGF1, heregulin) on Geltrex", "pooled (2 reps)", "hPSC", "reference",
       "GSE101655 (Cliff 2017), GSM2711560/GSM2711561. Value = Cuffdiff condition-level FPKM from the MESO-vs-hESC run (column 'hESS (FPKM)'); per-replicate values not provided.", "expr_GSE101655.tsv"],
      ["SplM_d4", "Splanchnic mesoderm (paper: 'nascent mesoderm (Meso)')", "4", "WA09; CDM + 25 ng/ml WNT3a + 100 ng/ml BMP4 for 4 days", "pooled (2 reps)", "CV", "match",
       "GSE101655 (Cliff 2017), GSM2711564/GSM2711565; Cuffdiff condition-level FPKM (column 'MESO (FPKM)'). Identity per paper: ISL1+, GATA4+, NKX2-5+, OCT4/SOX2/NANOG-. Same SplM protocol that is the starting point of Colunga MesoT. Mapped to CV (cardiac-type ISL1/NKX2-5/GATA4 splanchnic mesoderm); arguably LPM (day-4 BMP4/WNT mesoderm, no cardiac maturation).", "expr_GSE101655.tsv"]]
w(r, f"{B}/Colunga2019/samples.tsv", extra=["file"])

mk = [["TBX18", "MesoT (hPSC-derived mesothelium-lineage progenitor)", "pSp-LPM",
       "Colunga 2019, Results + Fig. 1B,C, S1E-G: 'MesoT cells exhibit characteristics of embryonic mesothelium at the molecular level such as the expression of transcription factors WT1, TBX18, and TCF21'"],
      ["NT5E", "MesoT (hPSC-derived mesothelium-lineage progenitor)", "pSp-LPM",
       "Colunga 2019, Results + Fig. 4E-G: 'we identified several cell surface markers expressed on the surface of MesoT cells that were absent on SplM ... include CD44, CD73, and CD105' (CD73 = NT5E; used to sort clonal MesoT)"]]
pd.DataFrame(mk, columns=["gene", "population", "our_group", "evidence"]).to_csv(f"{B}/Colunga2019/markers.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ Mori2019
gsm = dict(BA=range(3597604, 3597607), CA=range(3597607, 3597610), TB=range(3597610, 3597613), LF10=range(3597613, 3597616),
           LF105=range(3597616, 3597619), LH10=range(3597619, 3597622), LH105=range(3597622, 3597625), FF=range(3597625, 3597628), FH=range(3597628, 3597631))
r = []
for i in range(3):
    n = i + 1
    r.append([f"BA_No{n}", "Branchial arch (embryo)", "E10.5", "ICR mouse embryo tissue", str(n), "none", "other", f"GSM{gsm['BA'][i]}"])
for i in range(3):
    n = i + 1
    r.append([f"CA_No{n}", "Heart / cardiac (embryo)", "E10.5", "ICR mouse embryo tissue", str(n), "none", "other",
              f"GSM{gsm['CA'][i]} (GEO title Ca_No{n}). Differentiated embryonic heart; nearest in vivo tissue to our CV but much later, so role=other."])
for i in range(3):
    n = i + 1
    r.append([f"Tailbud_No{n}", "Tail bud (embryo)", "E10.5", "ICR mouse embryo tissue", str(n), "none", "other", f"GSM{gsm['TB'][i]}"])
EARLY = "GEO says age E10.0; paper Fig. 3 legend says {s} ('F_early, E9.75; H_early, E10.25')."
for i in range(3):
    n = i + 1
    r.append([f"LB_F_10_{n}", "Forelimb bud (embryo, early)", "E9.75 (GEO: E10.0)", "ICR mouse embryo forelimb bud", str(n), "Forelimb", "match",
              f"GSM{gsm['LF10'][i]}. " + EARLY.format(s="E9.75") + " Whole bud (mesenchyme + ectoderm)."])
for i in range(3):
    n = i + 1
    r.append([f"LB_H_10_{n}", "Hindlimb bud (embryo, early)", "E10.25 (GEO: E10.0)", "ICR mouse embryo hindlimb bud", str(n), "LBM", "match",
              f"GSM{gsm['LH10'][i]}. " + EARLY.format(s="E10.25") + " Whole bud. Hindlimb mapped to LBM because our untreated LBM looks hindlimb-like."])
for i in range(3):
    n = i + 1
    r.append([f"LB_F_10.5_{n}", "Forelimb bud (embryo)", "E10.5", "ICR mouse embryo forelimb bud", str(n), "Forelimb", "match", f"GSM{gsm['LF105'][i]}. Whole bud."])
for i in range(3):
    n = i + 1
    note = f"GSM{gsm['LH105'][i]}. Whole bud. Hindlimb mapped to LBM (our untreated LBM looks hindlimb-like)."
    if n == 2:
        note += " QC WARNING: outlier - ~7400 zero genes after ortholog mapping (others ~2000-2900), log-CPM correlation 0.64 with its replicates (others 0.99); e.g. Hand2 = 0. Recommend excluding."
    r.append([f"LB_H_10.5_{n}", "Hindlimb bud (embryo)", "E10.5", "ICR mouse embryo hindlimb bud", str(n), "LBM", "match", note])
for i in range(3):
    n = i + 1
    r.append([f"FACS_F-ag_No{n}", "mESC-derived forelimb-type bud mesenchyme (ES-FLB), FACS Hand2::mEGFP+", "day 9", "EB5 Hand2::mEGFP mESC aggregates; 1 uM all-trans RA on days 5-6; sorted day 9 (96 aggregates/sample)", str(n), "Forelimb", "match",
              f"GSM{gsm['FF'][i]}. In vitro, RA-induced forelimb identity (Tbx5+, Pitx1-) - same logic as our Forelimb (LBM + RA)."])
for i in range(3):
    n = i + 1
    r.append([f"FACS_H-ag_No{n}", "mESC-derived hindlimb-type bud mesenchyme (ES-HLB), FACS Hand2::mEGFP+", "day 9", "EB5 Hand2::mEGFP mESC aggregates; no RA; sorted day 9 (96 aggregates/sample)", str(n), "LBM", "match",
              f"GSM{gsm['FH'][i]}. In vitro default (no RA) hindlimb identity (Pitx1+, Tbx4+, Tbx5-), mapped to our untreated LBM."])
w(r, f"{B}/Mori2019/samples.tsv")
mk = [["PDGFRA", "Limb bud mesenchyme (ES-HLB, ES-FLB, E10.5 hindlimb bud)", "LBM;Forelimb",
       "Mori 2019, Fig. 1d,e legend: 'Hindlimb bud mesenchymal cells (Pitx1+, PDGFRa+)'; Fig. 2c legend: 'Forelimb bud mesenchymal cells (Tbx5+, PDGFRa+)'; Results: 'Pitx1-positive cells matured into mesenchymal cells expressing PDGFR (Fig. 1d, e)'"],
      ["IRX3", "Limb bud mesenchyme, anterior (ES-HLB and ES-FLB)", "LBM;Forelimb",
       "Mori 2019, Fig. 1e and Fig. 2c legends: 'A-P markers (A: Irx3, P: Hand2::mEGFP) are expressed in ES-HLB' / '... in ES-FLB cells'; Results: 'Irx3 and Hand2 that are anterior and posterior markers respectively, were expressed in the inner mesenchyme of ES-HLB'"]]
pd.DataFrame(mk, columns=["gene", "population", "our_group", "evidence"]).to_csv(f"{B}/Mori2019/markers.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ Nemec2017
DIRFL = "log2FC = log2(HL / FL): POSITIVE = higher in HINDLIMB (despite file name 'FLe105_vs_HLe110'). Verified: Pitx1 +9.22, Tbx4 +4.42, Tbx5 -11.48; logFC vs log2(mean HL CPM / mean FL CPM) r = 0.94, sign agrees for 100% of genes with |log2FC| > 1."
DIRKO = "log2FC = log2(Pitx1-KO / WT): POSITIVE = higher in Pitx1-null hindlimb (despite file name 'WT_vs_KO'). Verified: Pitx1 {p}, Tbx4 -1.21 (Tbx4 is known to drop in Pitx1-/- HL); logFC vs log2(mean KO CPM / mean WT CPM) r = {r}, sign agrees for 100% of genes with |log2FC| > 1."
r = [["HLe110", "Hindlimb bud (whole), wild type", "E11.0 (38-42 somites)", "CD1 mouse; ribo-depleted stranded RNA-seq", "3", "LBM", "match",
      "Numerator of FLe105_vs_HLe110. Stage-matched to FLe105 by morphology. Hindlimb mapped to LBM (our untreated LBM looks hindlimb-like). " + DIRFL, "FLe105_vs_HLe110", "positive log2FC = higher here"],
     ["FLe105", "Forelimb bud (whole), wild type", "E10.5 (33-36 somites)", "CD1 mouse; ribo-depleted stranded RNA-seq", "3", "Forelimb", "match",
      "Denominator of FLe105_vs_HLe110. " + DIRFL, "FLe105_vs_HLe110", "negative log2FC = higher here"],
     ["HLe110_Pitx1_KO", "Hindlimb bud, Pitx1-/-", "E11.0", "BALB/c background; ribo-depleted stranded", "3", "none", "other",
      "Numerator of HLe110_Pitx1_WT_vs_KO. Pitx1-null hindlimbs lose part of the HL program. " + DIRKO.format(p="-2.48", r="0.98"), "HLe110_Pitx1_WT_vs_KO", "positive log2FC = higher here"],
     ["HLe110_Pitx1_WT", "Hindlimb bud, wild-type littermates", "E11.0", "BALB/c background; ribo-depleted stranded", "3", "LBM", "other",
      "Denominator of HLe110_Pitx1_WT_vs_KO. " + DIRKO.format(p="-2.48", r="0.98"), "HLe110_Pitx1_WT_vs_KO", "negative log2FC = higher here"],
     ["HLe115_Pitx1_KO", "Hindlimb bud, Pitx1-/-", "E11.5", "BALB/c background; polyA stranded (rep3 unstranded)", "3", "none", "other",
      "Numerator of HLe115_Pitx1_WT_vs_KO. " + DIRKO.format(p="-2.05", r="0.97"), "HLe115_Pitx1_WT_vs_KO", "positive log2FC = higher here"],
     ["HLe115_Pitx1_WT", "Hindlimb bud, wild-type littermates", "E11.5", "BALB/c background; polyA stranded (rep3 unstranded)", "3", "LBM", "other",
      "Denominator of HLe115_Pitx1_WT_vs_KO. " + DIRKO.format(p="-2.05", r="0.97"), "HLe115_Pitx1_WT_vs_KO", "negative log2FC = higher here"]]
w(r, f"{B}/Nemec2017/samples.tsv", extra=["comparison", "direction"])
mk = [["RXFP1", "Hindlimb bud E11.0 (HL-restricted gene)", "LBM",
       "Nemec 2017, Results 'The HL and FL programs are defined by a limited number of limb type-restricted genes' (Fig. 1): Rxfp1 'shows HL-restricted expression' (restricted = log2FC > 3). Read from publisher page (not in PMC). In de.tsv: log2FC +7.66 (HL), FDR 3.9e-93."]]
pd.DataFrame(mk, columns=["gene", "population", "our_group", "evidence"]).to_csv(f"{B}/Nemec2017/markers.tsv", sep="\t", index=False)
