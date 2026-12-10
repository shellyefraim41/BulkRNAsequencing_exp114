// Builds Methods_RNAseq_analysis.docx: thesis Methods for the Exp 114 bulk RNA-seq (steps 05-14).
// Every parameter is taken from the analysis scripts (scripts/05_* ... scripts/14_*) and the dataset READMEs in
// 14_published_data_comparison/00_data/. Text in [[double brackets]] is a placeholder (highlighted yellow) for
// information that is not in the project files (kits, facility, accession), to be filled in by hand.
// Run: NODE_PATH=<folder with node_modules/docx> node scripts/methods/make_methods_doc.js
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, Table, TableRow, TableCell,
  WidthType, ShadingType, BorderStyle, LevelFormat, Footer, PageNumber,
} = require("docx");

const PROJ = "D:/Users/Shelly/RNA sequencing Exp 114";
const OUT = path.join(PROJ, "Methods_RNAseq_analysis.docx");
const FONT = "Aptos";

// ---- text helpers: **bold**, [[placeholder]] (yellow), gene symbols in italics ----
const GENES = ["HAND1", "HAND2", "FOXF1", "PRRX1", "PRRX2", "TWIST1", "MSX1", "SOX2", "NKX2-5", "GATA4", "WT1", "BARX1",
  "TBX5", "TBX4", "TBX6", "PITX1", "ISL1", "MEIS1", "MEIS2", "SHOX2", "EMX2", "LHX2", "LHX9", "HOXA5", "HOXA9", "HOXA10",
  "HOXA11", "HOXA13", "HOXD9", "HOXD10", "HOXD11", "HOXD13", "HOXB4", "HOXB5", "HOXC5", "HOXA7", "HOXD8", "HOXC8", "HOXC9",
  "HOXC10", "HOXC11", "GLI1", "PTCH1", "PTCH2", "HHIP", "FOXL1", "GREM1", "SHH", "TNNT2", "EPCAM", "TMEM88", "FZD10",
  "TFAP2A", "NR3C1", "SERPINF1", "NFIB", "EGFL6"];
const GENE_RE = new RegExp("(?<![A-Za-z0-9-])(" + GENES.map((g) => g.replace("-", "\\-")).join("|") + ")(?![A-Za-z0-9])", "g");
function geneRuns(t, base) {
  const out = []; let last = 0; let m; GENE_RE.lastIndex = 0;
  while ((m = GENE_RE.exec(t)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: t.slice(last, m.index), ...base }));
    out.push(new TextRun({ text: m[0], ...base, italics: true }));
    last = m.index + m[0].length;
  }
  if (last < t.length) out.push(new TextRun({ text: t.slice(last), ...base }));
  return out;
}
function runsOf(text, base = {}) {
  const out = [];
  for (const part of text.split(/(\*\*[^*]+\*\*|\[\[[^\]]+\]\])/)) {
    if (!part) continue;
    if (part.startsWith("**")) out.push(...geneRuns(part.slice(2, -2), { ...base, bold: true }));
    else if (part.startsWith("[[")) out.push(new TextRun({ text: "[" + part.slice(2, -2) + "]", ...base, highlight: "yellow" }));
    else out.push(...geneRuns(part, base));
  }
  return out;
}
const P = (text) => new Paragraph({ children: runsOf(text), spacing: { after: 140, line: 300 }, alignment: AlignmentType.JUSTIFIED });
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });
const B = (text) => new Paragraph({ numbering: { reference: "bullets", level: 0 }, children: runsOf(text), spacing: { after: 80, line: 280 } });
const LEGEND = (title, text) => new Paragraph({ children: [new TextRun({ text: title + " ", bold: true, size: 20 }), ...runsOf(text, { size: 20 })],
  spacing: { before: 80, after: 240, line: 260 }, alignment: AlignmentType.JUSTIFIED });
const NOTE = (text) => new Paragraph({ children: runsOf(text, { color: "6B6B6B", size: 20 }), spacing: { after: 160 },
  border: { left: { style: BorderStyle.SINGLE, size: 12, color: "B5C99A", space: 8 } }, indent: { left: 200 } });

const border = { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" };
const borders = { top: border, bottom: border, left: border, right: border };
function cell(text, w, head = false) {
  return new TableCell({ borders, width: { size: w, type: WidthType.DXA }, margins: { top: 70, bottom: 70, left: 100, right: 100 },
    shading: head ? { fill: "E3E7F1", type: ShadingType.CLEAR, color: "auto" } : undefined,
    children: [new Paragraph({ children: runsOf(text, { size: 18, bold: head }), spacing: { after: 0, line: 240 } })] });
}
function table(cols, rows) {   // cols in DXA, sum 9026 (A4, 1-inch margins)
  return new Table({ width: { size: cols.reduce((a, b) => a + b, 0), type: WidthType.DXA }, columnWidths: cols,
    rows: rows.map((r, i) => new TableRow({ tableHeader: i === 0, cantSplit: true, children: r.map((t, j) => cell(t, cols[j], i === 0)) })) });
}

// ---- tables ----
const groupTable = table([1500, 700, 2900, 3926], [
  ["Group", "Day", "Differentiation route and treatment", "Name in the sample sheet and code"],
  ["hPSC", "0", "Undifferentiated human pluripotent stem cells", "hPSC"],
  ["LPM", "2", "Lateral plate mesoderm", "LPM"],
  ["LPM+RA", "2", "Lateral plate mesoderm + retinoic acid (RA)", "LPM+RA"],
  ["LPM+RAA", "2", "Lateral plate mesoderm + RA antagonist (RAA)", "LPM+RAA"],
  ["LBM", "4", "Limb bud mesoderm protocol", "LBM"],
  ["Forelimb", "4", "Limb bud mesoderm protocol + RA", "LBM+RA"],
  ["LBM+RAA", "4", "Limb bud mesoderm protocol + RAA", "LBM+RAA"],
  ["CV", "4", "Cardiac protocol: cardiovascular mesoderm", "Cardiac"],
  ["pSp-LPM", "4", "Cardiac protocol + RA: posterior splanchnic lateral plate mesoderm", "Cardiac+RA (Gut Mesoderm)"],
  ["CV+RAA", "4", "Cardiac protocol + RAA", "Cardiac+RAA"],
]);

const bulkTable = table([1750, 1500, 1650, 1550, 2576], [
  ["Dataset", "Accession", "Cells", "Values used", "Populations compared (our group)"],
  ["Loh et al. 2016", "GEO GSE85066", "H7 hESC", "TPM", "hESC (reference); day-2 lateral mesoderm (LPM); day-3 GARP+ cardiac mesoderm (CV)"],
  ["Yamada et al. 2021", "GEO GSE165620", "414C2 hiPSC", "Read counts (total RNA)", "hiPSC (reference); day-2 LPM (LPM); day-4 LBM-like cells (LBM)"],
  ["Yamada et al. 2022", "GEO GSE197373", "hiPSC", "Read counts", "Day-4 PRRX1+ LBM-like cells (LBM)"],
  ["Nguyen et al. 2026", "GEO GSE310465", "hiPSC", "Read counts", "iPSC (reference); LPM (LPM); limb mesenchyme progenitors (Forelimb)"],
  ["Hofbauer et al. 2021", "GEO GSE148025", "WTC hiPSC, H9 hESC", "Read counts (3′ QuantSeq samples only)", "hPSC (reference); mesoderm induction (LPM); cardiac mesoderm, days 3.5-5.5 (CV); epicardium-protocol cardiac mesoderm (pSp-LPM)"],
  ["Schmidt et al. 2023", "GEO GSE209677", "WTC hiPSC", "Read counts", "hiPSC (reference); heart-field mesoderm induction (LPM); first heart field / left ventricle (CV); atrial, RA-treated posterior second heart field (pSp-LPM)"],
  ["Okubo et al. 2021", "GEO GSE156394", "409B2 hiPSC", "DESeq2-normalised counts", "hiPSC (reference); day-3 mesoderm and day-5 HAND1+ cardiac progenitors (CV)"],
  ["Palpant et al. 2017", "GEO GSE97080", "RUES2 hESC", "TPM", "Day-5 cardiac progenitor cells (CV); no hPSC sample"],
  ["Cliff et al. 2017; Colunga et al. 2019", "GEO GSE101655; GSE113090", "WA09 hESC", "FPKM; read counts", "hESC (reference); splanchnic mesoderm (CV); mesothelium-lineage MesoT cells (pSp-LPM)"],
  ["Mori et al. 2019", "GEO GSE126387", "Mouse ESC and mouse embryo", "CPM", "Embryo forelimb and hindlimb buds (E9.75-E10.5) and mESC-derived forelimb- and hindlimb-type bud mesenchyme (Forelimb, LBM)"],
  ["Nemec et al. 2017", "GEO GSE100727", "Mouse embryo", "Fold changes (edgeR)", "Hindlimb (E11.0) vs forelimb (E10.5) buds (LBM vs Forelimb)"],
]);

const embryoTable = table([1700, 1750, 2900, 1676, 1000], [
  ["Dataset", "Accession", "Tissue and stage", "Populations used", "Cells"],
  ["Zeng et al. 2023", "GEO GSE155121", "Whole embryos: CS10 (2 embryos, sequenced together) and CS12 (1 embryo)", "4 lateral plate populations defined here", "204-2,838"],
  ["Xu et al. 2023", "GEO GSE157329", "Whole embryos: CS12 (1 embryo), CS13-14 (3) and CS15-16 (3)", "Annotated mesoderm, endothelial and limb clusters, per stage", "50 or more per population"],
  ["Zhang et al. 2023", "ArrayExpress E-MTAB-8813 (CELLxGENE)", "Limb buds, PCW5.1-6.1 (CS15-17); forelimb only at PCW5.6 and 6.1", "Undifferentiated limb mesenchyme, per limb and stage", "3,497-9,504"],
]);

// ---- references (checked on PubMed; DOIs) ----
const refs = [
  ["Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57, 289-300.", "10.1111/j.2517-6161.1995.tb02031.x"],
  ["Cliff TS, Wu T, Boward BR, et al. (2017). MYC controls human pluripotent stem cell fate decisions through regulation of metabolic flux. Cell Stem Cell 21, 502-516.", "10.1016/j.stem.2017.08.018"],
  ["Colunga T, Hayworth M, Kreß S, et al. (2019). Human pluripotent stem cell-derived multipotent vascular progenitors of the mesothelium lineage have utility in tissue engineering and repair. Cell Reports 26, 2566-2579.", "10.1016/j.celrep.2019.02.016"],
  ["Dobin A, Davis CA, Schlesinger F, et al. (2013). STAR: ultrafast universal RNA-seq aligner. Bioinformatics 29, 15-21.", "10.1093/bioinformatics/bts635"],
  ["Gu Z, Eils R, Schlesner M (2016). Complex heatmaps reveal patterns and correlations in multidimensional genomic data. Bioinformatics 32, 2847-2849.", "10.1093/bioinformatics/btw313"],
  ["Hofbauer P, Jahnel SM, Papai N, et al. (2021). Cardioids reveal self-organizing principles of human cardiogenesis. Cell 184, 3299-3317.", "10.1016/j.cell.2021.04.034"],
  ["Korotkevich G, Sukhov V, Budin N, et al. (2021). Fast gene set enrichment analysis. bioRxiv 060012.", "10.1101/060012"],
  ["Liao Y, Smyth GK, Shi W (2019). The R package Rsubread is easier, faster, cheaper and better for alignment and quantification of RNA sequencing reads. Nucleic Acids Research 47, e47.", "10.1093/nar/gkz114"],
  ["Liberzon A, Birger C, Thorvaldsdóttir H, et al. (2015). The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Systems 1, 417-425.", "10.1016/j.cels.2015.12.004"],
  ["Loh KM, Chen A, Koh PW, et al. (2016). Mapping the pairwise choices leading from pluripotency to human bone, heart, and other mesoderm cell types. Cell 166, 451-467.", "10.1016/j.cell.2016.06.011"],
  ["Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15, 550.", "10.1186/s13059-014-0550-8"],
  ["Mori S, Sakakura E, Tsunekawa Y, et al. (2019). Self-organized formation of developing appendages from murine pluripotent stem cells. Nature Communications 10, 3802.", "10.1038/s41467-019-11702-y"],
  ["Nemec S, Luxey M, Jain D, et al. (2017). Pitx1 directly modulates the core limb development program to implement hindlimb identity. Development 144, 3325-3335.", "10.1242/dev.154864"],
  ["Nguyen L, Motoike S, Zujur D, et al. (2026). Embryonic lineage-specific iPSC-derived mesenchymal stem/stromal cells exhibit different morphologies and intrinsic functions. iScience 29, 114482.", "10.1016/j.isci.2025.114482"],
  ["Okubo C, Narita M, Inagaki A, et al. (2021). Expression dynamics of HAND1/2 in in vitro human cardiomyocyte differentiation. Stem Cell Reports 16, 1906-1922.", "10.1016/j.stemcr.2021.06.014"],
  ["Palpant NJ, Wang Y, Hadland B, et al. (2017). Chromatin and transcriptional analysis of mesoderm progenitor cells identifies HOPX as a regulator of primitive hematopoiesis. Cell Reports 20, 1597-1608.", "10.1016/j.celrep.2017.07.067"],
  ["Schmidt C, Deyett A, Ilmer T, et al. (2023). Multi-chamber cardioids unravel human heart development and cardiac defects. Cell 186, 5587-5605.", "10.1016/j.cell.2023.10.030"],
  ["Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS 102, 15545-15550.", "10.1073/pnas.0506580102"],
  ["Xu Y, Zhang T, Zhou Q, et al. (2023). A single-cell transcriptome atlas profiles early organogenesis in human embryos. Nature Cell Biology 25, 604-615.", "10.1038/s41556-023-01108-w"],
  ["Yamada D, Nakamura M, Takao T, et al. (2021). Induction and expansion of human PRRX1+ limb-bud-like mesenchymal cells from pluripotent stem cells. Nature Biomedical Engineering 5, 926-940.", "10.1038/s41551-021-00778-x"],
  ["Yamada D, Takao T, Nakamura M, et al. (2022). Identification of surface antigens that define human pluripotent stem cell-derived PRRX1+ limb-bud-like mesenchymal cells. International Journal of Molecular Sciences 23, 2661.", "10.3390/ijms23052661"],
  ["Zeng B, Liu Z, Lu Y, et al. (2023). The single-cell and spatial transcriptional landscape of human gastrulation and early brain development. Cell Stem Cell 30, 851-866.", "10.1016/j.stem.2023.04.016"],
  ["Zhang B, He P, Lawrence JEG, et al. (2023). A human embryonic limb cell atlas resolved in space and time. Nature 635, 668-678.", "10.1038/s41586-023-06806-x"],
  ["Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics 35, 2084-2092.", "10.1093/bioinformatics/bty895"],
];
const refParas = refs.map(([t, doi]) => new Paragraph({ spacing: { after: 100, line: 260 }, indent: { left: 360, hanging: 360 },
  children: [...runsOf(t, { size: 20 }), new TextRun({ text: " doi:" + doi, size: 20, color: "3C5488" })] }));

// ---- body ----
const body = [
  new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun("RNA sequencing and data analysis")] }),
  NOTE("Methods for the bulk RNA-seq experiment (Exp 114). Text in yellow brackets is information that is not in the analysis files and has to be filled in."),

  H1("Samples and sequencing"),
  P("RNA-seq was performed on ten groups of cells, four biological replicates each (40 samples; Table 1): undifferentiated hPSCs (day 0), lateral plate mesoderm with or without retinoic acid (RA) or an RA antagonist (RAA) (day 2), and the day-4 products of the limb bud mesoderm and cardiac protocols, each untreated, with RA or with RAA. [[Define a biological replicate, e.g. an independent differentiation.]] Total RNA was extracted with [[RNA extraction kit]]. Libraries were prepared with [[library kit]], which adds a 14-nt unique molecular identifier (UMI) to each molecule, and sequenced single-end (about 94 nt) on an Illumina NovaSeq X at [[sequencing facility]]."),
  LEGEND("Table 1. Sample groups.", "Four biological replicates per group. Four groups were renamed during the analysis: LBM + RA = Forelimb, Cardiac = CV, Cardiac + RA (first called Gut Mesoderm) = pSp-LPM and Cardiac + RAA = CV+RAA. The sample sheet and code keep the original names (right column); the data and statistics are the same."),
  groupTable,
  new Paragraph({ spacing: { after: 120 }, children: [] }),

  H1("Alignment, UMI deduplication and gene counts"),
  P("The sequencing facility aligned the reads with STAR 2.7.11b (Dobin et al., 2013) to the human genome GRCh38 (Ensembl release 114) together with the 92 ERCC spike-in sequences, and removed PCR duplicates using the UMIs [[deduplication tool]]. Reads were counted per gene from the deduplicated alignments with featureCounts (Rsubread 2.26.0; Liao et al., 2019), using the Ensembl 114 annotation with the ERCC sequences added. Exon reads were summed per Ensembl gene, and only uniquely mapped reads were counted. The library strand was determined by counting two samples in each of the three strand modes: about 52% of reads were assigned in the forward (sense) mode and about 5% in the reverse mode, so the libraries were counted as forward-stranded."),
  P("Each sample had 15.0-20.2 million alignments, of which 10.1-12.5 million were uniquely mapped. Of the uniquely mapped reads, 79.6-83.2% were assigned to a gene. Each sample had 13,647-14,502 genes with at least 10 reads; mitochondrial reads made up 7.2-13.1% and rRNA reads 3.3-8.0%. The ERCC spike-ins were essentially absent (about 110 of 17.8 million alignments in the first sample), so they were not used for normalisation."),

  H1("Normalisation, filtering and sample quality control"),
  P("All analyses were done in R 4.6.2 with Bioconductor 3.23. Genes with at least 10 reads in at least 4 samples were kept, and the ERCC spike-ins were removed, leaving 16,814 genes (13,623 protein-coding and 2,747 lncRNAs). Counts were normalised with the DESeq2 median-of-ratios size factors (Love et al., 2014). For PCA and heatmaps, counts were transformed with the DESeq2 variance-stabilising transformation (VST, blind to the design)."),
  P("To check the samples before testing, we ran a principal component analysis (PCA) on the 500 most variable genes after VST, computed Euclidean distances between samples, and checked that every sample's nearest neighbour was a replicate of the same group; this was true for all 40 samples. For the figures without the RAA groups, the VST and PCA were recomputed on the remaining 28 samples (7 groups), and again on the 24 mesoderm samples without hPSC, so that the left-out groups did not influence the gene selection or the axes."),

  H1("Differential expression"),
  P("Differential expression was tested with DESeq2 1.52.0 in one model of all 40 samples (design ~group). Pairwise comparisons between groups used Wald tests, and a likelihood-ratio test (~group against ~1) asked whether a gene differed between any of the groups. P-values were adjusted for multiple testing with the Benjamini-Hochberg method (Benjamini and Hochberg, 1995). A gene was called differentially expressed (DE) when the adjusted P-value (padj) was below 0.05 and the absolute log2 fold change was above 1. For the treatment comparisons and the volcano plots, log2 fold changes were shrunk with apeglm 1.34.0 (Zhu et al., 2019), which reduces the noisy fold changes of genes with low counts. Analyses without the RAA groups (GO enrichment and the HOX status without RAA) used a model refitted on those 28 samples only."),

  H2("Group marker genes"),
  P("Marker genes were found within a differentiation route: the classical route (hPSC, LPM, LBM, CV) and the RA route (hPSC, LPM, LPM+RA, LBM, Forelimb, CV, pSp-LPM). A marker of a group was a protein-coding gene that was higher in that group than in every other group of the route (padj < 0.05 and log2 fold change > 1 in each pairwise comparison) and expressed in that group (mean normalised count ≥ 50). Markers were ranked by the smallest of these fold changes, that is, by how far the group stands above the next-highest group, and the ten highest-ranked were shown as heatmaps of VST values scaled per gene (z-scores). In a second version, lncRNAs were ranked together with protein-coding genes, and each lncRNA was described by the protein-coding gene that overlaps it or lies nearest to it (GRCh38 coordinates). Each top marker was annotated from the literature with its known expression and function."),

  H2("Effects of RA and of the RA antagonist"),
  P("RA effects were tested in three matched sets of untreated, RA and RAA groups: LPM / LPM+RA / LPM+RAA (day 2), LBM / Forelimb / LBM+RAA (day 4) and CV / pSp-LPM / CV+RAA (day 4). In each set we compared RA with untreated, RAA with untreated and RA with RAA (apeglm-shrunken log2 fold changes). The DE genes of the RA-versus-untreated comparisons were divided into two classes. A gene was an **RA-response gene** if it is a known transcriptional target of RA in the literature, or if it was DE in the same direction in all three lineages (shared RA response). All other DE genes were taken as lineage-dependent effects of RA."),

  H2("Volcano plots"),
  P("Volcano plots show the apeglm-shrunken log2 fold change against -log10 padj (capped at 300). On each side we labelled the ten protein-coding DE genes with the smallest padj (ties broken by the larger fold change) that had a mean normalised count of at least 30 in the higher group. We also labelled chosen identity genes, whether DE or not: in LBM vs Forelimb, the forelimb genes TBX5 and MEIS1 and the hindlimb genes PITX1 and ISL1; in CV vs pSp-LPM, the cardiac genes NKX2-5 and GATA4 and the pSp-LPM candidate genes WT1 and BARX1. Each labelled gene was annotated from the literature with its general role, its relation to the lineage and, for the limb comparison, its known forelimb or hindlimb expression."),

  H1("Marker genes, HOX genes and bar plots"),
  P("Known lineage marker genes (a curated list of hPSC, lateral plate, cardiovascular, posterior splanchnic and limb bud mesoderm genes, with literature references) were shown as heatmaps of VST values scaled per gene across the samples shown. Selected markers (for example SOX2, HAND1, FOXF1, PRRX1, NKX2-5, HOXA5 and TBX5) were also shown as bar plots of normalised counts (group mean ± SD, with the four replicates as points)."),
  P("All 39 HOX genes were shown in order of paralog group (1 to 13) and, within each group, of cluster (A to D), as VST values scaled per gene. A HOX gene was called **not expressed** if its mean normalised count was below 10 in every group or if it was removed by the gene filter; such genes are drawn grey. A HOX gene **differed** between groups if the likelihood-ratio test gave padj < 0.05 and the highest group mean was at least twice the lowest. For the version without the RAA groups, the z-scores and the test were computed on the 28 remaining samples."),

  H1("Signalling pathway activity"),
  P("Wnt, BMP, FGF, RA and Hedgehog (SHH) activity were read out in two ways. First, for each pathway we curated a set of direct transcriptional target genes from the literature (for Hedgehog: GLI1, PTCH1, PTCH2 and HHIP), and scored each sample as the mean z-score of these genes (VST values scaled across all 40 samples). FOXF1, FOXL1 and GREM1, which are Hedgehog targets in some tissues but also lineage markers, were shown but not scored. Second, gene set enrichment analysis (GSEA; Subramanian et al., 2005) was run with fgsea 1.38.0 (Korotkevich et al., 2021) on all genes ranked by the DESeq2 Wald statistic. Nine comparisons were tested: the three differentiation steps (LPM vs hPSC, LBM vs LPM, CV vs LPM), RA vs untreated in each lineage, and RAA vs untreated in each lineage. The gene sets were the curated target sets and pathway-related sets from MSigDB (msigdbr 26.1.1; Liberzon et al., 2015): Hallmark, curated (C2: Reactome, KEGG, PID and the Wnt3a response set of Willert et al.) and GO biological process sets. Sets of 5-1,000 genes were tested (4-1,000 for Hedgehog, so that the 4-gene target set could be tested), and P-values were adjusted per comparison (Benjamini-Hochberg). Ligands, receptors and inhibitors of each pathway were shown as heatmaps for context."),

  H1("GO enrichment"),
  P("GO biological process enrichment was done without the RAA groups, with DESeq2 refitted on the 28 remaining samples. For each mesoderm group we took the genes higher in that group than the mean of the other five mesoderm groups (hPSC: higher than the mean of the six mesoderm groups), requiring padj < 0.05, log2 fold change > 1, protein-coding and a mean normalised count of at least 20 in the group. The same was done for seven pairs of groups, in both directions: LPM vs hPSC, LPM+RA vs LPM, LBM vs LPM, CV vs LPM, CV vs LBM, Forelimb vs LBM and pSp-LPM vs CV. Over-representation was tested with a hypergeometric test (fgsea::fora) against the MSigDB GO:BP sets of 10-500 genes, using all protein-coding genes in the model as the background, and adjusted with Benjamini-Hochberg. In the dot plots, a term was hidden if more than half of its overlapping genes (Jaccard index > 0.5) were shared with a higher-ranked term; all terms are listed in the tables."),

  H1("Comparison with published hPSC-derived datasets"),
  P("Published bulk RNA-seq data of hPSC-derived mesoderm (and two mouse limb bud datasets) were downloaded from GEO (Table 2). Because these datasets differ from ours in cell line, library type, genome build and laboratory, values were compared only within each dataset, and the within-dataset patterns were then compared between datasets. Expression was taken as log2(CPM + 1): read counts were converted to counts per million (CPM), TPM, FPKM and CPM were used as provided, and DESeq2-normalised counts were rescaled to CPM. For each population we calculated its change from the dataset's own undifferentiated hPSCs (mean log2(CPM + 1) of the population minus that of the hPSC samples). Where a dataset asked the same question as ours (for example, forelimb vs hindlimb buds against Forelimb vs LBM), the fold changes were compared directly. A correlation map gave the Pearson correlation between the change-from-hPSC profiles of our groups and of every published population, over our 2,000 most variable expressed genes present in both datasets. Gene identifiers were converted to current human gene symbols (Ensembl 114 and org.Hs.eg.db), and mouse genes were mapped to their one-to-one human orthologs (babelgene 22.9, orthologs supported by at least three databases)."),
  P("The comparison with Yamada et al. (2021), whose protocol our LPM and LBM protocols build on, was done in more detail for the matching stages (hPSC, day-2 LPM and day-4 LBM). Our counts were normalised with the size factors of the 40-sample model. We ran a PCA of both datasets together after centring each gene within its dataset, correlated the stage profiles of the two datasets, compared the log2 fold changes of each stage transition gene by gene, and drew heatmaps of marker and HOX genes scaled within each dataset."),
  LEGEND("Table 2. Published bulk RNA-seq datasets.", "Values were compared within each dataset only. The day-4 libraries of Yamada et al. (2021) and Yamada et al. (2022) are the same samples, so the two are not independent evidence. Hofbauer et al. (2021): only the QuantSeq 3′ samples were used."),
  bulkTable,
  new Paragraph({ spacing: { after: 120 }, children: [] }),

  H1("Comparison with human embryo single-cell data"),
  P("Three human embryo single-cell RNA-seq datasets were used (Table 3), all downloaded as raw UMI counts. For each population, UMI counts were summed over its cells (pseudobulk) and converted to CPM, and the percentage of cells with at least one UMI was recorded. Genes were matched to ours by Ensembl gene ID."),
  LEGEND("Table 3. Human embryo single-cell datasets.", "CS, Carnegie stage; PCW, post-conception week."),
  embryoTable,
  new Paragraph({ spacing: { after: 120 }, children: [] }),
  H2("Similarity to embryonic cell types"),
  P("To ask which embryonic cell type each of our six mesoderm groups (without hPSC and the RAA groups) resembles, we used the mesoderm and endothelial cell types of Xu et al. (2023), pooling numbered sub-clusters, leaving out undefined, low-quality and liver sinusoidal clusters, and keeping each cell type and stage with at least 50 cells. Similarity was the Pearson correlation of relative profiles: log2(CPM + 1) minus the mean of that gene within each dataset (across our six groups, and across all embryo cell types), so that differences between laboratories and platforms cancel out. The genes used were the 50 most specific genes of every embryo cell type (log2 CPM minus the median of the other cell types, at least 20 CPM) that were expressed in our cells (at least 10 CPM in one group). Sex-chromosome, ribosomal, mitochondrial, haemoglobin and liver or yolk-sac genes were removed, as they differ between embryos for reasons unrelated to cell identity. Because the CV and pSp-LPM cultures contain endothelial cells, the analysis was repeated without endothelial cell types and their genes."),
  H2("Limb identity"),
  P("For the limb comparison, our LPM, LBM and Forelimb groups were compared with lateral plate and limb bud populations of all three embryo datasets and with the hPSC-derived lateral plate of Loh et al. (2016) and Yamada et al. (2021). Xu et al.: forelimb (\"domain\") and hindlimb clusters, checked with TBX5 and PITX1. Zhang et al.: undifferentiated mesenchyme (Mes1-4, TransMes, ProxMes, DistalMes, ISL1+Mes, RDH10+DistalMes) per limb and stage, regions pooled. Zeng et al. provide no cell annotation, so we clustered the CS10 and CS12 embryos: cells with at least 1,000 UMIs, 500 genes and less than 15% mitochondrial UMIs were normalised to 10,000 UMIs per cell and log-transformed; the 2,000 most variable genes were scaled and reduced to 30 principal components, and cells were clustered by k-means (k = 40); the CS12 lateral plate and mesenchyme clusters were re-clustered (20 components, k = 16). Clusters were assigned by marker-gene CPM to CS10 lateral plate (HAND1 ≥ 50, TNNT2 < 300, EPCAM < 300, TBX6 < 100), CS10 posterior lateral plate (HAND1 ≥ 50, PITX1 ≥ 100, HOXA10 ≥ 30), CS12 flank lateral plate (HAND1 ≥ 500, PITX1 ≥ 300) and CS12 hindlimb field (PITX1 ≥ 300, PRRX1 ≥ 150, TBX4 ≥ 10, HAND1 < 500). Populations of fewer than 200 cells were not used."),
  P("Forelimb and hindlimb identity genes were defined from the five stage-matched forelimb / hindlimb pairs (Xu CS12, CS13-14, CS15-16; Zhang PCW5.6, PCW6.1) as protein-coding genes more than 1.3-fold higher in one limb in all five pairs, at least 1.75-fold higher on average and expressed at 20 CPM or more in that limb. Seven genes that passed but have no known role in limb identity were removed (TFAP2A, NR3C1, SERPINF1, NFIB and EGFL6 on the forelimb side; TMEM88, a general lateral plate gene, and FZD10 on the hindlimb side). This left seven hindlimb genes (PITX1, ISL1, TBX4, HOXC8-HOXC11) and seven forelimb genes (TBX5, EMX2, HOXB4, HOXB5, HOXC5, HOXA7, HOXD8). A forelimb-hindlimb score was calculated for every sample and population as the mean log2(CPM + 1) of the hindlimb genes minus that of the forelimb genes (0, neither programme; positive, hindlimb-like; negative, forelimb-like) and plotted against Carnegie stage. As a check, the first principal component of the same 14 genes in the 12 embryo limb bud populations (82.6% of the variance) correlated with the score at r = 0.997. Because the datasets differ in library type and the embryo values are pseudobulk, these comparisons were descriptive, and no statistical test was applied between datasets."),

  H1("Software and data availability"),
  P("R 4.6.2 and Bioconductor 3.23: Rsubread 2.26.0, DESeq2 1.52.0, apeglm 1.34.0, fgsea 1.38.0, msigdbr 26.1.1, org.Hs.eg.db 3.23.1, ComplexHeatmap 2.28.0 (Gu et al., 2016), circlize 0.4.18, ggplot2 4.0.3, cowplot 1.2.0 and openxlsx 4.2.9. The single-cell data were read and summed in Python 3.12 (numpy 2.1.2, scipy 1.16.0, pandas 3.1.1, h5py 3.16.0). The analysis code, curated gene lists with their references, the sample sheet and the gene count table are available at https://github.com/shellyefraim41/BulkRNAsequencing_exp114. Raw sequencing data: [[GEO accession]]."),

  H1("References"),
  ...refParas,
];

const doc = new Document({
  creator: "Exp 114",
  title: "RNA sequencing and data analysis: methods",
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", next: "Normal", run: { font: FONT, size: 34, bold: true, color: "1F2D4F" }, paragraph: { spacing: { before: 0, after: 160 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: FONT, size: 28, bold: true, color: "1F2D4F" }, paragraph: { spacing: { before: 320, after: 120 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: FONT, size: 24, bold: true, color: "3C5488" }, paragraph: { spacing: { before: 220, after: 100 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  numbering: { config: [{ reference: "bullets", levels: [{ level: 0, format: LevelFormat.BULLET, text: "\u2022", alignment: AlignmentType.LEFT,
    style: { paragraph: { indent: { left: 540, hanging: 270 } } } }] }] },
  sections: [{
    properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: [PageNumber.CURRENT], size: 18, color: "8C8C8C" })] })] }) },
    children: body,
  }],
});
Packer.toBuffer(doc).then((buf) => { fs.writeFileSync(OUT, buf); console.log("written", OUT); });
