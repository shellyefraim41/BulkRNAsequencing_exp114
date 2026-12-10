// Builds Methods_RNAseq_analysis.docx: paper-style Methods for the Exp 114 bulk RNA-seq (steps 05-14).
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

// ---- Table S1: published datasets ----
const dsTable = table([2300, 2200, 4526], [
  ["Study", "Accession", "Populations used (matched group)"],
  ["Loh et al., 2016", "GEO GSE85066", "hESC; day-2 lateral mesoderm (LPM); day-3 cardiac mesoderm (CV)"],
  ["Yamada et al., 2021; 2022", "GEO GSE165620; GSE197373", "hiPSC; day-2 LPM (LPM); day-4 limb-bud-like mesenchyme (LBM)"],
  ["Nguyen et al., 2026", "GEO GSE310465", "hiPSC; LPM (LPM); limb mesenchyme progenitors (Forelimb)"],
  ["Hofbauer et al., 2021", "GEO GSE148025", "hPSC; mesoderm induction (LPM); cardiac mesoderm (CV); epicardial-protocol mesoderm (pSp-LPM)"],
  ["Schmidt et al., 2023", "GEO GSE209677", "hiPSC; heart-field mesoderm induction (LPM); first heart field (CV); RA-treated posterior second heart field (pSp-LPM)"],
  ["Okubo et al., 2021", "GEO GSE156394", "hiPSC; day-3 mesoderm and day-5 cardiac progenitors (CV)"],
  ["Palpant et al., 2017", "GEO GSE97080", "Day-5 cardiac progenitors (CV)"],
  ["Cliff et al., 2017; Colunga et al., 2019", "GEO GSE101655; GSE113090", "hESC; splanchnic mesoderm (CV); mesothelium-lineage progenitors (pSp-LPM)"],
  ["Mori et al., 2019 (mouse)", "GEO GSE126387", "Embryonic and ESC-derived forelimb (Forelimb) and hindlimb (LBM) bud mesenchyme"],
  ["Nemec et al., 2017 (mouse)", "GEO GSE100727", "Hindlimb vs forelimb buds (LBM vs Forelimb)"],
  ["Zeng et al., 2023 (scRNA-seq)", "GEO GSE155121", "Whole embryos, CS10 and CS12: lateral plate populations"],
  ["Xu et al., 2023 (scRNA-seq)", "GEO GSE157329", "Whole embryos, CS12-CS16: mesoderm, endothelial and limb bud cell types"],
  ["Zhang et al., 2023 (scRNA-seq)", "ArrayExpress E-MTAB-8813", "Limb buds, CS15-CS17: undifferentiated limb mesenchyme"],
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
  new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun("RNA sequencing and analysis")] }),

  P("**RNA sequencing.** Total RNA was extracted with [[RNA extraction kit]] from four biological replicates [[define replicate]] of ten conditions (40 samples): hPSCs (day 0); LPM, untreated or treated with RA or an RA antagonist (RAA) (day 2); and the day-4 products of the limb bud mesoderm protocol (LBM; with RA, Forelimb; with RAA, LBM+RAA) and of the cardiac protocol (CV; with RA, pSp-LPM; with RAA, CV+RAA). Libraries with 14-nt unique molecular identifiers (UMIs) were prepared with [[library kit]] and sequenced single-end (~94 nt) on an Illumina NovaSeq X ([[sequencing facility]])."),

  P("**Read processing.** Reads were aligned with STAR 2.7.11b (Dobin et al., 2013) to GRCh38 (Ensembl release 114) with the ERCC spike-in sequences, and PCR duplicates were removed using the UMIs [[deduplication tool]]. Uniquely mapped reads were assigned to genes with featureCounts (Rsubread 2.26.0; Liao et al., 2019) using the Ensembl 114 annotation (exons summarised per gene, forward strand). Samples had 10.1-12.5 million uniquely mapped reads, of which 80-83% were assigned to genes. ERCC spike-ins were not detected and were not used for normalisation."),

  P("**Differential expression.** Genes with at least 10 reads in at least 4 samples were retained (16,814 genes). Differential expression was tested with DESeq2 1.52.0 (Love et al., 2014) in one model of all 40 samples (design ~group), using Wald tests for pairwise comparisons and a likelihood-ratio test (~group vs ~1) for differences among groups. Genes with a Benjamini-Hochberg adjusted P < 0.05 (Benjamini and Hochberg, 1995) and |log2 fold change| > 1 were considered differentially expressed (DE). Fold changes for treatment comparisons and volcano plots were shrunk with apeglm 1.34.0 (Zhu et al., 2019). Analyses excluding the RAA groups used a model refitted on the remaining 28 samples. For principal component analysis (500 most variable genes) and heatmaps, counts were variance-stabilised; heatmaps show per-gene z-scores."),
  P("Group markers were protein-coding genes higher in one group than in every other group of the same differentiation route (adjusted P < 0.05 and log2 fold change > 1 in each comparison; mean normalised count ≥ 50), ranked by the smallest of these fold changes. Volcano plots label, on each side, the ten protein-coding DE genes with the smallest adjusted P (mean normalised count ≥ 30 in the higher group) and selected lineage genes. A HOX gene was considered expressed if its mean normalised count was ≥ 10 in at least one group, and different between groups if the likelihood-ratio test gave adjusted P < 0.05 with at least a 2-fold difference between the highest and lowest group means."),
  P("**RA response.** Within each lineage (LPM, LBM and CV), RA- and RAA-treated cells were compared with untreated cells and with each other. A gene DE between RA-treated and untreated cells was classed as a general RA-response gene if it is a known RA target or changed in the same direction in all three lineages, and as a lineage-dependent RA effect otherwise."),

  P("**Pathway and gene set analyses.** Wnt, BMP, FGF, RA and Hedgehog activity was scored per sample as the mean z-score of curated direct target genes (Supplementary Table [[n]]). Gene set enrichment analysis (Subramanian et al., 2005) was performed with fgsea 1.38.0 (Korotkevich et al., 2021) on genes ranked by the Wald statistic, using the curated target sets and pathway-related MSigDB Hallmark, C2 and GO biological process sets (msigdbr 26.1.1; Liberzon et al., 2015), for each differentiation step and each RA or RAA treatment. GO biological process over-representation (fgsea::fora; sets of 10-500 genes; background, all protein-coding genes tested) was assessed for genes higher in each group than in the mean of the other mesoderm groups, and for pairs of related groups (adjusted P < 0.05, log2 fold change > 1, mean normalised count ≥ 20)."),

  P("**Comparison with published hPSC-derived data.** Eleven bulk RNA-seq datasets of hPSC-derived mesoderm and mouse limb buds were obtained from GEO (Table S1). Because cell lines, library types and genome builds differ, values were compared only within each dataset: expression as log2(CPM + 1) (counts converted to counts per million, CPM; TPM, FPKM and CPM used as provided), change relative to each dataset's own hPSCs, and fold changes for equivalent comparisons (for example, forelimb vs hindlimb buds against Forelimb vs LBM). Similarity between our groups and published populations was measured as the Pearson correlation of their changes relative to hPSCs over the 2,000 genes most variable among our mesoderm groups. Mouse genes were mapped to one-to-one human orthologs with babelgene."),

  P("**Comparison with human embryo data.** Single-cell RNA-seq data of human embryos at Carnegie stages (CS) 10-12 (Zeng et al., 2023) and CS12-16 (Xu et al., 2023), and of limb buds at CS15-17 (Zhang et al., 2023), were summed per population (pseudobulk) and converted to CPM. The CS10 and CS12 embryos of Zeng et al. are not annotated, so their cells were clustered (normalisation to 10,000 UMIs per cell, log transformation, 2,000 variable genes, 30 principal components, k-means) and lateral plate populations were assigned by marker genes (HAND1, PITX1, HOXA10, PRRX1, TBX4). Similarity to the embryonic cell types of Xu et al. was measured as the Pearson correlation of relative profiles (log2(CPM + 1) centred within each dataset) over the 50 most specific genes of each embryonic cell type. Forelimb and hindlimb identity genes were protein-coding genes more than 1.3-fold higher in one limb in all five stage-matched forelimb-hindlimb pairs (at least 1.75-fold on average and ≥ 20 CPM), excluding genes without a known limb role. This gave seven hindlimb genes (PITX1, ISL1, TBX4, HOXC8-HOXC11) and seven forelimb genes (TBX5, EMX2, HOXB4, HOXB5, HOXC5, HOXA7, HOXD8). A forelimb-hindlimb score was calculated as the mean log2(CPM + 1) of the hindlimb genes minus that of the forelimb genes."),

  P("**Software and data availability.** Analyses were performed in R 4.6.2 with Bioconductor 3.23 (DESeq2 1.52.0, apeglm 1.34.0, Rsubread 2.26.0, fgsea 1.38.0 and ComplexHeatmap 2.28.0; Gu et al., 2016), and single-cell data were processed in Python 3.12. Code and curated gene lists are available at https://github.com/shellyefraim41/BulkRNAsequencing_exp114. Sequencing data have been deposited in GEO ([[accession]])."),

  new Paragraph({ spacing: { before: 200 }, children: [] }),
  LEGEND("Table S1. Published datasets used for comparison.", "Matched group: the group of this study compared with each population."),
  dsTable,

  H1("References"),
  ...refParas,
];


const doc = new Document({
  creator: "Exp 114",
  title: "RNA sequencing and analysis: methods",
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
