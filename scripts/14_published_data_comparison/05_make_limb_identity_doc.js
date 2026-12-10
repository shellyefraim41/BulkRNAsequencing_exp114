// Builds Limb_identity_and_HOX_results_discussion.docx (Exp 114 thesis draft text)
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, ImageRun, Table, TableRow, TableCell,
  WidthType, ShadingType, BorderStyle, LevelFormat, Footer, PageNumber,
} = require("docx");

const PROJ = "D:/Users/Shelly/RNA sequencing Exp 114";
const OUT = path.join(PROJ, "14_published_data_comparison/08_limb_identity_V2/Limb_identity_and_HOX_results_discussion.docx");
const FIG_HEAT = path.join(PROJ, "14_published_data_comparison/08_limb_identity_V2/1_limb_identity_heatmap.png");
const FIG_SCORE = path.join(PROJ, "14_published_data_comparison/08_limb_identity_V2/3_FL_HL_score_vs_stage.png");
const FIG_HOX = path.join(PROJ, "new_names_06-13/09_Hox_genes/without_RAA/1_hox_all_by_paralog.png");

// ---- text helpers: gene symbols in italics, **bold** markup ----
const GENE_RE = /\b(HOX[A-D]\d{1,2}|Hox[a-d]\d{1,2}|TBX[45]|Tbx[45]|PITX1|Pitx1|ISL1|Isl1|Islet1|EMX2|Emx2|PRRX[12]|TWIST1|MSX1|HAND[12]|FOXF1|MEIS[12]|Meis[12]|SHOX2|LHX[29]|KRT8|KRT18|SHH|Fgf10|FGF10|EPIST|TNNT2|EPCAM|TBX6|TFAP2A|NR3C1|SERPINF1|NFIB|EGFL6|TMEM88|FZD10)\b/g;
function runsOf(text, base = {}) {
  const out = [];
  const parts = text.split(/(\*\*[^*]+\*\*)/);
  for (const part of parts) {
    if (!part) continue;
    const bold = part.startsWith("**") && part.endsWith("**");
    const t = bold ? part.slice(2, -2) : part;
    let last = 0; let m;
    GENE_RE.lastIndex = 0;
    while ((m = GENE_RE.exec(t)) !== null) {
      if (m.index > last) out.push(new TextRun({ text: t.slice(last, m.index), bold, ...base }));
      out.push(new TextRun({ text: m[0], italics: true, bold, ...base }));
      last = m.index + m[0].length;
    }
    if (last < t.length) out.push(new TextRun({ text: t.slice(last), bold, ...base }));
  }
  return out;
}
const P = (text, opts = {}) => new Paragraph({ children: runsOf(text, opts.run || {}), spacing: { after: 140, line: 300 }, alignment: AlignmentType.JUSTIFIED, ...opts.para });
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });
const H3 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_3, children: [new TextRun(t)] });
const B = (text) => new Paragraph({ numbering: { reference: "bullets", level: 0 }, children: runsOf(text), spacing: { after: 80, line: 280 } });
const NOTE = (text) => new Paragraph({ children: runsOf(text, { color: "6B6B6B", size: 20 }), spacing: { after: 120 },
  border: { left: { style: BorderStyle.SINGLE, size: 12, color: "B5C99A", space: 8 } }, indent: { left: 200 } });
const LEGEND = (title, text) => new Paragraph({ children: [new TextRun({ text: title + " ", bold: true, size: 20 }), ...runsOf(text, { size: 20 })],
  spacing: { after: 240, line: 260 }, alignment: AlignmentType.JUSTIFIED });
function IMG(file, wPx, hPx, maxW = 600) {
  const w = Math.min(maxW, wPx); const h = Math.round(hPx * w / wPx);
  return new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 120, after: 80 },
    children: [new ImageRun({ type: "png", data: fs.readFileSync(file), transformation: { width: w, height: h } })] });
}

// ---- summary table ----
const COLS = [1500, 2600, 2550, 2376];   // sum 9026 = A4 width minus 1 inch margins
const border = { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" };
const borders = { top: border, bottom: border, left: border, right: border };
function cell(text, w, head = false) {
  return new TableCell({ borders, width: { size: w, type: WidthType.DXA }, margins: { top: 80, bottom: 80, left: 110, right: 110 },
    shading: head ? { fill: "E3E7F1", type: ShadingType.CLEAR, color: "auto" } : undefined,
    children: [new Paragraph({ children: runsOf(text, { size: 19, bold: head }), spacing: { after: 0, line: 250 } })] });
}
const rowsData = [
  ["Group", "Shares with the embryo", "Lacks (present in embryo limb buds)", "Best description"],
  ["LPM (day 2)", "HAND1, FOXF1 like CS10 lateral plate and the Loh / Yamada LPM; FL-HL score about 0", "Any limb programme; also has posterior HOXA10-A13 not seen in embryo LPM", "Lateral plate mesoderm with a broad, partly posterior HOX code"],
  ["LBM (day 4)", "Mesenchyme (PRRX1, TWIST1, MSX1); PITX1 at hindlimb-bud level; HOXC8, HOXB8/B9 like CS10-12 posterior / flank LPM", "TBX4, HOXC9-C11, HOXA9-A11, HOXD9-D11, distal genes (LHX2, LHX9, HOXA13, HOXD13)", "PITX1+ posterior lateral-plate mesenchyme, before limb-bud outgrowth; not a hindlimb bud"],
  ["Forelimb (LBM + RA)", "TBX5 switched on; HOXB4 / HOXB5 at forelimb-bud level; MEIS1 / MEIS2 (proximal) up", "TBX5 at embryo level (5-20x lower), EMX2, HOXC5, limb-bud HOX9-11; has HOX1-3 genes that limb buds lack", "RA-anteriorised lateral-plate mesenchyme with partial forelimb-field features; not a forelimb bud"],
];
const summaryTable = new Table({ width: { size: 9026, type: WidthType.DXA }, columnWidths: COLS,
  rows: rowsData.map((r, i) => new TableRow({ tableHeader: i === 0, children: r.map((t, j) => cell(t, COLS[j], i === 0)) })) });

// ---- methods: embryo dataset table ----
const DCOLS = [1700, 1750, 2900, 1676, 1000];   // sum 9026
const dsRows = [
  ["Dataset", "Accession", "Tissue and stage", "Populations used", "Cells"],
  ["Zeng et al. 2023", "GEO GSE155121", "Whole embryos: CS10 (2 embryos, sequenced together) and CS12 (1 embryo)", "4 lateral plate populations defined here (Section 4.3)", "204-2,838"],
  ["Xu et al. 2023", "GEO GSE157329", "Whole embryos: CS12 (1 embryo), CS13-14 (3) and CS15-16 (3)", "Forelimb and hindlimb clusters, per stage", "297-16,048"],
  ["Zhang et al. 2023", "ArrayExpress E-MTAB-8813 (CELLxGENE)", "Limb buds, PCW5.1-6.1 (CS15-17); forelimb only at PCW5.6 and 6.1", "Undifferentiated limb mesenchyme, per limb and stage", "3,497-9,504"],
];
const datasetTable = new Table({ width: { size: 9026, type: WidthType.DXA }, columnWidths: DCOLS,
  rows: dsRows.map((r, i) => new TableRow({ tableHeader: i === 0, children: r.map((t, j) => cell(t, DCOLS[j], i === 0)) })) });

// ---- references (verified on PubMed; DOIs) ----
const refs = [
  ["Bertrand N, Roux M, Ryckebüsch L, Niederreither K, Dollé P, Moon A, Capecchi M, Zaffran S (2011). Hox genes define distinct progenitor sub-domains within the second heart field. Developmental Biology 353, 266-274.", "10.1016/j.ydbio.2011.02.029"],
  ["Burke AC, Nelson CE, Morgan BA, Tabin C (1995). Hox genes and the evolution of vertebrate axial morphology. Development 121, 333-346.", "10.1242/dev.121.2.333"],
  ["Deschamps J, Duboule D (2017). Embryonic timing, axial stem cells, chromatin dynamics, and the Hox clock. Genes & Development 31, 1406-1416.", "10.1101/gad.303123.117"],
  ["Forlani S, Lawson KA, Deschamps J (2003). Acquisition of Hox codes during gastrulation and axial elongation in the mouse embryo. Development 130, 3807-3819.", "10.1242/dev.00573"],
  ["Fromental-Ramain C, Warot X, Messadecq N, LeMeur M, Dollé P, Chambon P (1996). Hoxa-13 and Hoxd-13 play a crucial role in the patterning of the limb autopod. Development 122, 2997-3011.", "10.1242/dev.122.10.2997"],
  ["Hrycaj SM, Dye BR, Baker NC, Larsen BM, Burke AC, Spence JR, Wellik DM (2015). Hox5 genes regulate the Wnt2/2b-Bmp4-signaling axis during lung development. Cell Reports 12, 903-912.", "10.1016/j.celrep.2015.07.020"],
  ["Itou J, Kawakami H, Quach T, Osterwalder M, Evans SM, Zeller R, Kawakami Y (2012). Islet1 regulates establishment of the posterior hindlimb field upstream of the Hand2-Shh morphoregulatory gene network in mouse embryos. Development 139, 1620-1629.", "10.1242/dev.073056"],
  ["Kawakami Y, Marti M, Kawakami H, Itou J, Quach T, et al. (2011). Islet1-mediated activation of the β-catenin pathway is necessary for hindlimb initiation in mice. Development 138, 4465-4473.", "10.1242/dev.065359"],
  ["Kragesteen BK, Spielmann M, Paliou C, et al. (2018). Dynamic 3D chromatin architecture contributes to enhancer specificity and limb morphogenesis. Nature Genetics 50, 1463-1473.", "10.1038/s41588-018-0221-x"],
  ["Logan M, Tabin CJ (1999). Role of Pitx1 upstream of Tbx4 in specification of hindlimb identity. Science 283, 1736-1739.", "10.1126/science.283.5408.1736"],
  ["Loh KM, Chen A, Koh PW, et al. (2016). Mapping the pairwise choices leading from pluripotency to human bone, heart, and other mesoderm cell types. Cell 166, 451-467.", "10.1016/j.cell.2016.06.011"],
  ["Mercader N, Leonardo E, Azpiazu N, Serrano A, Morata G, Martínez C, Torres M (1999). Conserved regulation of proximodistal limb axis development by Meis1/Hth. Nature 402, 425-429.", "10.1038/46580"],
  ["Mercader N, Leonardo E, Piedra ME, Martínez-A C, Ros MA, Torres M (2000). Opposing RA and FGF signals control proximodistal vertebrate limb development through regulation of Meis genes. Development 127, 3961-3970.", "10.1242/dev.127.18.3961"],
  ["Minguillon C, Nishimoto S, Wood S, Vendrell E, Gibson-Brown JJ, Logan MPO (2012). Hox genes regulate the onset of Tbx5 expression in the forelimb. Development 139, 3180-3188.", "10.1242/dev.084814"],
  ["Mouilleau V, Vaslin C, Robert R, et al. (2021). Dynamic extrinsic pacing of the HOX clock in human axial progenitors controls motor neuron subtype specification. Development 148, dev194514.", "10.1242/dev.194514"],
  ["Naiche LA, Papaioannou VE (2003). Loss of Tbx4 blocks hindlimb development and affects vascularization and fusion of the allantois. Development 130, 2681-2693.", "10.1242/dev.00504"],
  ["Nelson CE, Morgan BA, Burke AC, et al. (1996). Analysis of Hox gene expression in the chick limb bud. Development 122, 1449-1466.", "10.1242/dev.122.5.1449"],
  ["Nishimoto S, Minguillon C, Wood S, Logan MPO (2014). A combination of activation and repression by a colinear Hox code controls forelimb-restricted expression of Tbx5 and reveals Hox protein specificity. PLoS Genetics 10, e1004245.", "10.1371/journal.pgen.1004245"],
  ["Nishimoto S, Wilde SM, Wood S, Logan MPO (2015). RA acts in a coherent feed-forward mechanism with Tbx5 to control limb bud induction and initiation. Cell Reports 12, 879-891.", "10.1016/j.celrep.2015.06.068"],
  ["O'Rahilly R, Gardner E (1975). The timing and sequence of events in the development of the limbs in the human embryo. Anatomy and Embryology 148, 1-23.", "10.1007/BF00315559"],
  ["Pellegrini M, Pantano S, Fumi MP, Lucchini F, Forabosco A (2001). Agenesis of the scapula in Emx2 homozygous mutants. Developmental Biology 232, 149-156.", "10.1006/dbio.2001.0159"],
  ["Prummel KD, Nieuwenhuize S, Mosimann C (2020). The lateral plate mesoderm. Development 147, dev175059.", "10.1242/dev.175059"],
  ["Rallis C, Bruneau BG, Del Buono J, Seidman CE, Seidman JG, Nissim S, Tabin CJ, Logan MPO (2003). Tbx5 is required for forelimb bud formation and continued outgrowth. Development 130, 2741-2751.", "10.1242/dev.00473"],
  ["Rankin SA, Han L, McCracken KW, et al. (2016). A retinoic acid-Hedgehog cascade coordinates mesoderm-inducing signals and endoderm competence during lung specification. Cell Reports 16, 66-78.", "10.1016/j.celrep.2016.05.060"],
  ["Scotti M, Kmita M (2012). Recruitment of 5' Hoxa genes in the allantois is essential for proper extra-embryonic function in placental mammals. Development 139, 731-739.", "10.1242/dev.075408"],
  ["Simeone A, Acampora D, Arcioni L, Andrews PW, Boncinelli E, Mavilio F (1990). Sequential activation of HOX2 homeobox genes by retinoic acid in human embryonal carcinoma cells. Nature 346, 763-766.", "10.1038/346763a0"],
  ["Simeone A, Acampora D, Nigro V, Faiella A, D'Esposito M, Stornaiuolo A, Mavilio F, Boncinelli E (1991). Differential regulation by retinoic acid of the homeobox genes of the four HOX loci in human embryonal carcinoma cells. Mechanisms of Development 33, 215-227.", "10.1016/0925-4773(91)90029-6"],
  ["Xu Y, Zhang T, Zhou Q, et al. (2023). A single-cell transcriptome atlas profiles early organogenesis in human embryos. Nature Cell Biology 25, 604-615.", "10.1038/s41556-023-01108-w"],
  ["Yamada D, Nakamura M, Takao T, et al. (2021). Induction and expansion of human PRRX1+ limb-bud-like mesenchymal cells from pluripotent stem cells. Nature Biomedical Engineering 5, 926-940.", "10.1038/s41551-021-00778-x"],
  ["Zakany J, Duboule D (2007). The role of Hox genes during vertebrate limb development. Current Opinion in Genetics & Development 17, 359-366.", "10.1016/j.gde.2007.05.011"],
  ["Zeng B, Liu Z, Lu Y, et al. (2023). The single-cell and spatial transcriptional landscape of human gastrulation and early brain development. Cell Stem Cell 30, 851-866.", "10.1016/j.stem.2023.04.016"],
  ["Zhang B, He P, Lawrence JEG, et al. (2023). A human embryonic limb cell atlas resolved in space and time. Nature 635, 668-678 (published online 2023; print issue 2024).", "10.1038/s41586-023-06806-x"],
];
const refParas = refs.map(([t, doi]) => new Paragraph({ spacing: { after: 100, line: 260 }, indent: { left: 360, hanging: 360 },
  children: [...runsOf(t, { size: 20 }), new TextRun({ text: " doi:" + doi, size: 20, color: "3C5488" })] }));

// ---- document body ----
const body = [
  new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun("Limb identity of LBM and Forelimb, and HOX codes across the differentiation")] }),
  new Paragraph({ children: [new TextRun({ text: "Draft text for the thesis: results, discussion and references. Exp 114 bulk RNA-seq.", italics: true, color: "6B6B6B" })], spacing: { after: 240 } }),
  NOTE("Units. Section 1 (comparison with published data) uses counts per million (CPM), group means of 4 replicates, so values can be put next to the embryo pseudobulk CPM. Section 3 (HOX panel of all groups) uses the DESeq2-normalised counts shown in that panel. The two scales differ (normalised counts are roughly 9-fold higher here), so numbers should not be compared between the two sections."),

  H1("1. Results: limb identity of LBM compared with human embryos and hPSC-derived cells"),
  H2("1.1 Approach"),
  P("To ask which embryonic cell type our day-4 LBM resembles, we compared our LPM (day 2), LBM (day 4) and Forelimb (LBM + RA, day 4) groups with two kinds of reference data (Fig. A). The first is hPSC-derived lateral plate from two published protocols: day-2 lateral mesoderm of Loh et al. (2016), which our LPM protocol builds on, and day-2 LPM, day-4 LBM-like cells and expanded PRRX1-high limb-bud-like cells (ExpLBM) of Yamada et al. (2021). The second is human embryo single-cell RNA-seq covering three windows: whole embryos at Carnegie stage (CS) 10 and CS12, before and at the start of limb-bud formation (Zeng et al., 2023); whole limb buds at CS12-16 (Xu et al., 2023); and limb-bud mesenchyme at CS15-17 (Zhang et al., 2023). In the human embryo the forelimb bud appears at CS12 and the hindlimb bud at CS13 (O'Rahilly and Gardner, 1975), so the Zeng data cover the lateral plate before the buds. Embryo cells were summed per population (pseudobulk). Our data and the embryo data are 3′ UMI libraries, whereas the Loh and Yamada libraries are full-length, so the comparison is read as on / off and order of magnitude rather than as exact levels."),

  H2("1.2 Lateral plate and limb-mesenchyme genes"),
  P("Our day-2 LPM expressed the lateral plate genes HAND1 (620 CPM) and FOXF1 (74 CPM), like the hPSC-derived LPM of Yamada et al. (854 and 234) and Loh et al. (132 and 8) and like the lateral plate of the CS10 embryo (199 and 36) (Prummel et al., 2020). By day 4, LBM had become mesenchymal: PRRX1 (259 CPM), TWIST1 (63) and MSX1 (740) were at the levels of embryonic limb buds (PRRX1 160-517, TWIST1 43-384). Unlike limb buds, LBM kept substantial HAND1 (290 CPM, against 26 or less in every limb bud but 199-1,025 in CS10-12 lateral plate), while the splanchnic gene FOXF1 fell (74 to 22). LBM is therefore a lateral-plate-derived mesenchyme that still carries a lateral plate signature. The day-4 LBM-like cells of Yamada et al. had the same profile (PRRX1 181, HAND1 213)."),

  H2("1.3 Forelimb and hindlimb identity genes"),
  P("We defined forelimb and hindlimb identity genes directly from the embryo data, as protein-coding genes that were higher in one limb than in the other in all five stage-matched forelimb / hindlimb pairs (Xu CS12, CS13-14, CS15-16; Zhang CS16, CS17). This gave seven hindlimb genes, PITX1, ISL1, TBX4 and HOXC8-HOXC11, and seven forelimb genes, TBX5, EMX2, HOXB4, HOXB5, HOXC5, HOXA7 and HOXD8 (Fig. A). These include the classical identity genes: TBX5 is required for forelimb bud formation (Rallis et al., 2003), and PITX1 acts upstream of TBX4 to specify hindlimb identity (Logan and Tabin, 1999); TBX4 and ISL1 are required for hindlimb outgrowth and initiation (Naiche and Papaioannou, 2003; Kawakami et al., 2011; Itou et al., 2012). The hindlimb HOXC10 and HOXC11 genes are also known to be hindlimb-restricted in the chick limb bud (Nelson et al., 1996). The additional forelimb genes have known roles in the forelimb field: HOX4 and HOX5 paralogs, expressed in the anterior lateral plate, switch on Tbx5 at the forelimb level, while caudal HOX proteins such as HOXC9 repress it behind this level (Minguillon et al., 2012; Nishimoto et al., 2014), and EMX2 is needed for the scapula (Pellegrini et al., 2001). The genes of the user-curated \"forelimb / proximal\" list other than TBX5 (MEIS1, MEIS2, SHOX2) were not higher in forelimb than hindlimb buds and are shown separately as proximal genes."),
  P("LBM expressed the main hindlimb gene PITX1 at hindlimb-bud level (375 CPM; hindlimb buds 124-699, forelimb buds 2-15), together with HOXC8 (22) and ISL1 (18), and did not express TBX5 (0.4 CPM). However, the rest of the hindlimb programme was absent: TBX4 (0 CPM; hindlimb buds 3-24), HOXC9 (1; hindlimb buds 16-123), HOXC10 (0.1; hindlimb buds 60-150) and HOXC11 (0; 6-32). Importantly, the embryo data show that PITX1 and HOXC8 are not limited to the hindlimb bud: both were already high in the posterior lateral plate of the CS10 embryo, before any bud exists (PITX1 138, HOXC8 188 CPM), and in the flank lateral plate of the CS12 embryo (PITX1 600, HOXC8 165). The genes LBM shares with the hindlimb therefore mark posterior lateral plate rather than a hindlimb bud, while the genes that mark the hindlimb field itself from CS12 onwards (TBX4 23, HOXC10 37 CPM in the CS12 hindlimb field) are missing."),
  P("Treating LBM with RA (Forelimb group) reversed most of the posterior features: PITX1 fell 9-fold (375 to 40 CPM) and HOXC8 fell to 2, while the forelimb-field genes HOXB4 (47) and HOXB5 (30) reached forelimb-bud levels (16-54) and TBX5 was switched on (9.5 CPM). TBX5 remained 5-20-fold below its level in embryonic forelimb buds (53-203 CPM), and the other forelimb genes EMX2 and HOXC5 stayed off and HOXA7 and HOXD8 low."),

  H2("1.4 HOX genes shared by all limb buds, trunk HOX genes and proximal / distal genes"),
  P("Besides the identity genes, every embryonic limb bud, fore or hind and at every stage, expressed the 5′ HOXA and HOXD genes of paralog groups 9-11 (HOXA9 at least 44 CPM and HOXA10 at least 61 CPM in every bud), which pattern the limb along its proximal-distal axis (Zakany and Duboule, 2007). These genes were essentially absent from LBM and Forelimb (HOXA9-A11 and HOXD9-D11 at 3 CPM or less). Instead, LBM expressed the trunk HOX genes HOXB8 (80 CPM) and HOXB9 (224), at the level of the CS10 lateral plate (HOXB9 140-283) and of the youngest buds (CS12, 20-95), whereas older buds had little or none (CS15-17, 3 or less). Distal limb genes (LHX2, LHX9, HOXA13, HOXD13; Fromental-Ramain et al., 1996) were absent from LBM and Forelimb. RA raised the proximal genes MEIS1 (8 to 89 CPM) and MEIS2 (85 to 517), as expected from RA's role as an activator of the proximal limb programme (Mercader et al., 1999, 2000). RA also raised the anterior genes HOXA1 (6 to 52) and HOXB1 (1 to 68), which are expressed in the CS10 lateral plate (82 and 92) but are low in all limb buds (8 or less)."),
  P("The day-4 LBM-like cells of Yamada et al. showed the same pattern as our LBM, with lower PITX1 (34 CPM) and no 5′ HOX genes. Only after expansion in culture (ExpLBM) did these cells turn on the limb-bud HOX genes (HOXA10 131, HOXA11 60, HOXD9 53 CPM) and a little HOXC9 and HOXC10 (13 and 8)."),

  IMG(FIG_HEAT, 2572, 2364, 600),
  LEGEND("Figure A. Limb identity genes in our cells, hPSC-derived lateral plate and human embryo lateral plate and limb buds.",
    "Heatmap of expression (colour, log2(CPM + 1); numbers, CPM) of lateral plate, limb mesenchyme, forelimb and hindlimb identity, limb-bud HOX, other HOX, proximal and distal genes. Columns, left to right: this study (LPM day 2, Forelimb = LBM + RA day 4, LBM day 4; mean of 4 replicates); Loh et al. (2016) day-2 lateral mesoderm (TPM); Yamada et al. (2021) day-2 LPM, day-4 LBM and expanded ExpLBM PRRX1-high cells; Zeng et al. (2023) whole-embryo lateral plate populations at CS10 and CS12; Xu et al. (2023) forelimb and hindlimb buds at CS12-16; Zhang et al. (2023) forelimb and hindlimb mesenchyme at CS15-17. Embryo values are pseudobulk (UMI counts summed per population). Forelimb / hindlimb identity genes are protein-coding genes higher in that limb in all five stage-matched embryo pairs. n/a, gene missing from the dataset's annotation."),

  H2("1.5 Position on the forelimb-hindlimb axis against developmental stage"),
  P("To summarise the identity genes in one number, we calculated a forelimb-hindlimb (FL-HL) score for each sample: the mean log2(CPM + 1) of the seven hindlimb genes minus the mean of the seven forelimb genes. A score of 0 means that neither set is expressed (or both equally), positive values are hindlimb-like and negative values forelimb-like. We plotted the score against Carnegie stage for the embryo populations, and placed the hPSC-derived samples, which have no Carnegie stage, in a separate panel (Fig. B)."),
  P("In the embryo, the score separated the limbs at every stage: hindlimb buds scored +1.5 to +3.4 and forelimb buds -3.1 to -4.8. The lateral plate before the buds was intermediate and depended on axial position: the CS10 lateral plate as a whole scored -1.0, while the PITX1+ posterior lateral plate of CS10 scored +0.84 and the flank lateral plate of CS12 +0.51. The CS12 hindlimb field, which already expresses TBX4 and HOXC10, scored +3.0, at the hindlimb-bud level."),
  P("All three hPSC-derived LPMs scored close to 0 (our LPM +0.24, Loh et al. +0.65, Yamada et al. +0.29). Their small positive values come mostly from ISL1, which in the early embryo is also a general lateral plate and second heart field gene, rather than from a hindlimb programme. LBM scored +0.75 (replicates +0.56 to +0.87). This places LBM on the hindlimb side, but at the level of the CS10 posterior lateral plate and the CS12 flank lateral plate, and below the CS12 hindlimb field and every hindlimb bud. The Forelimb group moved to the forelimb side (-1.08; replicates -1.25 to -0.98), a shift of about 1.8 units from LBM, but remained far from embryonic forelimb buds (-3.1 to -4.8). Yamada et al.'s day-4 LBM-like cells scored close to 0 (-0.15) and their expanded cells +0.26."),

  IMG(FIG_SCORE, 2600, 1360, 600),
  LEGEND("Figure B. Forelimb-hindlimb score of embryo lateral plate and limb buds by Carnegie stage, and of hPSC-derived samples.",
    "FL-HL score = mean log2(CPM + 1) of seven hindlimb identity genes (PITX1, ISL1, TBX4, HOXC8-HOXC11) minus the mean of seven forelimb identity genes (TBX5, EMX2, HOXB4, HOXB5, HOXC5, HOXA7, HOXD8); 0 = neither programme expressed. Left, human embryo populations at their Carnegie stage (Zeng et al. 2023, down-triangles; Xu et al. 2023, triangles; Zhang et al. 2023, squares); grey lines connect the same limb within a dataset; dashed lines show the mean score of our LPM, LBM and Forelimb groups. Right, hPSC-derived samples, which have no Carnegie stage (points, replicates; bar, mean). The slightly positive scores of the three LPMs come mainly from ISL1, which is also a general early lateral plate gene."),

  H1("2. Discussion: what are our cells, and what stage are they?"),
  H2("2.1 LBM is posterior lateral-plate mesenchyme, not a limb bud"),
  P("Three features place LBM before the limb bud. First, LBM is already mesenchymal (PRRX1, TWIST1, MSX1) but keeps the lateral plate gene HAND1, which limb buds have lost. Second, LBM has none of the genes that every human limb bud expresses from CS12 onwards, fore or hind: the 5′ HOXA and HOXD genes of paralog groups 9-11, which pattern the limb along its proximal-distal axis (Zakany and Duboule, 2007), and the distal genes LHX2, LHX9, HOXA13 and HOXD13. Third, LBM's HOX code is that of the trunk lateral plate: HOXB8 and HOXB9 are as high as in the CS10 lateral plate and in the youngest (CS12) buds, and are lost in older buds. Together with PITX1, HOXC8 and the absence of TBX5, this describes a PITX1+ posterior lateral-plate mesenchyme that has not yet started the limb-bud programme. The FL-HL score agrees: LBM sits with the posterior and flank lateral plate of CS10-12 embryos, not with the hindlimb field or hindlimb buds."),
  P("LBM should therefore not be called hindlimb. PITX1 is the strongest single hindlimb gene in the atlases, but in the embryo it is already expressed in posterior lateral plate before the hindlimb field forms, and the genes that are required to make a hindlimb, TBX4 (Naiche and Papaioannou, 2003) and ISL1 (Kawakami et al., 2011; Itou et al., 2012), are absent or low in LBM. A safer description is \"posterior (PITX1+) lateral-plate mesenchyme\" or \"pre-limb lateral-plate mesenchyme\"."),

  H2("2.2 What stage does LBM correspond to?"),
  P("The comparison places LBM before limb-bud outgrowth, which in the human embryo means CS12 or earlier for the forelimb level and CS13 or earlier for the hindlimb level (O'Rahilly and Gardner, 1975). Within that window the data do not give a single stage, and LBM does not match any one embryo population exactly. LBM resembles the CS10 posterior lateral plate and the CS12 flank lateral plate in PITX1, HOXC8 and the trunk HOXB genes, and in its FL-HL score. However, the CS10 posterior lateral plate already expresses HOXA9 (151 CPM), HOXA10 (78), HOXC9 (209) and HOXC10 (35), which LBM lacks, and it is still partly epithelial, whereas LBM is mesenchymal. LBM therefore combines a posterior gene (PITX1) at a level found at the hindlimb axial level with a HOX code that stops at paralog groups 8-9, that is, anterior to the hindlimb level, which in the embryo is marked by paralog 10 genes such as HOXC10 (Nelson et al., 1996)."),
  P("Such a mismatch is expected for cells made in culture. In the embryo, HOX genes are switched on one after another in the primitive streak and the axial progenitors, so that a cell's HOX code reflects both its time of origin and its position along the body (Forlani et al., 2003; Deschamps and Duboule, 2017). In hPSC-derived axial progenitors, the pace of this \"HOX clock\" is set by the signals in the medium, and can be slowed or accelerated by FGF and GDF11 (Mouilleau et al., 2021). The hindlimb restriction of PITX1 also does not depend on a hindlimb-only enhancer but on the three-dimensional conformation of the PITX1 locus, and changing this conformation is enough to switch PITX1 on in the forelimb (Kragesteen et al., 2018). PITX1 expression and the HOX code may therefore become uncoupled in culture. For these reasons the days in culture cannot be translated into a Carnegie stage, and the most accurate statement is that LBM is equivalent to the posterior lateral plate before limb-bud outgrowth, rather than to a particular stage."),

  H2("2.3 RA moves LBM towards a forelimb-like state, but only part of the way"),
  P("The Forelimb group shows that RA changes the axial identity of LBM in the direction expected from embryology. In the mouse, Tbx5 is activated in the forelimb field by HOX4 and HOX5 proteins together with RA and Wnt signalling, and is repressed behind the forelimb level by caudal HOX proteins such as HOXC9 (Minguillon et al., 2012; Nishimoto et al., 2014; Nishimoto et al., 2015). RA did exactly this in our cells: it lowered the caudal genes (HOXC8, HOXB9) and PITX1, raised HOXB4 and HOXB5 to forelimb-bud levels, and switched on TBX5. It also raised MEIS1 and MEIS2, in line with RA's role in specifying the proximal limb (Mercader et al., 2000). The forelimb state was, however, incomplete: TBX5 stayed 5-20-fold below embryonic forelimb buds, EMX2 and HOXC5 were not induced, the limb-bud HOX9-11 genes stayed off, and RA also switched on HOX1-3 genes (HOXA1, HOXB1, HOXA3) that are typical of more anterior lateral plate and are low in all limb buds. The Forelimb group is therefore best described as RA-anteriorised lateral-plate mesenchyme with partial forelimb-field features, not as a forelimb bud; its FL-HL score (-1.08) is on the forelimb side but far from the embryonic forelimb buds."),

  H2("2.4 Summary and implications for the next steps"),
  summaryTable,
  new Paragraph({ spacing: { after: 140 }, children: [] }),
  P("Taken together, our protocol produces lateral-plate mesoderm (day 2) and then a posterior, PITX1+ lateral-plate mesenchyme (LBM, day 4) that is competent to respond to RA with a shift towards forelimb identity, but neither LBM nor Forelimb has entered the limb-bud programme. The same is true for the day-4 LBM-like cells of Yamada et al. (2021), which turned on the limb-bud HOX genes (HOXA10, HOXA11, HOXD9) only after expansion in culture. This suggests that our day-4 cells are a pre-limb precursor state and that the limb-bud programme needs further signals or time. Practical read-outs for testing this in future experiments are the genes that separate the pre-limb lateral plate from limb buds in the embryo data: HOXA10, HOXA11 and HOXD10 (all limb buds), TBX4 and HOXC10 (hindlimb field and bud), TBX5 at embryonic level (forelimb), and LHX2 / LHX9 (limb-bud mesenchyme). Because these are bulk data, they cannot tell whether a gene is expressed in all cells or in a subpopulation; single-cell RNA-seq or immunostaining (for example PITX1 together with HOXC8 or TBX5) would show whether LBM and Forelimb are uniform."),

  H1("3. Results: HOX genes across all groups (separate panel)"),
  NOTE("This section goes with the HOX heatmap of all groups (Fig. C, without the +RAA groups). Values are DESeq2-normalised counts, as in that panel."),
  P("HOX genes give each cell an identity along the head-tail axis. They are expressed in nested domains, so the most posterior paralog group a population expresses indicates its axial level (Burke et al., 1995). We therefore used the HOX genes as a read-out of how uniform and reproducible each differentiation step was (Fig. C). Undifferentiated hPSCs expressed none of the 39 HOX genes (all at 13 normalised counts or less), so all HOX expression in the differentiated groups was induced during differentiation. 31 of the 39 genes differed between groups and the four replicates of each group showed the same pattern; the remaining eight (HOXD4, HOXC5, HOXD9, HOXC10, HOXD10, HOXC11, HOXC12, HOXD12) were barely expressed in any group."),
  P("Day-2 LPM switched on genes from all four HOX clusters. The HOXB cluster dominated, from HOXB2 to HOXB9 (for example HOXB6 2,182, HOXB9 1,979, HOXB8 1,065), but the 5′ HOXA genes were also expressed (HOXA10 148, HOXA13 483), with lower HOXA11, HOXC13 and HOXD13 (32-48). In the embryo, HOX genes are switched on in a 3′-to-5′ order in the primitive streak as it extends, starting with the HOXB genes (Forlani et al., 2003; Deschamps and Duboule, 2017). The broad expression of 3′ and 5′ genes after only two days suggests that this sequence is compressed in our protocol, and expression of paralog 13 genes in bulk could mean either that cells at different axial levels are mixed or that some cells co-express them. HOXA10, HOXA11 and HOXA13 together are characteristic of the allantois, the posterior extra-embryonic mesoderm (Scotti and Kmita, 2012), so part of the day-2 LPM may be posterior or extra-embryonic-like mesoderm, which would fit its very high HAND1. This is a hypothesis to test, and it makes the LPM step the least uniform in terms of axial identity."),
  P("By day 4, LBM had a narrower code. The 5′ HOXA genes were largely lost (HOXA13 483 to 51, HOXA10 148 to 5, HOXA11 32 to 0) and the 3′ HOXA genes were low (HOXA1 52, HOXA3 24, HOXA5 16), whereas the HOXB cluster up to HOXB9 was kept (HOXB9 2,006, HOXB8 720) together with HOXC8 (193) and HOXD8 (25). The most posterior genes expressed in LBM are therefore paralog groups 8-9, a trunk (flank) level, which is consistent with a single axial identity and fits the comparison with the embryo in Section 1."),
  P("RA shifted the HOX code anteriorly in every lineage, as expected from the colinear response of HOX clusters to RA, in which 3′ genes are activated first and at the lowest doses (Simeone et al., 1990; Simeone et al., 1991). Early genes went up (HOXA1 91 to 1,632 and HOXB1 3 to 141 from LPM to LPM+RA; HOXB1 10 to 622 from LBM to Forelimb; HOXA1 37 to 553 and HOXA4 15 to 114 from CV to pSp-LPM) and late genes went down (HOXC8 164 to 32, 193 to 18 and 590 to 39; HOXA13 483 to 312, 51 to 2 and 214 to 49 in the same three pairs). In the Forelimb group, RA raised the forelimb-field genes HOXA4 (4 to 76), HOXB4 (154 to 433) and HOXA5 (16 to 343) and lowered the caudal HOXB9 (2,006 to 676) and HOXC8 (193 to 18), the combination that allows Tbx5 expression in the embryo (Minguillon et al., 2012; Nishimoto et al., 2014). pSp-LPM had the highest HOXA2-HOXA5 and HOXB4 of all groups (HOXA4 114, HOXB4 462, HOXA5 744), the RA-induced HOX4/5 code of the foregut lateral plate and lung mesenchyme (Rankin et al., 2016; Hrycaj et al., 2015)."),
  P("One result was unexpected. CV had a trunk-level code (HOXB9 2,952, HOXB8 1,379, HOXC8 590, HOXA9 222, HOXA10 177), whereas heart progenitors in the embryo are largely HOX-negative and only the posterior second heart field expresses the anterior genes Hoxa1, Hoxb1 and Hoxa3 (Bertrand et al., 2011). Because day-2 LPM already has this code, it is probably carried over from the LPM step, and it may also reflect the endothelial cells present in the CV cultures."),
  P("Overall, the HOX genes indicate that each differentiation step is reproducible and that the responses to RA follow the expected rules. Two points argue for caution: the day-2 LPM expresses a broad and partly posterior HOX code that may reflect a mixture of axial or extra-embryonic identities, and the CV group carries a trunk HOX code that heart progenitors normally lack. Single-cell data would be needed to tell whether these reflect mixed populations."),

  IMG(FIG_HOX, 1647, 1568, 520),
  LEGEND("Figure C. HOX genes across all groups.",
    "Heatmap of all 39 HOX genes ordered by paralog group (1 to 13) and, within each group, HOXA to HOXD, in hPSC (day 0), LPM and LPM+RA (day 2), LBM, Forelimb, CV and pSp-LPM (day 4); four replicates per group. Colour, z-score of variance-stabilised expression per gene; grey, not expressed (too few reads to test). Bars on the right, highest group mean (log2 normalised count + 1)."),

  H1("4. Methods: comparison with published datasets (Figures A and B)"),
  H2("4.1 Our data"),
  P("For each sample, the read counts per gene (GRCh38, Ensembl 114; see the main Methods) were converted to counts per million (CPM) using the total of all counted reads in that sample. CPM values were averaged over the four replicates of each group: LPM (day 2), LBM (day 4) and Forelimb (LBM + RA, day 4)."),

  H2("4.2 Published hPSC-derived lateral plate"),
  P("Two published datasets were used, both from differentiation protocols on which our LPM protocol builds. Loh et al. (2016; GEO GSE85066) provide bulk RNA-seq of H7 hESC-derived populations as transcripts per million (TPM, RSEM). We used the two replicates of day-2 lateral mesoderm (D2LtM). Ensembl gene IDs were mapped to gene symbols (Ensembl 114 annotation first, then org.Hs.eg.db). Rows with the same symbol were collapsed by taking the maximum value, and each sample was rescaled to sum to 10^6. Yamada et al. (2021; GEO GSE165620) provide raw read counts of hiPSC-derived cells (total RNA, aligned to hg19 with HISAT2 and counted with featureCounts). We used day-2 LPM, day-4 LBM-like cells and expanded PRRX1-high LBM cells (ExpLBM, passage 4-5), two replicates each, and converted them to CPM. Outdated gene symbols were replaced when org.Hs.eg.db gave exactly one current symbol."),

  H2("4.3 Human embryo single-cell datasets"),
  P("Three single-cell RNA-seq datasets (10x Genomics, UMI counts) were used to cover the lateral plate before limb-bud formation and the limb buds themselves (Table M1). All three were downloaded as raw UMI count matrices."),
  datasetTable,
  LEGEND("Table M1. Human embryo datasets.", "Cells, range of cell numbers per population shown in Figure A. CS, Carnegie stage; PCW, post-conception week."),
  P("Xu et al. (2023). We used the authors' cell annotation. Limb clusters annotated as \"domain\" were taken as forelimb and those annotated as \"hindlimb\" as hindlimb. This assignment was checked with marker genes: the forelimb clusters expressed TBX5 (about 30-160 CPM) with little PITX1, and the hindlimb clusters expressed PITX1 (about 100-600 CPM), ISL1 and HOXC10. Clusters were pooled per limb and stage."),
  P("Zhang et al. (2023). We used the lateral-plate-derived limb cells (CELLxGENE dataset \"lpm_scRNAseq\") and kept only undifferentiated mesenchyme (cell types Mes1-4, TransMes, ProxMes, DistalMes, ISL1+Mes and RDH10+DistalMes) up to PCW6.1, pooling the proximal, middle and distal regions per limb and stage. Stages were converted to Carnegie stages as PCW5.1 = CS15, PCW5.4 and PCW5.6 = CS16, and PCW6.1 = CS17. The forelimb was sampled only at PCW5.6 and PCW6.1. The PCW5.6 samples were sequenced with 10x 5′ chemistry and the others with 3′ chemistry."),
  P("Zeng et al. (2023). The published data contain raw UMI counts and the sample of origin, but no cell-type annotation, so we clustered the two whole-embryo samples that cover the stages before the limb buds: PCW3 (CS10, two embryos sequenced together) and PCW4 (CS12, one embryo). Carnegie stages were taken from Zeng et al. (2023, Figure 1A). Cells with at least 1,000 UMIs, at least 500 detected genes and less than 15% mitochondrial UMIs were kept. Counts were normalised to 10,000 UMIs per cell and log-transformed. The 2,000 most variable genes (normalised dispersion within 20 bins of mean expression, mitochondrial genes excluded) were scaled, with values clipped at 10, and reduced to 30 principal components. Cells were then clustered by k-means (k = 40, k-means++ initialisation). To separate the lateral plate from the hindlimb field at CS12, the eight lateral plate and mesenchyme clusters of the CS12 embryo were clustered again in the same way (20 principal components, k = 16). UMI counts were summed per cluster, and clusters were assigned to four populations by marker-gene CPM:"),
  B("**CS10 lateral plate:** HAND1 ≥ 50 CPM, with TNNT2 < 300 (heart), EPCAM < 300 (epithelia) and TBX6 < 100 (paraxial mesoderm), excluding the posterior cluster below (8 clusters, 2,838 cells)."),
  B("**CS10 posterior lateral plate:** HAND1 ≥ 50, PITX1 ≥ 100 and HOXA10 ≥ 30 CPM (1 cluster, 563 cells)."),
  B("**CS12 flank lateral plate:** HAND1 ≥ 500 and PITX1 ≥ 300 CPM (1 sub-cluster, 204 cells)."),
  B("**CS12 hindlimb field:** PITX1 ≥ 300, PRRX1 ≥ 150 and TBX4 ≥ 10 CPM, with HAND1 < 500 CPM (619 cells)."),
  P("The population names are ours. Because they were defined by marker-gene thresholds, they are approximations of the corresponding embryonic tissues."),

  H2("4.4 Pseudobulk expression and gene matching"),
  P("For every embryo population, UMI counts were summed over all its cells (pseudobulk) and converted to CPM using all genes in the dataset. The percentage of cells with at least one UMI was also recorded for each gene. Populations with fewer than 200 cells were not used; all populations shown had at least 204 cells. Genes were matched between our data and the embryo datasets by Ensembl gene ID (by symbol for Zeng et al. when the ID was missing), and to the Loh and Yamada datasets by gene symbol. Only protein-coding genes (Ensembl 114 biotype) were analysed. A gene absent from a dataset's annotation is shown as n/a."),
  P("Our data and the embryo data are 3′ UMI libraries, whereas the Loh (full-length) and Yamada (total RNA) data are not. The embryo values are pseudobulk sums of single cells, and ours are bulk RNA-seq of whole cultures. The comparison was therefore descriptive: expression was read as present or absent and by order of magnitude, and no statistical test was applied between datasets."),

  H2("4.5 Heatmap (Figure A)"),
  P("Genes were arranged in blocks: lateral plate (HAND1, FOXF1); limb mesenchyme (PRRX1, PRRX2, TWIST1); forelimb and hindlimb identity genes (Section 4.6); limb-bud HOX genes expressed in every embryonic limb bud (HOXA9-A11, HOXD9-D11); other HOX genes expressed at 10 CPM or more in at least one of our groups; proximal genes (MEIS1, MEIS2, SHOX2); and distal genes (MSX1, LHX2, LHX9, HOXA13, HOXD13). Within blocks, HOX genes were ordered by paralog group and then by cluster (A to D). The colour shows log2(CPM + 1) and the number in each cell shows CPM. The heatmap was drawn with ComplexHeatmap."),

  H2("4.6 Forelimb and hindlimb identity genes"),
  P("Identity genes were defined from the embryo limb buds alone, using the five stage-matched forelimb / hindlimb pairs: Xu et al. at CS12, CS13-14 and CS15-16, and Zhang et al. at PCW5.6 (CS16) and PCW6.1 (CS17). A protein-coding gene was called a hindlimb (or forelimb) identity gene if it met all three of these conditions:"),
  B("it was more than 1.3-fold higher in that limb in all five pairs;"),
  B("it was at least 1.75-fold higher on average (mean log2 fold change ≥ 0.8);"),
  B("it was expressed at 20 CPM or more in at least one bud of that limb."),
  P("Seven genes passed this rule but have no known role in limb identity, and were removed: TFAP2A, NR3C1, SERPINF1, NFIB and EGFL6 on the forelimb side, which may reflect the forelimb being developmentally ahead of the hindlimb at the same stage; and TMEM88 and FZD10 on the hindlimb side. TMEM88 is a general lateral plate and cardiac gene (100-360 CPM in every hPSC-derived LPM), and keeping it would have pushed every LPM sample towards the hindlimb side. The final sets were seven hindlimb genes (PITX1, ISL1, TBX4, HOXC8, HOXC9, HOXC10, HOXC11) and seven forelimb genes (TBX5, EMX2, HOXB4, HOXB5, HOXC5, HOXA7, HOXD8)."),

  H2("4.7 Forelimb-hindlimb score (Figure B)"),
  P("For each sample or embryo population, the forelimb-hindlimb (FL-HL) score was calculated as the mean log2(CPM + 1) of the seven hindlimb genes minus the mean log2(CPM + 1) of the seven forelimb genes. A score of 0 means that neither programme is expressed (or both equally). Positive scores are hindlimb-like and negative scores forelimb-like. Embryo populations were plotted at their Carnegie stage, with Xu CS13-14 at 13.5 and CS15-16 at 15.5. The two Zhang CS16 samples (PCW5.4 and PCW5.6) were drawn at 15.8 and 16.2 so that they do not overlap. hPSC-derived samples have no Carnegie stage and were shown in a separate panel, one point per replicate."),
  P("As a check, we ran a principal component analysis of the same 14 genes in the 12 embryo limb-bud populations. The first principal component explained 82.6% of the variance and correlated with the FL-HL score (r = 0.997). We did not use the principal component to place the other samples: a sample that lacks most of the genes, such as early LPM, would then be placed according to the embryo mean rather than at 0."),

  H2("4.8 Software"),
  P("The single-cell data were read, clustered and summed in Python 3.12 (numpy 2.1.2, scipy 1.16.0, pandas 3.1.1, h5py 3.16.0). All other analyses were done in R 4.6.2 with ComplexHeatmap 2.28.0, circlize 0.4.18, ggplot2 4.0.3, cowplot 1.2.0, openxlsx 4.2.9 and org.Hs.eg.db 3.23.1. Code: scripts/14_published_data_comparison/04_limb_identity_V2.R (figures and tables) and the preparation scripts in 14_published_data_comparison/00_data/. All values shown are in 14_published_data_comparison/08_limb_identity_V2/limb_identity_V2.xlsx."),

  H1("References"),
  ...refParas,
];

const doc = new Document({
  creator: "Exp 114",
  title: "Limb identity and HOX codes: results and discussion",
  styles: {
    default: { document: { run: { font: "Aptos", size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", next: "Normal", run: { font: "Aptos", size: 34, bold: true, color: "1F2D4F" }, paragraph: { spacing: { before: 0, after: 120 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: "Aptos", size: 28, bold: true, color: "1F2D4F" }, paragraph: { spacing: { before: 360, after: 140 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: "Aptos", size: 24, bold: true, color: "3C5488" }, paragraph: { spacing: { before: 240, after: 100 }, keepNext: true, outlineLevel: 1 } },
      { id: "Heading3", name: "Heading 3", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: "Aptos", size: 22, bold: true }, paragraph: { spacing: { before: 200, after: 80 }, keepNext: true, outlineLevel: 2 } },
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
