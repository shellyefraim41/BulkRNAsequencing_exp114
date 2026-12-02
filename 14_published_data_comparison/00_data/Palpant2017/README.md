# Palpant2017: cardiac progenitors vs cardiogenic and hemogenic endothelium (GSE97080)

## Source
- Palpant NJ, Wang Y, Hadland B, ... Murry CE. *Chromatin and transcriptional analysis of mesoderm progenitor cells identifies HOPX as a regulator of primitive hematopoiesis.* Cell Rep 2017;20(7):1597-1608.
- PMID 28813672. PMCID PMC5576510. DOI [10.1016/j.celrep.2017.07.067](https://doi.org/10.1016/j.celrep.2017.07.067).
- The paper text was read from PMC.
- GEO: GSE97080 (SuperSeries-like: RNA-seq plus H3K4me3/H3K27me3 ChIP-seq). Only the RNA-seq part was used.
- Files in `raw/`:
  - `GSE97080_RNAseq_samples_TPM.txt.gz` (used)
  - `GSE97080_series_matrix.txt.gz`
- The ChIP-seq peak and bigWig files were not downloaded.

## Inclusion decision
The bulk RNA-seq part does contain hPSC-derived progenitor populations, so the dataset was included. All samples are **day-5 populations from RUES2 hESC**, grown as monolayers and not sorted:
- **CPC**: cardiac progenitor cells from cardiogenic (high Activin A) mesoderm followed by WNT inhibition
- **C-EC**: endothelial cells derived from cardiogenic mesoderm
- **H-EC**: endothelial cells derived from hemogenic (high BMP4) mesoderm

There are 2 biological replicates of each. There is **no undifferentiated hPSC sample** and no LPM-stage sample.

## Values
- **TPM**, as provided. The values were estimated with Isolator, an MCMC Bayesian transcript-abundance model.
- Library: TruSeq poly-A, HiSeq 2000.
- Build: **hg19**. The aligner is given as TopHat 1.3.3 in GEO and as GSNAP in the paper methods.
- The Ensembl version is not stated. The IDs are hg19-era Ensembl (about release 75).

## Gene IDs
- The source has 57,773 genes, each with an Ensembl ID and a gene_name.
- Symbols were assigned in this order:
  1. our Ens114 table: 39,710 genes
  2. org.Hs.eg.db unique ENSEMBL→SYMBOL: 2,014 genes
  3. **fallback to the source `gene_name`**, alias-updated as for Hofbauer2021: 16,049 genes whose IDs are retired or have no symbol in Ens114
- Duplicate symbols (1,776 extra rows) were **collapsed by taking the maximum TPM**. The `gene_id` column lists all contributing Ensembl IDs, separated by `;`.
- `TDGF1` appears as `CRIPTO`.
- **Final: 55,997 genes x 6 samples.**
- Sample columns were renamed from `CPC RNA-seq rep1` to `CPC_rep1`, and likewise for the others.

## Mapping (`samples.tsv`)

| our_group | role | samples |
|---|---|---|
| CV | match | CPC_rep1, CPC_rep2 (day-5 cardiac progenitors, no RA) |
| none | other | C-EC_rep1/2, H-EC_rep1/2 (day-5 endothelial populations) |

## Caveats
- **PECAM1 is absent from the source TPM table**, even though KDR and CDH5 are present. Other genes may be missing in the same way.
- The TPM values come from a different build (hg19) and a different quantifier (Isolator) than our data.
- There is no hPSC reference within the dataset.

## Marker file
`markers.tsv` contains TNNI1 for CV. The paper shows it as the cardiac-lineage structure/function gene in CPCs (Fig. 1F).

NKX2-5 is the other gene shown, but it is already in our clean list. The paper's ranked CPC regulator list (Fig. 3A / Table S4) is not given in the main text, so no other marker was added.

## Scripts
See `scripts/` (run log in `scripts/build_expr_log.txt`).
