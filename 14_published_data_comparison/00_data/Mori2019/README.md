# Mori2019: mESC-derived forelimb- and hindlimb-type limb bud mesenchyme vs embryonic tissues (MOUSE)

- **Paper**: Mori S, et al. *Self-organized formation of developing appendages from murine pluripotent stem cells.* Nat Commun 2019;10:3802.
- **PMID / PMCID**: 31444329 / PMC6707191
- **DOI**: 10.1038/s41467-019-11702-y
- **GEO**: GSE126387. Raw file: `raw/GSE126387_count_data.csv.gz`. Sample annotation: `raw/GSE126387_series_matrix.txt.gz`.

## Value type
**CPM-like normalized values, not raw counts.** GEO and the file name say "count data", but every column sums to exactly 1,000,000, and the values are non-integer. Processing was HISAT2 to mm10, then Cuffdiff 2.2.1 fragment estimates against the UCSC mm10 transcriptome, then edgeR. The values are written to `expr.tsv` exactly as provided, without re-normalization. After ortholog filtering each column sums to about 0.90 M.

## Gene mapping (mouse → human)
- `mouse_gene` holds the original mouse symbol. `gene` holds the human ortholog.
- Some mouse symbols were outdated, for example `Foxf1a` and `0610007C21Rik`. 3,596 of them were updated to their current MGI/NCBI symbol through a unique synonym in NCBI `Mus_musculus.gene_info.gz` (downloaded 2026-12-01). This was done only when the symbol was unknown to babelgene and the target symbol was not already in the file. The original symbol stays in `mouse_gene`.
- **Orthologs**: babelgene 22.9 (mouse, support ≥ 3 databases), **one-to-one only**. A mouse symbol had to map to exactly one human gene, and that human gene to exactly one mouse symbol.
  - Human pseudogene partners (Ens114 biotype `*pseudogene`) were removed before testing one-to-one.
  - Human symbols were renamed to their **Ensembl 114 names** (as in our data) via the human Ensembl ID.
  - Result: 16,290 one-to-one pairs.
- Kept: 15,887 rows. Dropped: 7,392 without a one-to-one ortholog. Of these, 5,101 symbols are not in babelgene at all (3,345 are Gm/Rik/LOC/Mir/Sno-type).
- **Clean-list genes lost**: NANOG, POU5F1, CRIPTO (TDGF1) and CFC1. Their mouse genes have more than one protein-coding human match in babelgene (NANOGP8, POU5F1B, CRIPTO3, CFC1B). None of them is expected in these tissues.

## Duplicates
- Three human symbols were each reached by two mouse rows and were **summed** (the values are additive CPM):
  - PALM2AKAP2 (Akap2 + Palm2)
  - DUX4 (Gm10391 + Gm10394)
  - CFAP47 (Gm7173 + Gm8787)
- `mouse_gene` lists both symbols, separated by `;`. Final: 15,884 genes.

## Samples and mapping (see `samples.tsv`)
| Samples | Population | our_group | role |
|---|---|---|---|
| FACS_F-ag_No1-3 | mESC-derived forelimb-type bud mesenchyme (RA d5–6), Hand2::mEGFP+ sorted, day 9 | Forelimb | match |
| LB_F_10_1-3, LB_F_10.5_1-3 | Embryo forelimb bud, early (E9.75 per paper; GEO says E10.0) and E10.5 | Forelimb | match |
| FACS_H-ag_No1-3 | mESC-derived hindlimb-type bud mesenchyme (no RA), Hand2::mEGFP+ sorted, day 9 | LBM | match |
| LB_H_10_1-3, LB_H_10.5_1-3 | Embryo hindlimb bud, early (E10.25 per paper; GEO says E10.0) and E10.5 | LBM | match |
| CA_No1-3 | Embryo heart, E10.5 | none | other |
| BA_No1-3, Tailbud_No1-3 | Branchial arch and tail bud, E10.5 | none | other |

- Hindlimb-type samples map to **LBM**, because our untreated LBM looks hindlimb-like (PITX1 high). Forelimb-type samples, in vitro and in vivo, map to **Forelimb** (LBM + RA).
- **There is no undifferentiated (mESC) reference sample** in this dataset, so it has no `reference` role. The paper's mESC qPCR controls were not sequenced.

## Caveats
- **Mouse data**, and the values are CPM, not counts. Compare after ortholog mapping and use rank- or correlation-based approaches.
- **LB_H_10.5_2 is an outlier and should probably be excluded.** It has about 7,400 zero genes, against about 2,000–2,900 in the other samples. Its log-CPM correlation with its replicates is 0.64, against 0.99 for the others. For example, Hand2 and Atraid are 0 in this sample.
- Embryo limb buds are whole buds (mesenchyme + ectoderm). The in vitro samples are sorted Hand2::mEGFP+ mesenchyme.
- The early-stage labels conflict. GEO says E10.0, and the paper's Fig. 3 legend says F_early = E9.75 and H_early = E10.25. `samples.tsv` gives both.

## Markers (`markers.tsv`)
Two genes are claimed by the paper for both ES-limb-bud mesenchyme types and are absent from our clean list:
- **PDGFRA**: "Hindlimb bud mesenchymal cells (Pitx1+, PDGFRα+)" and "Forelimb bud mesenchymal cells (Tbx5+, PDGFRα+)" (Fig. 1d,e and Fig. 2c).
- **IRX3**: the anterior limb bud marker, "A-P markers (A: Irx3, P: Hand2::mEGFP) are expressed in ES-HLB / ES-FLB" (Fig. 1e and Fig. 2c).

The forelimb vs hindlimb identity markers the paper uses (Tbx5; Tbx4, Pitx1) are already in our clean list.

Prepared with `code/prep_Colunga_Mori_Nemec.R` (expression/DE tables; one script for Colunga2019, Mori2019 and Nemec2017) and `code/meta_Colunga_Mori_Nemec.py` (samples/markers). The R script reads two helper files that were kept in the session scratchpad: an Ens114 gene_id/gene_name/biotype table extracted from `reference/Homo_sapiens.GRCh38.114.gtf.gz`, and NCBI `Mus_musculus.gene_info.gz` (https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/).
