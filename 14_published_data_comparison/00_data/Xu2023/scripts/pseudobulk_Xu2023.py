# Xu et al. 2023 Nat Cell Biol (GSE157329), human embryos CS12-16, 10x scRNA-seq.
# Streams the raw count matrix (genes x cells, MatrixMarket) once and sums UMIs per
# population = final_annotation x stage x embryo ("pseudobulk"); also counts cells with > 0 UMIs per gene.
# Usage: python -I pseudobulk_Xu2023.py <raw_dir> <out_dir>
import sys, gzip, os
import numpy as np, pandas as pd

raw, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
cells = pd.read_csv(os.path.join(raw, "GSE157329_cell_annotate.txt.gz"), sep="\t")
genes = pd.read_csv(os.path.join(raw, "GSE157329_gene_annotate.txt.gz"), sep="\t")
cells["key"] = cells["final_annotation"] + " | " + cells["stage"] + " | " + cells["embryo"]
keys = pd.Index(sorted(cells["key"].unique()))
cell_grp = keys.get_indexer(cells["key"]).astype(np.int64)        # cell (0-based) -> population
G, NG = len(keys), len(genes)
sums = np.zeros(NG * G); det = np.zeros(NG * G)

with gzip.open(os.path.join(raw, "GSE157329_raw_counts.mtx.gz"), "rt") as fh:
    while True:                                                    # skip header comments
        line = fh.readline()
        if not line.startswith("%"): break
    nr, nc, nnz = map(int, line.split())
    assert nr == NG and nc == len(cells), (nr, nc, NG, len(cells))
    done = 0
    for ch in pd.read_csv(fh, sep=" ", header=None, names=["g", "c", "v"],
                          dtype={"g": np.int64, "c": np.int64, "v": np.float64}, chunksize=20_000_000):
        idx = (ch["g"].to_numpy() - 1) * G + cell_grp[ch["c"].to_numpy() - 1]
        sums += np.bincount(idx, weights=ch["v"].to_numpy(), minlength=NG * G)
        det  += np.bincount(idx, minlength=NG * G)
        done += len(ch); print(f"{done / nnz:.0%}", flush=True)

cols = list(keys)
pd.DataFrame(sums.reshape(NG, G), index=genes["gene_id"], columns=cols).astype(np.int64)\
  .to_csv(os.path.join(out, "pseudobulk_counts.tsv.gz"), sep="\t")
pd.DataFrame(det.reshape(NG, G), index=genes["gene_id"], columns=cols).astype(np.int64)\
  .to_csv(os.path.join(out, "pseudobulk_cells_detected.tsv.gz"), sep="\t")
meta = cells.groupby("key").agg(system=("developmental system", "first"), annotation=("final_annotation", "first"),
                                stage=("stage", "first"), embryo=("embryo", "first"), n_cells=("cell_id", "size"),
                                umis=("total_UMIs", "sum")).reset_index()
meta.to_csv(os.path.join(out, "pseudobulk_populations.tsv"), sep="\t", index=False)
genes.to_csv(os.path.join(out, "genes.tsv"), sep="\t", index=False)
print("done", G, "populations")
