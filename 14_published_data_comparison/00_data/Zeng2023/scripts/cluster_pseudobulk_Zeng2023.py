# Zeng et al. 2023 Cell Stem Cell (GSE155121): the GEO h5ad has raw UMI counts and a sample label (week_stage) per cell
# but no cell-type annotation. For the whole-embryo samples (W3-1 = PCW3 / CS10, two embryos pooled; W4-1 = PCW4-01;
# W5-1 = PCW5-01) this script clusters cells with numpy/scipy only (no scanpy on this machine):
#   QC (>= 1000 UMI, >= 500 genes, < 15% mitochondrial UMI) -> normalise to 10,000 UMI, log1p -> 2,000 most variable
#   genes (dispersion, binned by mean) -> scale (clip 10) -> PCA 30 (truncated SVD) -> k-means (k = 40, k-means++)
# and writes, per sample x cluster: summed UMI counts, number of cells detecting each gene, cell numbers and the top
# marker genes (cluster mean vs the rest of the sample), so clusters can be annotated by known markers downstream.
# Usage: python -E -P cluster_pseudobulk_Zeng2023.py <h5ad> <out_dir>
#        python -E -P cluster_pseudobulk_Zeng2023.py <h5ad> <out_dir> sub <sample> <c1,c2,...> <k> <name>
#   "sub" re-clusters only the cells of the given first-pass clusters of one sample (same steps, k clusters) and writes
#   <name>_pseudobulk_counts.tsv.gz etc. (used to split lateral-plate / limb mesenchyme of W4-1 into finer populations)
import sys, os
import numpy as np, pandas as pd, h5py
from scipy import sparse
from scipy.sparse.linalg import svds
from scipy.cluster.vq import kmeans2

h5, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
SAMPLES = ["W3-1", "W4-1", "W5-1"]; K = 40; NPC = 30; NHVG = 2000; PRE = ""
SUB = len(sys.argv) > 3 and sys.argv[3] == "sub"
if SUB:
    SAMPLES = [sys.argv[4]]; sub_cl = [int(x) for x in sys.argv[5].split(",")]; K = int(sys.argv[6]); PRE = sys.argv[7] + "_"; NPC = 20
    first = pd.read_csv(os.path.join(out, f"{SAMPLES[0]}_cells.tsv.gz"), sep="	")
f = h5py.File(h5, "r")
cats = [c.decode() if isinstance(c, bytes) else c for c in f["uns/week_stage_categories"][()]]
ws = np.array(cats, dtype=object)[f["obs"]["week_stage"][()]]
cell = np.array([s.decode() for s in f["obs"]["index"][()]], dtype=object)
var = f["var"][()]
sym = np.array([s.decode() for s in var["index"]], dtype=object); gid = np.array([s.decode() for s in var["gene_ids"]], dtype=object)
indptr = f["X/indptr"][()]; ng = len(sym)
mito = np.array([s.startswith("MT-") for s in sym])
rng = np.random.default_rng(0)

all_cnt, all_det, pops, markers = [], [], [], []
for s in SAMPLES:
    rows = np.where(ws == s)[0]
    assert np.all(np.diff(rows) == 1), "sample rows not contiguous"
    a, b = indptr[rows[0]], indptr[rows[-1] + 1]
    X = sparse.csr_matrix((f["X/data"][a:b], f["X/indices"][a:b], indptr[rows[0]:rows[-1] + 2] - a), shape=(len(rows), ng))
    umi = np.asarray(X.sum(1)).ravel(); ngenes = np.diff(X.indptr); pmt = np.asarray(X[:, mito].sum(1)).ravel() / np.maximum(umi, 1)
    keep = (umi >= 1000) & (ngenes >= 500) & (pmt < 0.15)
    if SUB:
        keep &= np.isin(cell[rows], first.cell[first.cluster.isin(sub_cl)].values)
    X = X[keep]; umi = umi[keep]
    print(s, "cells", len(rows), "after QC", X.shape[0], flush=True)
    N = sparse.diags(1e4 / umi) @ X; N.data = np.log1p(N.data)
    mu = np.asarray(N.mean(0)).ravel(); sq = np.asarray(N.multiply(N).mean(0)).ravel(); vr = sq - mu ** 2
    disp = np.log(np.maximum(vr, 1e-12) / np.maximum(mu, 1e-12)); ok = (mu > 0.0125) & (mu < 3) & ~mito
    bins = pd.qcut(pd.Series(np.log1p(mu)), 20, labels=False, duplicates="drop").values
    z = np.full(ng, -np.inf)
    for bb in np.unique(bins):
        i = ok & (bins == bb)
        if i.sum() > 1: z[i] = (disp[i] - disp[i].mean()) / (disp[i].std() + 1e-9)
    hv = np.argsort(-z)[:NHVG]
    D = N[:, hv].toarray().astype(np.float64); D -= D.mean(0); D /= D.std(0) + 1e-9; np.clip(D, -10, 10, out=D)
    U, S, Vt = svds(D, k=NPC, random_state=0); pc = U[:, ::-1] * S[::-1]
    np.random.seed(0)
    best = None
    for rep in range(3):                                      # best of 3 k-means++ runs (lowest within-cluster SS)
        cen, lab = kmeans2(pc, K, minit="++", iter=50, seed=int(rng.integers(1e9)))
        ss = ((pc - cen[lab]) ** 2).sum()
        if best is None or ss < best[0]: best = (ss, lab)
    lab = best[1]
    np.savetxt(os.path.join(out, f"{PRE}{s}_pca30.tsv.gz"), pc[:, :10], fmt="%.3f", delimiter="\t")
    pd.DataFrame({"cell": cell[rows][keep], "sample": s, "cluster": lab}).to_csv(os.path.join(out, f"{s}_cells.tsv.gz"), sep="\t", index=False)
    M = sparse.csr_matrix((np.ones(len(lab)), (lab, np.arange(len(lab)))), shape=(K, len(lab)))
    cnt = np.asarray((M @ X).todense()).T; Xb = X.copy(); Xb.data[:] = 1; det = np.asarray((M @ Xb).todense()).T
    nk = np.bincount(lab, minlength=K)
    mean_k = np.asarray((sparse.diags(1 / np.maximum(nk, 1)) @ M @ N).todense())
    tot = np.asarray(N.sum(0)).ravel()
    for k in range(K):
        if nk[k] == 0: continue
        rest = (tot - mean_k[k] * nk[k]) / max(len(lab) - nk[k], 1)
        sc = mean_k[k] - rest; top = np.argsort(-sc)[:25]
        markers.append({"key": f"{PRE}{s}|c{k:02d}", "sample": s, "cluster": k, "n_cells": int(nk[k]),
                        "top_markers": ",".join(sym[top])})
        pops.append({"key": f"{PRE}{s}|c{k:02d}", "sample": s, "cluster": k, "n_cells": int(nk[k])})
    cols = [f"{PRE}{s}|c{k:02d}" for k in range(K) if nk[k] > 0]
    all_cnt.append(pd.DataFrame(cnt[:, nk > 0], index=gid, columns=cols)); all_det.append(pd.DataFrame(det[:, nk > 0], index=gid, columns=cols))

pd.concat(all_cnt, axis=1).astype(np.int64).to_csv(os.path.join(out, PRE + "pseudobulk_counts.tsv.gz"), sep="\t")
pd.concat(all_det, axis=1).astype(np.int64).to_csv(os.path.join(out, PRE + "pseudobulk_cells_detected.tsv.gz"), sep="\t")
pd.DataFrame(pops).to_csv(os.path.join(out, PRE + "pseudobulk_populations.tsv"), sep="\t", index=False)
pd.DataFrame(markers).to_csv(os.path.join(out, PRE + "cluster_markers.tsv"), sep="\t", index=False)
pd.DataFrame({"gene_id": gid, "gene_short_name": sym}).to_csv(os.path.join(out, "genes.tsv"), sep="\t", index=False)
print("done")
