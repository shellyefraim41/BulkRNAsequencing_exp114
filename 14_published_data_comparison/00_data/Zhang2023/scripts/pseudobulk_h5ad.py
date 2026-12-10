# Pseudobulk from a CELLxGENE h5ad (Zhang et al. 2023 Nature human limb atlas, "lpm_scRNAseq" = limb mesenchyme).
# Reads raw counts (raw/X, or X when raw is absent) with h5py, cell metadata from obs, and sums UMI counts per
# combination of the given obs columns. Also counts cells with > 0 UMIs per gene.
# Usage: python -E -P pseudobulk_h5ad.py <file.h5ad> inspect
#        python -E -P pseudobulk_h5ad.py <file.h5ad> <out_dir> col1 [col2 ...]
import sys, os
import numpy as np, pandas as pd, h5py
from scipy import sparse

f = h5py.File(sys.argv[1], "r")

def read_col(g, name):
    x = g[name]
    if isinstance(x, h5py.Group):                                   # categorical (anndata >= 0.8)
        cats = x["categories"][()]; codes = x["codes"][()]
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in cats], dtype=object)
        out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA"); return out
    v = x[()]
    if v.dtype.kind in "SO": v = np.array([s.decode() if isinstance(s, bytes) else str(s) for s in v], dtype=object)
    return v

obs = f["obs"]
idx_name = obs.attrs.get("_index", "_index")
cols = [k for k in obs.keys() if k not in (idx_name, "__categories")]
if sys.argv[2] == "inspect":
    print("obs columns:", cols)
    for c in cols:
        v = pd.Series(read_col(obs, c))
        if v.nunique() <= 60: print("\n==", c, "\n", v.value_counts().to_string())
        else: print("\n==", c, ": ", v.nunique(), "values, e.g.", list(v.unique()[:5]))
    for g in ("X", "raw/X"):
        if g in f: x = f[g]; print("\n", g, dict(x.attrs), list(x.keys()) if isinstance(x, h5py.Group) else x.shape)
        if g + "/data" in f: print("  first values:", f[g + "/data"][:10])
    sys.exit()

out = sys.argv[2]; keys = sys.argv[3:]; os.makedirs(out, exist_ok=True)
X = f["raw/X"] if "raw/X" in f else f["X"]
var = f["raw/var"] if "raw/X" in f else f["var"]
vidx = var.attrs.get("_index", "_index")
gene_id = read_col(var, vidx)
gene_name = read_col(var, "feature_name") if "feature_name" in var else gene_id
meta = pd.DataFrame({k: read_col(obs, k) for k in keys})
key = meta.astype(str).agg(" | ".join, axis=1)
groups = pd.Index(sorted(key.unique())); gi = groups.get_indexer(key)
n_cells, n_genes = len(key), len(gene_id)
fmt = X.attrs.get("encoding-type", "csr_matrix")
assert fmt == "csr_matrix", fmt
indptr = X["indptr"][()]
S = np.zeros((len(groups), n_genes)); D = np.zeros((len(groups), n_genes))
step = 20000
for a in range(0, n_cells, step):
    b = min(a + step, n_cells); p0, p1 = indptr[a], indptr[b]
    m = sparse.csr_matrix((X["data"][p0:p1], X["indices"][p0:p1], indptr[a:b + 1] - p0), shape=(b - a, n_genes))
    G = sparse.csr_matrix((np.ones(b - a), (gi[a:b], np.arange(b - a))), shape=(len(groups), b - a))
    S += (G @ m).toarray(); m.data = (m.data > 0).astype(float); D += (G @ m).toarray()
    print(f"{b / n_cells:.0%}", flush=True)
print("value check (should be integers):", np.allclose(S, np.round(S)))
pd.DataFrame(np.round(S).T.astype(np.int64), index=gene_id, columns=groups).to_csv(os.path.join(out, "pseudobulk_counts.tsv.gz"), sep="\t")
pd.DataFrame(D.T.astype(np.int64), index=gene_id, columns=groups).to_csv(os.path.join(out, "pseudobulk_cells_detected.tsv.gz"), sep="\t")
pm = meta.assign(key=key.values).groupby("key").first().reset_index()
pm["n_cells"] = key.value_counts().reindex(pm["key"]).values
pm.to_csv(os.path.join(out, "pseudobulk_populations.tsv"), sep="\t", index=False)
pd.DataFrame({"gene_id": gene_id, "gene_short_name": gene_name}).to_csv(os.path.join(out, "genes.tsv"), sep="\t", index=False)
print("done", len(groups), "populations")
