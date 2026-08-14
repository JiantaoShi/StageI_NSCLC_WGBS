#!/usr/bin/env python
# 07a_luca_pseudobulk_bysample.py
# Pseudobulk LuCA by (cell_type_major x sample) for SecAct (activity) + DESeq2 (ligand expression), tumour vs normal.
# tumour = tumor_primary; normal = normal / normal_adjacent (both lung -> comparable). Metastasis/effusion excluded.
import os
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
ROOT = os.environ.get("LUNGCANCER_ROOT", os.path.expanduser("~/LungCancer"))
P   = os.path.join(ROOT, "singleCell", "Data", "LuCA", "luca_core_atlas.h5ad")
OUT = os.path.join(ROOT, "singleCell", "Analysis")
MINCELL = 10

print("loading LuCA (full)...", flush=True)
a = ad.read_h5ad(P)
o = a.obs.copy()
sym = a.var["feature_name"].astype(str).values
cnt = a.layers["count"]
if not sp.issparse(cnt): cnt = sp.csr_matrix(cnt)

# condition per SAMPLE (a sample is one tissue piece -> one origin)
def cond_of(x):
    if x == "tumor_primary": return "tumor"
    if x in ("normal", "normal_adjacent"): return "normal"
    return "other"
o["_cond"] = o["origin"].astype(str).map(cond_of)
samp_cond = o.groupby("sample")["_cond"].agg(lambda s: s.value_counts().index[0])

# group = cell_type_major x sample ; sparse group-sum of raw counts
o["_grp"] = o["cell_type_major"].astype(str) + "||" + o["sample"].astype(str)
uniq, inv = np.unique(o["_grp"].values, return_inverse=True)
ncell, ng = a.shape[0], len(uniq)
M = sp.csr_matrix((np.ones(ncell), (inv, np.arange(ncell))), shape=(ng, ncell))
pb = np.asarray((M @ cnt).todense())            # groups x genes
ncg = np.asarray(M.sum(1)).ravel().astype(int)

ct = [u.split("||")[0] for u in uniq]; sm = [u.split("||")[1] for u in uniq]
col = pd.DataFrame({"group": uniq, "cell_type": ct, "sample": sm,
                    "condition": [samp_cond.get(s, "other") for s in sm], "n_cells": ncg})
keep = (col["n_cells"] >= MINCELL) & (col["condition"].isin(["tumor", "normal"]))
pb = pb[keep.values, :]; col = col[keep].reset_index(drop=True)
print(f"pseudobulk groups kept (>= {MINCELL} cells, tumour/normal): {len(col)}", flush=True)

# genes x groups, collapse duplicate symbols
dfg = pd.DataFrame(pb.T, index=sym).groupby(level=0).sum()
dfg.columns = col["group"].values
dfg.to_csv(f"{OUT}/luca_pseudobulk_counts.tsv.gz", sep="\t")
col.to_csv(f"{OUT}/luca_pseudobulk_coldata.tsv", sep="\t", index=False)
print("wrote luca_pseudobulk_counts.tsv.gz  (%d genes x %d groups)" % dfg.shape, flush=True)

# report: samples per cell type per condition (feasibility for DESeq2/SecAct)
tab = col.groupby(["cell_type", "condition"]).size().unstack(fill_value=0)
for c in ("tumor", "normal"):
    if c not in tab.columns: tab[c] = 0
tab["usable(>=5 both)"] = (tab["tumor"] >= 5) & (tab["normal"] >= 5)
print("\nsamples per cell_type x condition:\n" + tab.sort_values("tumor", ascending=False).to_string(), flush=True)
print("DONE_PSEUDOBULK_BYSAMPLE", flush=True)
