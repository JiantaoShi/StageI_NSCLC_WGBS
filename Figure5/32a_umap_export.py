#!/usr/bin/env python
# 32a_umap_export.py
# Dump UMAP coordinates + cell_type_major + origin for a random subsample of the
# LuCA atlas, for the annotation panel. Only obs/obsm are read (no expression),
# so this is fast. Env: sc
import os, numpy as np, pandas as pd, anndata as ad

ROOT = os.environ.get("LUNGCANCER_ROOT", os.path.expanduser("~/LungCancer"))
P    = os.path.join(ROOT, "singleCell", "Data", "LuCA", "luca_core_atlas.h5ad")
OUT  = os.path.join(ROOT, "singleCell", "Analysis", "percell")
NSUB = int(os.environ.get("NSUB", "150000"))
os.makedirs(OUT, exist_ok=True)

a = ad.read_h5ad(P, backed="r")
o = a.obs
um = a.obsm["X_umap"]
rng = np.random.default_rng(1)
idx = np.sort(rng.choice(a.shape[0], size=min(NSUB, a.shape[0]), replace=False))

cond = o["origin"].astype(str).map(
    lambda x: "tumor" if x == "tumor_primary" else ("normal" if x in ("normal", "normal_adjacent") else "other"))
df = pd.DataFrame({"cell_type": o["cell_type_major"].astype(str).values[idx],
                   "condition": cond.values[idx],
                   "umap1": um[idx, 0], "umap2": um[idx, 1]})
df.to_csv(f"{OUT}/luca_umap_subsample.tsv", sep="\t", index=False)
print(f"wrote {len(df)} cells x {df['cell_type'].nunique()} cell types -> {OUT}/luca_umap_subsample.tsv")
