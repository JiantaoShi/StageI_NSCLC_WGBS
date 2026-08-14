#!/usr/bin/env python
"""Export the GSE207422 UMAP coordinates + cell type, so the panel can be
redrawn with a side legend instead of labels written on the cells.
Reads the h5ad backed, so the 3 GB expression matrix is never loaded."""
import os
import anndata as ad
import pandas as pd

SC = os.path.expanduser("~/LungCancer/singleCell/Analysis/ici_response/gse207422_sc")
a = ad.read_h5ad(os.path.join(SC, "gse207422_annotated.h5ad"), backed="r")
print("cells:", a.n_obs, "| obsm:", list(a.obsm.keys()))
u = pd.DataFrame(a.obsm["X_umap"][:, :2], columns=["umap1", "umap2"], index=a.obs_names)
u["cell_type"] = a.obs["cell_type"].values
out = os.path.join(SC, "umap_coords.tsv")
u.to_csv(out, sep="\t", index=False)
print("cell types:", u.cell_type.nunique())
print(u.cell_type.value_counts().to_string())
print("wrote", out)
