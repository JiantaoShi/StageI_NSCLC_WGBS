#!/usr/bin/env python
"""
26a: cluster and annotate the GSE207422 scRNA-seq (BD Rhapsody WTA, 15 NSCLC
patients, 92,330 cells). GEO ships the UMI matrix without per-cell labels, so the
10 broad populations shown in the paper's UMAP are reproduced here from markers.

Target populations (from the published figure): T cell, NK cell, B cell,
Plasma cell, Myeloid cell, Neutrophil, pDC, Mast cell, Epithelium,
Fibroblast/Endothelium.

Neutrophils are expected to form a large cluster — BD Rhapsody retains them where
10x typically loses them. Their presence is a useful check that the pipeline is
behaving; their absence would mean something went wrong upstream.

Output: annotated h5ad + a UMAP png to eyeball against the paper's panel B.
"""
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import anndata as ad
import matplotlib
matplotlib.use("Agg")

ROOT = os.path.expanduser("~/LungCancer")
SCA = os.path.join(ROOT, "singleCell", "Analysis")
DAT = os.path.join(ROOT, "singleCell", "Data", "GSE207422")
OUT = os.path.join(SCA, "ici_response", "gse207422_sc")

MARKERS = {
    "T cell":        ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD3G"],
    "NK cell":       ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "FGFBP2"],
    "B cell":        ["CD79A", "MS4A1", "CD19", "CD79B", "BANK1"],
    "Plasma cell":   ["MZB1", "JCHAIN", "IGHG1", "DERL3", "XBP1", "TNFRSF17"],
    "Myeloid cell":  ["LYZ", "CD68", "CD14", "AIF1", "C1QA", "C1QB", "ITGAX"],
    "Neutrophil":    ["FCGR3B", "CSF3R", "S100A8", "S100A9", "CXCR2", "SLC25A37"],
    "pDC":           ["LILRA4", "CLEC4C", "IL3RA", "IRF7", "GZMB", "JCHAIN"],
    "Mast cell":     ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"],
    "Epithelium":    ["EPCAM", "KRT19", "KRT18", "KRT8", "SFTPC", "NAPSA", "SCGB1A1"],
    "Fibroblast/Endothelium": ["COL1A1", "DCN", "LUM", "PECAM1", "VWF", "CLDN5", "ACTA2"],
}


def load_matrix():
    """Stream the dense TSV into a sparse cells x genes AnnData.

    pandas is the wrong tool here: the file is 24,292 rows x 92,331 columns, and
    read_csv with a per-column dtype spends enormous memory on column blocks (it
    passed 73 GB and was still climbing on a shared machine). Parsing each gene
    row with np.fromstring is C-speed and keeps only the non-zeros, so peak memory
    stays in the low GB.
    """
    import gzip
    fn = os.path.join(DAT, "GSE207422_sc_UMI.txt.gz")
    print(f"streaming {fn} ...", flush=True)
    rows, cols_idx, vals, genes = [], [], [], []
    with gzip.open(fn, "rt") as f:
        cells = f.readline().rstrip("\n").split("\t")[1:]
        for i, line in enumerate(f):
            tab = line.index("\t")
            genes.append(line[:tab])
            arr = np.fromstring(line[tab + 1:], dtype=np.float32, sep="\t")
            nz = np.flatnonzero(arr)
            if nz.size:
                rows.append(np.full(nz.size, i, dtype=np.int32))
                cols_idx.append(nz.astype(np.int32))
                vals.append(arr[nz])
            if (i + 1) % 5000 == 0:
                print(f"  {i + 1} genes parsed", flush=True)
    X = sp.coo_matrix((np.concatenate(vals),
                       (np.concatenate(rows), np.concatenate(cols_idx))),
                      shape=(len(genes), len(cells)), dtype=np.float32)
    print(f"  {X.shape[0]} genes x {X.shape[1]} cells, nnz={X.nnz} "
          f"({100 * X.nnz / (X.shape[0] * X.shape[1]):.1f}% dense)", flush=True)
    a = ad.AnnData(X=X.T.tocsr(), obs=pd.DataFrame(index=pd.Index(cells)),
                   var=pd.DataFrame(index=pd.Index(genes)))
    a.obs["sample"] = [c.rsplit("_", 1)[0] for c in a.obs_names]
    return a


def main():
    os.makedirs(OUT, exist_ok=True)
    sc.settings.n_jobs = 16

    h5 = os.path.join(OUT, "gse207422_annotated.h5ad")
    a = load_matrix()

    meta = pd.read_excel(os.path.join(DAT, "GSE207422_sc_meta.xlsx"))
    meta = meta[meta.Sample.notna()].set_index("Sample")
    for col, new in [("Patient", "patient"), ("Resource", "resource"),
                     ("Pathologic Response", "response"), ("Pathology", "histology"),
                     ("RECIST", "recist")]:
        a.obs[new] = meta.loc[a.obs["sample"], col].values
    a.obs["timepoint"] = np.where(a.obs.resource.str.contains("Pre"), "Pre", "Post")
    print(a.obs.groupby(["timepoint", "response"], observed=True).size().to_string())

    # ---- QC ----
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    n0 = a.n_obs
    a = a[(a.obs.n_genes_by_counts >= 200) & (a.obs.pct_counts_mt < 25)].copy()
    print(f"QC: {n0} -> {a.n_obs} cells (>=200 genes, <25% mito)")
    sc.pp.filter_genes(a, min_cells=10)
    print(f"    genes: {a.n_vars}")
    a.layers["counts"] = a.X.copy()

    # ---- normalise, HVG, PCA, harmony ----
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a
    sc.pp.highly_variable_genes(a, n_top_genes=2000, batch_key="sample")
    a = a[:, a.var.highly_variable].copy()
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=50, svd_solver="arpack")
    print("running harmony over sample ...", flush=True)
    # Call harmonypy directly: scanpy's wrapper does `Z_corr.T`, which assumed the
    # old PCs x cells layout. harmonypy 2.0.0 returns cells x PCs, so the wrapper
    # transposes it into the wrong shape and anndata rejects it.
    import harmonypy
    ho = harmonypy.run_harmony(a.obsm["X_pca"], a.obs, ["sample"], max_iter_harmony=20)
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != a.n_obs:          # tolerate either convention
        Z = Z.T
    assert Z.shape == (a.n_obs, a.obsm["X_pca"].shape[1]), \
        f"harmony returned {Z.shape}, expected {(a.n_obs, a.obsm['X_pca'].shape[1])}"
    a.obsm["X_pca_harmony"] = Z
    rep = "X_pca_harmony"

    sc.pp.neighbors(a, n_neighbors=15, use_rep=rep)
    print("leiden ...", flush=True)
    sc.tl.leiden(a, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2)
    sc.tl.umap(a)
    print(f"  {a.obs.leiden.nunique()} clusters")

    # ---- score marker panels on the log-normalised values, then assign per cluster ----
    for name, genes in MARKERS.items():
        present = [g for g in genes if g in a.raw.var_names]
        if len(present) < 2:
            print(f"  WARNING: {name} has only {len(present)} markers present"); continue
        sc.tl.score_genes(a, present, score_name=f"score_{name}", use_raw=True)
    score_cols = [c for c in a.obs.columns if c.startswith("score_")]
    per_clu = a.obs.groupby("leiden", observed=True)[score_cols].mean()
    assign = per_clu.idxmax(axis=1).str.replace("score_", "", regex=False)
    margin = per_clu.max(axis=1) - per_clu.apply(lambda r: r.nlargest(2).iloc[-1], axis=1)
    a.obs["cell_type"] = a.obs.leiden.map(assign).astype(str)

    print("\n=== cluster -> cell type (margin = top score minus runner-up) ===")
    tab = pd.DataFrame({"cell_type": assign, "margin": margin.round(3),
                        "n_cells": a.obs.leiden.value_counts()})
    print(tab.sort_values("n_cells", ascending=False).to_string())
    print("\n=== cell type totals ===")
    print(a.obs.cell_type.value_counts().to_string())
    print("\n=== per-cluster mean scores ===")
    print(per_clu.round(2).to_string())

    a.write_h5ad(h5)
    sc.pl.umap(a, color=["cell_type"], legend_loc="on data", legend_fontsize=7,
               save="_gse207422_celltype.png", show=False, title="GSE207422 (reproduced)")
    sc.pl.umap(a, color=["sample", "timepoint"], save="_gse207422_batch.png", show=False)
    for f in ["umap_gse207422_celltype.png", "umap_gse207422_batch.png"]:
        src = os.path.join("figures", f)
        if os.path.exists(src):
            os.replace(src, os.path.join(OUT, f))
    a.obs[["sample", "patient", "timepoint", "response", "leiden", "cell_type"]].to_csv(
        os.path.join(OUT, "cell_annotation.tsv"), sep="\t")
    print("\nwrote", h5)


if __name__ == "__main__":
    main()
