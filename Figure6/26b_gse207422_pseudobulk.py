#!/usr/bin/env python
"""
26b: per patient x cell type pseudobulk counts from the annotated GSE207422 scRNA.

Only the Post-Tx samples carry a response contrast (4 MPR/pCR vs 8 NMPR). The
three Pre-Tx samples are all NMPR or NE, and no patient has both timepoints, so
neither a baseline response contrast nor a paired Post/Pre contrast exists here.

Non-immune populations (Epithelium, Fibroblast/Endothelium) are dropped: the
question is what the secretome is doing in immune cells.
"""
import os

import numpy as np
import pandas as pd
import scanpy as sc

SCA = os.path.expanduser("~/LungCancer/singleCell/Analysis")
SCDIR = os.path.join(SCA, "ici_response", "gse207422_sc")
MIN_CELLS = 20
MIN_PER_GROUP = 3
DROP = {"Epithelium", "Fibroblast/Endothelium"}


def main():
    a = sc.read_h5ad(os.path.join(SCDIR, "gse207422_annotated.h5ad"))
    print(f"{a.n_obs} cells, {a.obs.cell_type.nunique()} types")
    counts = a.raw.to_adata() if a.raw is not None else a
    counts.obs = a.obs.copy()
    if "counts" in a.layers:
        pass  # raw layer already holds untransformed values for the full gene set

    post = counts[(counts.obs.timepoint == "Post") & ~counts.obs.cell_type.isin(DROP)].copy()
    # Explicit mapping, not substring matching. This metadata writes the best
    # outcome as bare "pCR", which contains no "MPR", so a contains("MPR") rule
    # silently files the one complete responder under non-responders.
    RESP_MAP = {"pCR": "R", "MPR": "R", "MPR (pCR)": "R", "NMPR": "NR"}
    raw = post.obs.response.astype(str).str.strip()
    unknown = set(raw.unique()) - set(RESP_MAP)
    if unknown:
        print(f"  dropping cells with unmapped response labels: {sorted(unknown)}")
    post.obs["responder"] = raw.map(RESP_MAP)
    post = post[post.obs.responder.notna()].copy()
    print("\npatients by response (Post-Tx):")
    print(post.obs.groupby("responder", observed=True).patient.nunique().to_string())
    print(post.obs.groupby(["responder", "response"], observed=True).patient.nunique().to_string())

    rows, cols = [], []
    for (ct, pt), idx in post.obs.groupby(["cell_type", "patient"], observed=True).groups.items():
        if len(idx) < MIN_CELLS:
            continue
        v = np.asarray(post[idx].X.sum(axis=0)).ravel()
        rows.append(np.rint(v).astype(np.int64))
        cols.append(dict(group=f"{ct}||{pt}", cell_type=ct, patient=pt, n_cells=len(idx),
                         responder=post.obs.loc[idx, "responder"].iloc[0],
                         response=post.obs.loc[idx, "response"].iloc[0]))
    coldata = pd.DataFrame(cols)
    mat = pd.DataFrame(np.vstack(rows).T, index=counts.var_names, columns=coldata.group)
    mat = mat[mat.sum(axis=1) > 0]

    usable = (coldata.groupby(["cell_type", "responder"]).patient.nunique()
              .unstack(fill_value=0))
    usable["testable"] = (usable.get("R", 0) >= MIN_PER_GROUP) & (usable.get("NR", 0) >= MIN_PER_GROUP)
    print("\npatients per cell type (>= %d cells each):" % MIN_CELLS)
    print(usable.to_string())
    keep_ct = usable.index[usable.testable].tolist()
    print(f"\ntestable cell types (>= {MIN_PER_GROUP} patients per group): {keep_ct}")

    coldata = coldata[coldata.cell_type.isin(keep_ct)]
    mat = mat[coldata.group]
    print(f"pseudobulk: {mat.shape[0]} genes x {mat.shape[1]} groups")

    mat.to_csv(os.path.join(SCDIR, "pseudobulk_counts.tsv.gz"), sep="\t")
    coldata.to_csv(os.path.join(SCDIR, "pseudobulk_coldata.tsv"), sep="\t", index=False)
    print("wrote", SCDIR)


if __name__ == "__main__":
    main()
