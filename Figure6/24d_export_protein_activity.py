#!/usr/bin/env python
"""24d_export_protein_activity.py
Re-run only the SecAct step of 24c and SAVE the per-protein activity z, which 24c
computed but discarded (it wrote just the per-set medians). Same input, same call
(`secact_activity_inference(lfc, is_differential=True)`), so the exported values
are exactly the ones behind GSE207422_bulk_differential_activity.tsv.
Env: pa (secactpy).
"""
import os, sys, pandas as pd
from secactpy import secact_activity_inference

inp = sys.argv[1] if len(sys.argv) > 1 else \
    os.path.expanduser("~/LungCancer/singleCell/Analysis/ici_response/GSE207422_bulk_logFC.tsv")
out = sys.argv[2] if len(sys.argv) > 2 else \
    os.path.expanduser("~/LungCancer/singleCell/Analysis/ici_response/GSE207422_bulk_protein_activity.tsv")

de = pd.read_csv(inp, sep="\t")
de["col"] = de.cell_type + "|" + de.contrast
lfc = de.pivot_table(index="gene", columns="col", values="log2FC")
lfc = lfc.dropna(thresh=max(1, int(lfc.shape[1] * 0.5))).fillna(0.0)
print(f"logFC matrix: {lfc.shape[0]} genes x {lfc.shape[1]} contrasts", flush=True)

z = secact_activity_inference(lfc, is_differential=True, verbose=False)["zscore"]
if set(lfc.columns).issubset(z.columns):
    z = z[lfc.columns]
elif z.shape[1] == lfc.shape[1] == 1:
    z.columns = list(lfc.columns)
z.index.name = "protein"
z.columns = ["activity_z"] if z.shape[1] == 1 else z.columns
z.sort_values(z.columns[0], ascending=False).to_csv(out, sep="\t")
print(f"activity: {z.shape[0]} proteins -> {out}")
print(z.sort_values(z.columns[0], ascending=False).head(8).to_string())
