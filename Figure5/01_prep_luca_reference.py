#!/usr/bin/env python
"""
Stage 1 (Python / conda env `sc`): build a BayesPrism reference from the LuCA core atlas.

Reads the LuCA h5ad, picks cell-type / cell-state labels, optionally filters cells by origin,
subsamples per state to keep the reference tractable, extracts RAW integer counts (from .raw.X),
maps gene IDs (Ensembl) to symbols via var['feature_name'] so they match TCGA, and exports a
compact reference the R BayesPrism script reads.

Confirmed LuCA structure (2026-07-19):
  .raw.X   = raw integer counts (892296 x 17764)          <- BayesPrism needs counts
  .X       = log-normalized (NOT counts)
  var_names = Ensembl IDs; var['feature_name'] = gene symbol
  labels: cell_type_major (24, incl 'Tumor cells') / ann_fine (44) / origin (normal, tumor_primary, ...)

Outputs (in --outdir, default Analysis/bayesprism_ref/):
  ref_counts.mtx   cells x genes RAW counts (Matrix Market, sparse)
  ref_genes.tsv    gene symbols, one per matrix column
  ref_cells.csv    per-cell: barcode, cell_type (major), cell_state (fine)
"""
import os, argparse
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
import anndata as ad

LUCA   = os.path.expanduser("~/LungCancer/singleCell/Data/LuCA/luca_core_atlas.h5ad")
OUTDIR = os.path.expanduser("~/LungCancer/singleCell/Analysis/bayesprism_ref")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", default=LUCA)
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--type_key", default="cell_type_major", help="obs col -> BayesPrism cell.type.labels")
    ap.add_argument("--state_key", default="ann_fine", help="obs col -> BayesPrism cell.state.labels")
    ap.add_argument("--keep_origin", default="normal,tumor_primary,normal_adjacent",
                    help="comma list of obs['origin'] to keep; empty = keep all")
    ap.add_argument("--cells_per_state", type=int, default=200, help="max cells sampled per cell_state")
    ap.add_argument("--drop_labels", default="other,nan,none,unknown",
                    help="comma list of labels (either key) to drop, case-insensitive")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("[load] backed read:", args.h5ad)
    a = ad.read_h5ad(args.h5ad, backed="r")
    obs = a.obs
    tk, sk = args.type_key, args.state_key
    for k in (tk, sk):
        if k not in obs.columns:
            raise SystemExit(f"obs column '{k}' not found. Available: {list(obs.columns)}")

    # --- filter cells by origin and by dropped labels ---
    mask = pd.Series(True, index=obs.index)
    if args.keep_origin.strip() and "origin" in obs.columns:
        keep = set(x.strip() for x in args.keep_origin.split(","))
        mask &= obs["origin"].astype(str).isin(keep)
    drop = set(x.strip().lower() for x in args.drop_labels.split(","))
    mask &= ~obs[tk].astype(str).str.lower().isin(drop)
    mask &= ~obs[sk].astype(str).str.lower().isin(drop)
    print(f"[filter] {int(mask.sum())} / {len(mask)} cells pass origin/label filters")

    # --- subsample per cell_state ---
    rng = np.random.default_rng(args.seed)
    sub = obs.loc[mask, [tk, sk]].copy()
    idx_keep = []
    for st, g in sub.groupby(sk, observed=True):
        pos = np.asarray(g.index)
        if len(pos) > args.cells_per_state:
            pos = rng.choice(pos, args.cells_per_state, replace=False)
        idx_keep.extend(pos.tolist())
    print(f"[subsample] {len(idx_keep)} cells across {sub[sk].nunique()} states (cap {args.cells_per_state}/state)")

    # --- load selected cells to memory, pull RAW counts ---
    a_sub = a[idx_keep].to_memory()
    if a_sub.raw is None:
        raise SystemExit("adata.raw is None; expected raw counts there")
    counts = a_sub.raw.X
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts = counts.astype(np.float32)

    # --- map raw gene ids (Ensembl) -> symbols; keep unique symbols (first occurrence) ---
    id2sym = dict(zip(a.var_names.astype(str), a.var["feature_name"].astype(str)))
    symbols = np.array([id2sym.get(str(g), str(g)) for g in a_sub.raw.var_names])
    _, first = np.unique(symbols, return_index=True)
    first = np.sort(first)
    counts = counts[:, first].tocsr()
    symbols = symbols[first]
    print(f"[genes] {counts.shape[1]} unique-symbol genes")

    # --- write outputs ---
    sio.mmwrite(os.path.join(args.outdir, "ref_counts.mtx"), counts)  # cells x genes
    pd.Series(symbols).to_csv(os.path.join(args.outdir, "ref_genes.tsv"), index=False, header=False)
    pd.DataFrame({"barcode": a_sub.obs_names,
                  "cell_type":  a_sub.obs[tk].astype(str).values,
                  "cell_state": a_sub.obs[sk].astype(str).values}
                 ).to_csv(os.path.join(args.outdir, "ref_cells.csv"), index=False)
    meta_types = pd.Series(a_sub.obs[tk].astype(str).values).value_counts()
    print("[done] wrote ref_counts.mtx / ref_genes.tsv / ref_cells.csv to", args.outdir)
    print("       cells x genes =", counts.shape,
          "| n cell_type =", meta_types.size, "| n cell_state =", pd.Series(symbols).size and sub[sk].nunique())
    print("[cell_type counts]\n", meta_types.to_string())


if __name__ == "__main__":
    main()
