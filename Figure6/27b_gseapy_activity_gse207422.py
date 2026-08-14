#!/usr/bin/env python
"""27b_gseapy_activity_gse207422.py  -- runs on the LOCAL machine (gseapy 1.3.0).

GSEA on the SecAct ACTIVITY ranking of GSE207422 (baseline R vs NR), i.e. the
step that 24c summarised with a random-secretome permutation:

  bulk log2 TPM -> limma-trend (25a) -> log2FC
    -> SecAct(is_differential=True) -> activity z for all 1,170 secreted proteins
       (exported by 24d, which re-ran that step and kept the per-protein values)
    -> rank the 1,170 proteins by activity z
    -> preranked GSEA with HypoUp / HyperUp / MethylUp / silenced as the sets

Relation to the original test: both ask whether a set sits high or low within the
secretome. 24c compared the set's MEDIAN z to 1,000 random protein sets of the
same size; GSEA instead walks the whole ranking (rank-based, weighted by z), and
the "universe" is the same 1,170-protein panel, so the comparison stays competitive
against the rest of the secretome. Neither preserves within-set correlation.

NOTE the ranking here is over PROTEINS with an inferred activity, not over genes
with a log2FC -- that gene-level version is 27_gseapy_gse207422.py.
"""
import os, pandas as pd, numpy as np, gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG  = os.path.dirname(HERE)
SCR  = os.environ.get("SETS_DIR", FIG)
OUT  = os.path.join(FIG, "gseapy_GSE207422")
os.makedirs(OUT, exist_ok=True)

# ---- ranking: per-protein SecAct activity z -----------------------------
act = pd.read_csv(os.path.join(FIG, "GSE207422_bulk_protein_activity.tsv"), sep="\t")
act.columns = ["protein", "activity_z"]
rnk = act.dropna().sort_values("activity_z", ascending=False).reset_index(drop=True)
print(f"ranking: {len(rnk)} secreted proteins, activity z "
      f"{rnk.activity_z.min():.1f} .. {rnk.activity_z.max():.1f}")

# ---- sets (same definition as 08b / 24c) --------------------------------
di = pd.concat([pd.read_csv(os.path.join(SCR, f"{c}_double_intrinsic_pergene.tsv"), sep="\t")
                for c in ("LUAD", "LUSC")])
di = di[(di.double_intrinsic.astype(str).str.upper() == "TRUE") &
        (di.is_secreted.astype(str).str.upper() == "TRUE")]
g = lambda k: sorted(set(di.loc[di.grp.isin(k), "gene"]))
panel = set(rnk.protein)
sets = {"HypoUp": g(["Hypo->Up"]), "HyperUp": g(["Hyper->Up"]),
        "MethylUp": g(["Hypo->Up", "Hyper->Up"]), "silenced": g(["Hyper->Dn", "Hypo->Dn"])}
sets = {k: [x for x in v if x in panel] for k, v in sets.items()}
print("sets within the 1,170-protein panel:", {k: len(v) for k, v in sets.items()})

pre = gp.prerank(rnk=rnk, gene_sets=sets, permutation_num=10000, min_size=5,
                 max_size=500, seed=1, threads=4, outdir=None)
res = pre.res2d.copy()
res["Term"] = res["Term"].str.replace(r"^.*__", "", regex=True)
res = res[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Tag %", "Lead_genes"]]
res.to_csv(os.path.join(OUT, "gseapy_activity_prerank_results.tsv"), sep="\t", index=False)
print("\n=== preranked GSEA on the ACTIVITY ranking (10,000 permutations) ===")
print(res.drop(columns="Lead_genes").to_string(index=False))

# median activity per set, for the record (what 24c permuted)
print("\nmedian activity z per set (the quantity 24c permuted):")
for k, v in sets.items():
    print(f"  {k:<9s} {rnk.set_index('protein').loc[v, 'activity_z'].median():+.2f}")

# ---- dotplot ------------------------------------------------------------
d = res.copy()
d["NES"] = d["NES"].astype(float); d["FDR"] = d["FDR q-val"].astype(float)
d = d.sort_values("NES")
q = -np.log10(np.clip(d["FDR"], 1e-4, 1))
fig, ax = plt.subplots(figsize=(6.4, 3.2))
sc = ax.scatter(d["NES"], range(len(d)), s=60 + 240 * q / 4, c=q, cmap="plasma_r",
                edgecolor="grey", linewidth=.5, zorder=3)
ax.axvline(0, ls="--", c="grey", lw=.8)
for i, (nes, fq) in enumerate(zip(d["NES"], d["FDR"])):
    ax.text(nes + (0.14 if nes >= 0 else -0.14), i, f"FDR {fq:.3f}",
            va="center", ha="left" if nes >= 0 else "right", fontsize=8)
ax.set_yticks(range(len(d))); ax.set_yticklabels(d["Term"])
ax.set_xlabel("normalized enrichment score (responders vs non-responders)")
ax.set_title("GSE207422 baseline R vs NR — SecAct activity ranking (1,170 proteins)",
             fontsize=9.5)
ax.set_xlim(d["NES"].min() - 1.2, d["NES"].max() + 1.2)
plt.colorbar(sc, ax=ax, label="$-\\log_{10}$ FDR", shrink=.85)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "GSE207422_activity_gsea_dotplot.pdf"))
fig.savefig(os.path.join(OUT, "GSE207422_activity_gsea_dotplot.png"), dpi=150)

# ---- running-score plot, drawn here rather than by gp.plot --------------
# Same content as gseapy's multi-term plot (running ES on top, one hit rug per
# set below), but laid out so each set is named on the LEFT of its own rug and
# carries its statistics on the RIGHT. The statistics shown are the ones from
# 24c's random-secretome PERMUTATION test, NOT GSEA's own p/FDR: GSEA is the
# rank-walking view of the same question, while the permutation test on the set
# median is what the manuscript reports. The two are printed side by side in the
# stdout table above if they ever need to be compared.
terms = list(pre.results.keys())                            # still used by the per-set plots below
# MethylUp is left out of this figure: it is just HypoUp + HyperUp, so drawing it
# next to both makes a third curve out of the same proteins. It stays in the
# prerank run, the results table and the per-set plots.
SET_ORDER = ["HypoUp", "HyperUp", "silenced"]
SETCOL = {"MethylUp": "#8E44AD", "HypoUp": "#B2182B",
          "HyperUp": "#F4A582", "silenced": "#4393C3"}

perm = pd.read_csv(os.path.join(FIG, "GSE207422_bulk_differential_activity.tsv"), sep="\t")
perm = perm.set_index("set")
fmt_p = lambda v: "< 0.001" if v < 1e-3 else f"{v:.3f}"    # 2,000 permutations -> floor at 0.001

n = len(rnk)
fig = plt.figure(figsize=(7.6, 5.2))
gs = fig.add_gridspec(1 + len(SET_ORDER), 1, height_ratios=[6] + [1] * len(SET_ORDER),
                      hspace=0.12, left=0.155, right=0.735, top=0.86, bottom=0.13)

ax = fig.add_subplot(gs[0])
axm = ax.twinx()                                            # the ranked metric, behind everything
axm.fill_between(range(n), rnk.activity_z, 0, color="grey", alpha=.18, linewidth=0)
axm.set_ylabel("activity z", fontsize=8, color="grey40" if False else "grey")
axm.tick_params(labelsize=7.5, colors="grey")
axm.set_zorder(1); ax.set_zorder(2); ax.patch.set_visible(False)
ax.axhline(0, color="grey", lw=.7)
for s in SET_ORDER:
    ax.plot(range(n), pre.results[s]["RES"], color=SETCOL[s], lw=1.3, label=s)
ax.set_ylabel("enrichment score", fontsize=9)
ax.set_xlim(0, n); ax.set_xticklabels([])
ax.tick_params(labelsize=8, length=3)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
    axm.spines[sp].set_visible(False)
ax.set_title("GSE207422 baseline R vs NR: SecAct activity ranking of 1,170 secreted proteins",
             fontsize=9.5, pad=16, loc="left")

# statistics column headers, sitting above the plot in line with their columns
ax.text(1.025, 1.02, "emp P", transform=ax.transAxes, fontsize=8, color="0.25",
        ha="left", va="bottom")
ax.text(1.245, 1.02, "FDR", transform=ax.transAxes, fontsize=8, color="0.25",
        ha="left", va="bottom")

for i, s in enumerate(SET_ORDER):
    a = fig.add_subplot(gs[i + 1])
    a.vlines(pre.results[s]["hits"], 0, 1, color=SETCOL[s], lw=.55, alpha=.9)
    a.set_xlim(0, n); a.set_ylim(0, 1)
    a.set_yticks([]); a.set_xticks([])
    for sp in a.spines.values():
        sp.set_visible(False)
    a.text(-0.015, 0.5, s, transform=a.transAxes, ha="right", va="center",
           fontsize=9, color=SETCOL[s])
    a.text(1.025, 0.5, fmt_p(float(perm.loc[s, "emp_p"])), transform=a.transAxes,
           ha="left", va="center", fontsize=8.5, color="0.15")
    a.text(1.245, 0.5, f"{float(perm.loc[s, 'fdr']):.3f}", transform=a.transAxes,
           ha="left", va="center", fontsize=8.5, color="0.15")
    if i == len(SET_ORDER) - 1:
        a.set_xticks([0, 250, 500, 750, 1000])
        a.tick_params(labelsize=8, length=3)
        a.spines["bottom"].set_visible(True)
        a.set_xlabel("rank in the activity ranking (high in responders  →  low in responders)",
                     fontsize=9)

fig.text(0.02, 0.012,
         "emp P and FDR: random-secretome permutation test on the set median activity z, "
         "not GSEA's own statistics",
         fontsize=7, color="0.4")
fig.savefig(os.path.join(OUT, "GSE207422_activity_gsea_all.pdf"))
fig.savefig(os.path.join(OUT, "GSE207422_activity_gsea_all.png"), dpi=300)
plt.close(fig)

# export the curves so the Figure 6 assembly script (R) can redraw this panel
# next to the ggplot panels instead of embedding a matplotlib PDF
curve = pd.DataFrame({s: pre.results[s]["RES"] for s in SET_ORDER})
curve.insert(0, "activity_z", rnk.activity_z.values)
curve.insert(0, "rank", range(1, n + 1))
curve.to_csv(os.path.join(OUT, "gseapy_activity_running_ES.tsv"), sep="\t", index=False)
pd.DataFrame([{"set": s, "rank": i + 1} for s in SET_ORDER for i in pre.results[s]["hits"]]
             ).to_csv(os.path.join(OUT, "gseapy_activity_hits.tsv"), sep="\t", index=False)
for t in terms:
    a = pre.plot(terms=t, show_ranking=True, figsize=(3.6, 4))
    fg = (a[0] if isinstance(a, (list, tuple)) else a).figure
    nm = t.split("__")[-1]
    fg.savefig(os.path.join(OUT, f"GSE207422_activity_gsea_{nm}.pdf"), bbox_inches="tight")
    fg.savefig(os.path.join(OUT, f"GSE207422_activity_gsea_{nm}.png"), dpi=150, bbox_inches="tight")
    plt.close("all")
print("\nwrote", OUT)
