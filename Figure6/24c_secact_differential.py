#!/usr/bin/env python
"""
24c: score the DESeq2 logFC vectors with SecAct (is_differential=True).

This is SecAct's documented bulk workflow and mirrors what the original
microenvironment analysis did (group contrast -> zscore[,"Change"]). It replaces
the per-patient/cohort-mean activity of script 21, whose reference choice had the
same defect later found and fixed in the TCGA analysis.

Read the gene-level DE first: the R-vs-NR contrasts returned essentially no genes
at padj<0.1 (T cell 0, NK HighLow 1), while the paired Post-vs-Pre contrasts did
(T cell 232, NK 21). Activity inferred from a logFC vector that carries no
gene-level signal is scoring noise, and any apparent hit there should be treated
as such — the permutation test below is what decides.
"""
import os

import numpy as np
import pandas as pd

SCA = os.path.expanduser("~/LungCancer/singleCell/Analysis")
DIR = os.path.join(SCA, "ici_response", "gse200996_pseudobulk")
OUT = os.path.join(SCA, "ici_response")
N_NULL = 2000


def load_sets():
    frames = [pd.read_csv(os.path.join(SCA, "double_intrinsic", f"{c}_double_intrinsic_pergene.tsv"),
                          sep="\t") for c in ["LUAD", "LUSC"]]
    di = pd.concat(frames, ignore_index=True)
    for c in ["double_intrinsic", "is_secreted"]:
        di[c] = di[c].astype(str).str.upper().eq("TRUE")
    keep = di[di.double_intrinsic & di.is_secreted]
    panel = list(pd.read_csv(os.path.join(SCA, "secact_me", "me_secact_activity_matrix.csv"),
                             index_col=0).index)
    pick = lambda g: sorted(set(keep.gene[keep.grp.isin(g)]) & set(panel))
    hypo, hyper = pick(["Hypo->Up"]), pick(["Hyper->Up"])
    return {"MethylUp": sorted(set(hypo) | set(hyper)), "HypoUp": hypo, "HyperUp": hyper,
            "silenced": pick(["Hyper->Dn", "Hypo->Dn"])}


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=os.path.join(DIR, "deseq2_logFC.tsv"),
                    help="logFC table with columns gene, log2FC, padj, cell_type, contrast")
    ap.add_argument("--output", default=os.path.join(OUT, "GSE200996_differential_activity.tsv"))
    args = ap.parse_args()
    from secactpy import secact_activity_inference
    sets = load_sets()
    print("sets: " + ", ".join(f"{k}={len(v)}" for k, v in sets.items()))

    de = pd.read_csv(args.input, sep="\t")
    de["col"] = de.cell_type + "|" + de.contrast
    sig = de[de.padj < 0.1].groupby("col").size()
    lfc = de.pivot_table(index="gene", columns="col", values="log2FC")
    lfc = lfc.dropna(thresh=max(1, int(lfc.shape[1] * 0.5))).fillna(0.0)
    print(f"logFC matrix: {lfc.shape[0]} genes x {lfc.shape[1]} contrasts")
    print("\ngene-level DE signal per contrast (n genes padj<0.1):")
    for c in lfc.columns:
        print(f"  {c:<24s} {int(sig.get(c, 0)):>5d}")

    print("\ninferring activity change (is_differential=True) ...", flush=True)
    z = secact_activity_inference(lfc, is_differential=True, verbose=False)["zscore"]
    if set(lfc.columns).issubset(z.columns):
        z = z[lfc.columns]
    elif z.shape[1] == lfc.shape[1] == 1:
        # secactpy renames a lone differential column to "Change"; map it back
        z.columns = list(lfc.columns)
    else:
        raise RuntimeError(f"cannot map activity columns {list(z.columns)} to {list(lfc.columns)}")
    print(f"activity: {z.shape[0]} proteins x {z.shape[1]} contrasts")

    rng = np.random.default_rng(0)
    rows = []
    for col in z.columns:
        v = z[col]
        for nm, genes in sets.items():
            prot = [p for p in genes if p in z.index]
            if len(prot) < 3:
                continue
            obs = float(v.loc[prot].median())
            null = np.array([float(v.loc[rng.choice(z.index, len(prot), replace=False)].median())
                             for _ in range(N_NULL)])
            # Two-sided empirical p relative to the NULL'S OWN location, not to zero.
            # The null is often far from zero — in the GSE207422 bulk R-vs-NR contrast
            # random protein sets sit at median z ~ +3.9, because responders have
            # globally higher inflammatory signalling. Comparing |obs| to |null| there
            # would call a set sitting 8 units BELOW the null centre "not significant".
            p_hi = (1 + np.sum(null >= obs)) / (1 + N_NULL)
            p_lo = (1 + np.sum(null <= obs)) / (1 + N_NULL)
            emp = min(1.0, 2 * min(p_hi, p_lo))
            ct, contrast = col.split("|")
            rows.append(dict(cell_type=ct, contrast=contrast, set=nm, n_proteins=len(prot),
                             median_activity_z=obs, null_mean=float(null.mean()),
                             null_q025=float(np.percentile(null, 2.5)), null_q975=float(np.percentile(null, 97.5)),
                             emp_p=float(emp),
                             n_DE_genes=int(sig.get(col, 0))))
    res = pd.DataFrame(rows)
    from statsmodels.stats.multitest import multipletests
    res["fdr"] = multipletests(res.emp_p, method="fdr_bh")[1]
    # An activity call is only trustworthy if the logFC it was computed from
    # carried gene-level signal in the first place. A contrast with zero genes at
    # padj<0.1 has none, so SecAct there is scoring noise however small its
    # permutation p happens to be.
    res["backed_by_DE"] = res.n_DE_genes >= 10
    res = res.sort_values("emp_p")
    res.to_csv(args.output, sep="\t", index=False)

    pd.set_option("display.width", 240)
    n_sig = int((res.emp_p < 0.05).sum())
    print(f"\n{n_sig} of {len(res)} tests at emp_p<0.05 (expected ~{0.05*len(res):.0f} by chance) "
          f"-> BH correction applied across all {len(res)} tests")

    print("\n=== TRUSTWORTHY: FDR<0.05 AND the underlying contrast had >=10 DE genes ===")
    good = res[(res.fdr < 0.05) & res.backed_by_DE]
    print(good.to_string(index=False) if len(good) else "  none")

    print("\n=== DISCARDED: nominally significant but the contrast had <10 DE genes ===")
    bad = res[(res.emp_p < 0.05) & ~res.backed_by_DE]
    print(bad[["cell_type", "contrast", "set", "median_activity_z", "emp_p", "fdr",
               "n_DE_genes"]].to_string(index=False) if len(bad) else "  none")
    print("\nwrote", args.output)


if __name__ == "__main__":
    main()
