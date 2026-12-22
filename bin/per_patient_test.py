#!/usr/bin/env python3
"""Pipeline step 3: within each patient, is each biomarker higher in malignant cells?

For every eligible patient and every biomarker, compare that patient's malignant
cells with that same patient's non-malignant cells (immune + stromal together)
using a Wilcoxon rank-sum (Mann-Whitney U) test. All tests are then corrected
together with the Benjamini-Hochberg FDR.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values; NaN stays NaN."""
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok])
    return q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--markers", required=True, help="CSV with columns gene,source")
    parser.add_argument("--min-cells", type=int, default=10,
                        help="a patient needs at least this many malignant AND non-malignant cells")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    obs = adata.obs
    keep = obs["status"].isin(["malignant", "non-malignant"]) & (obs["patient"] != "pooled")
    adata = adata[keep.values].copy()

    counts = pd.crosstab(adata.obs["patient"], adata.obs["status"])
    eligible = counts[(counts["malignant"] >= args.min_cells) &
                      (counts["non-malignant"] >= args.min_cells)].index.tolist()
    counts.assign(eligible=counts.index.isin(eligible)).to_csv(out / "patient_cell_counts.csv")
    print(f"{len(eligible)} of {len(counts)} patients have >= {args.min_cells} malignant "
          f"and >= {args.min_cells} non-malignant cells: {', '.join(eligible)}")

    markers = pd.read_csv(args.markers)
    genes = [g for g in markers["gene"] if g in adata.var_names]
    X = adata[:, genes].X
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)

    rows = []
    for patient in eligible:
        in_patient = (adata.obs["patient"] == patient).values
        mal = in_patient & (adata.obs["status"] == "malignant").values
        non = in_patient & (adata.obs["status"] == "non-malignant").values
        for j, gene in enumerate(genes):
            a, b = X[mal, j], X[non, j]
            if a.max() == 0 and b.max() == 0:
                p = np.nan                      # gene absent in both groups: nothing to test
            else:
                p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
            rows.append({"patient": patient, "gene": gene,
                         "n_malignant": len(a), "n_nonmalignant": len(b),
                         "mean_malignant": a.mean(), "mean_nonmalignant": b.mean(),
                         "diff": a.mean() - b.mean(),
                         "pct_malignant": 100 * (a > 0).mean(),
                         "pct_nonmalignant": 100 * (b > 0).mean(),
                         "p": p})
    res = pd.DataFrame(rows)
    res["fdr"] = bh_fdr(res["p"])            # one correction across every patient x gene test
    sig = res["fdr"] < args.fdr
    res["call"] = np.select([sig & (res["diff"] > 0), sig & (res["diff"] < 0)],
                            ["higher in malignant", "lower in malignant"], default="no difference")
    res.to_csv(out / "per_patient_tests.csv", index=False, float_format="%.4g")

    summary = (res.groupby("gene", sort=False)["call"].value_counts().unstack(fill_value=0)
                 .reindex(columns=["higher in malignant", "lower in malignant", "no difference"],
                          fill_value=0))
    summary.insert(0, "patients_tested", len(eligible))
    summary = summary.sort_values("higher in malignant", ascending=False)
    summary.to_csv(out / "per_patient_summary.csv")
    print(f"\ncalls per gene (FDR < {args.fdr}):\n" + summary.to_string())

    # heatmap: mean difference (malignant - non-malignant), * = significant
    diff = res.pivot(index="gene", columns="patient", values="diff").loc[summary.index, eligible]
    star = res.pivot(index="gene", columns="patient", values="fdr").loc[summary.index, eligible] < args.fdr
    lim = np.nanmax(np.abs(diff.values)) or 1
    fig, ax = plt.subplots(figsize=(0.6 * len(eligible) + 3, 0.35 * len(genes) + 1.5))
    im = ax.imshow(diff.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(diff.shape[0]):
        for k in range(diff.shape[1]):
            if star.iat[i, k]:
                ax.text(k, i, "*", ha="center", va="center", fontsize=10)
    ax.set_xticks(range(len(eligible)), eligible, rotation=90, fontsize=8)
    ax.set_yticks(range(len(genes)), diff.index, fontsize=8)
    ax.set_title("Malignant minus non-malignant, per patient\n(* = FDR < %g)" % args.fdr, fontsize=10)
    fig.colorbar(im, ax=ax, label="mean difference, log2(TPM/10+1)")
    fig.tight_layout()
    fig.savefig(out / "per_patient_heatmap.png", dpi=200)
    print("\nsaved per_patient_tests.csv, per_patient_summary.csv, per_patient_heatmap.png")


if __name__ == "__main__":
    main()
