#!/usr/bin/env python3
"""Pipeline step 2: which cell types express each biomarker?

For every biomarker and every cell type it reports the mean expression and the
percentage of cells in which the gene is detected (value > 0), then places each
gene in the compartment (malignant, immune or stromal) where it is highest.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # draw to files, no screen needed (e.g. in Docker)
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

# cell type -> compartment; the order here is also the row order of the dot plot
COMPARTMENT = {
    "Malignant": "malignant",
    "T cell": "immune", "B cell": "immune", "Macrophage": "immune",
    "Dendritic": "immune", "Mast": "immune",
    "Fibroblast": "stromal", "-Fibroblast": "stromal",
    "Endothelial": "stromal", "myocyte": "stromal",
}
MIN_PCT = 5.0   # below this % of cells in every compartment, a gene counts as "not detected"


def summarise(adata, genes, groupby):
    """Mean expression and % expressing for each gene in each group."""
    X = adata[:, genes].X
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)
    rows = []
    for group, idx in adata.obs.groupby(groupby, observed=True).indices.items():
        sub = X[idx]
        for j, gene in enumerate(genes):
            rows.append({"gene": gene, groupby: group, "n_cells": len(idx),
                         "mean_expr": sub[:, j].mean(),
                         "pct_expressing": 100 * (sub[:, j] > 0).mean()})
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--markers", required=True, help="CSV with columns gene,source")
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    adata = adata[adata.obs["cell_type"].isin(list(COMPARTMENT))].copy()   # drops unresolved cells
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cell_type"],
                                            categories=[c for c in COMPARTMENT if c in set(adata.obs["cell_type"])])
    adata.obs["compartment"] = adata.obs["cell_type"].map(COMPARTMENT).astype("category")

    markers = pd.read_csv(args.markers)
    found = [g for g in markers["gene"] if g in adata.var_names]
    missing = [g for g in markers["gene"] if g not in adata.var_names]
    print(f"{adata.n_obs:,} labelled cells | {len(found)} of {len(markers)} biomarkers in the data")
    if missing:
        print("not in this dataset:", ", ".join(missing))

    by_type = summarise(adata, found, "cell_type")
    by_comp = summarise(adata, found, "compartment")
    by_type.to_csv(out / "marker_by_celltype.csv", index=False, float_format="%.4g")
    by_comp.to_csv(out / "marker_by_compartment.csv", index=False, float_format="%.4g")

    # place each gene where its mean expression is highest
    placement = []
    source = markers.set_index("gene")["source"]
    for gene in markers["gene"]:
        if gene in missing:
            placement.append({"gene": gene, "source": source[gene], "placed_in": "not in dataset"})
            continue
        g = by_comp[by_comp["gene"] == gene].sort_values("mean_expr", ascending=False)
        top = g.iloc[0]
        detected = g["pct_expressing"].max() >= MIN_PCT
        placement.append({
            "gene": gene, "source": source[gene],
            "placed_in": top["compartment"] if detected else "not detected",
            "mean_expr_top": top["mean_expr"], "pct_expressing_top": top["pct_expressing"],
            **{f"mean_{r.compartment}": r.mean_expr for r in g.itertuples()},
        })
    placement = pd.DataFrame(placement)
    placement.to_csv(out / "marker_placement.csv", index=False, float_format="%.4g")
    print("\n" + placement[["gene", "placed_in"]].to_string(index=False))

    dp = sc.pl.dotplot(adata, var_names=found, groupby="cell_type", return_fig=True,
                       title="Biomarker expression by cell type (GSE103322)")
    dp.savefig(out / "marker_dotplot.png", dpi=200, bbox_inches="tight")
    print(f"\nsaved tables and marker_dotplot.png to {out}")


if __name__ == "__main__":
    main()