#!/usr/bin/env python3
"""Pipeline step 4: UMAP of all cells, coloured by cell type, patient and selected biomarkers.

Steps: 2,000 most variable genes -> PCA (30 components) -> nearest-neighbour graph -> UMAP.
random_state is fixed so the map comes out the same every run.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import scanpy as sc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--genes", default="KRT16,WDR66,CXCL14,MMP1,LRRC15,ADAMTS2",
                        help="comma-separated genes to colour the UMAP by")
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    sc.pp.pca(adata, n_comps=30, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(adata, random_state=0)
    sc.tl.umap(adata, random_state=0)

    fig = sc.pl.umap(adata, color=["cell_type", "patient"], wspace=0.5,
                     show=False, return_fig=True)
    fig.savefig(out / "umap_celltype_patient.png", dpi=200, bbox_inches="tight")

    genes = [g for g in args.genes.split(",") if g in adata.var_names]
    missing = [g for g in args.genes.split(",") if g not in adata.var_names]
    if missing:
        print("not in dataset, skipped:", ", ".join(missing))
    fig = sc.pl.umap(adata, color=genes, ncols=3, cmap="Reds", show=False, return_fig=True)
    fig.savefig(out / "umap_markers.png", dpi=200, bbox_inches="tight")

    print(f"UMAP of {adata.n_obs:,} cells saved: umap_celltype_patient.png, umap_markers.png")


if __name__ == "__main__":
    main()
