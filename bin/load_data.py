#!/usr/bin/env python3
"""Pipeline step 1: read the GSE103322 matrix, attach the cell labels, save as AnnData (.h5ad).

The GEO file is one big table: columns are cells, the first 5 rows are labels
(enzyme, lymph node, cancer, non-cancer, cell type) and every row after that is a gene,
with values in log2(TPM/10 + 1).
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

LABEL_ROWS = ["maxima", "lymph_node", "cancer", "non_cancer", "cell_type"]


def read_labels(path):
    """The 5 label rows -> one row per cell, with clean patient and status columns."""
    labels = pd.read_csv(path, sep="\t", index_col=0, nrows=5).T
    labels.columns = LABEL_ROWS
    for col in ["maxima", "lymph_node", "cancer", "non_cancer"]:
        labels[col] = pd.to_numeric(labels[col]).astype(int)   # "1.00000" and "1" -> 1

    # HN28_..., HNSCC20_... and HNSCC_17_... all name a patient; combo plates have none
    number = pd.Series(labels.index.str.extract(r"^HN(?:SCC)?_?(\d+)", expand=False),
                       index=labels.index)
    labels["patient"] = ("HNSCC" + number).fillna("pooled")

    labels["status"] = np.select([labels["cancer"] == 1, labels["non_cancer"] == 1],
                                 ["malignant", "non-malignant"], default="unresolved")

    # one readable cell-type label for every cell
    original = labels["cell_type"].astype(str).str.strip()
    labels["cell_type_original"] = original
    labels["cell_type"] = np.where(labels["status"] == "malignant", "Malignant",
                          np.where(labels["status"] == "unresolved", "Unresolved", original))
    for col in ["patient", "status", "cell_type", "cell_type_original"]:
        labels[col] = labels[col].astype("category")
    return labels


def read_expression(path, chunk_genes=2000):
    """Gene rows, read 2,000 at a time so the whole table never sits in memory as floats.

    Most values are 0, so each chunk is stored as a sparse matrix (only non-zeros are kept).
    """
    chunks, genes, cells = [], [], None
    reader = pd.read_csv(path, sep="\t", index_col=0, skiprows=range(1, 6), chunksize=chunk_genes)
    for chunk in reader:
        cells = chunk.columns if cells is None else cells
        genes.extend(chunk.index.astype(str).str.strip("'"))
        chunks.append(sparse.csr_matrix(chunk.to_numpy(dtype=np.float32)))
        print(f"  read {len(genes):,} genes", flush=True)
    X = sparse.vstack(chunks).T.tocsr()          # flip to cells x genes, the AnnData convention
    return X, genes, cells


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="GSE103322_HNSCC_all_data.txt.gz")
    parser.add_argument("--output", required=True, help="where to write the .h5ad file")
    args = parser.parse_args()

    print("reading cell labels")
    labels = read_labels(args.input)
    print("reading expression")
    X, genes, cells = read_expression(args.input)
    if list(cells) != list(labels.index):
        raise SystemExit("Cell order in the expression rows does not match the label rows.")

    adata = ad.AnnData(X=X, obs=labels, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.var_names_make_unique()                # a few gene names appear twice in GEO files
    adata.uns["expression_units"] = "log2(TPM/10 + 1)"

    print(f"\n{adata.n_obs:,} cells x {adata.n_vars:,} genes")
    print(adata.obs["status"].value_counts().to_string())
    print(f"patients: {adata.obs['patient'].nunique()} (incl. 'pooled' combo plates)")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output, compression="gzip")
    print(f"saved {args.output}")


if __name__ == "__main__":
    main()
