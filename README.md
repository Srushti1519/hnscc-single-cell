# Which cells make oral-cancer biomarkers? A single-cell follow-up

Bulk tissue profiling found genes that change from normal mucosa to dysplasia to oral cancer ([oral-cancer-biomarkers](https://github.com/Srushti1519/oral-cancer-biomarkers)). Bulk data averages all cells together, so it cannot say *which* cells make each gene. This project uses single-cell RNA-seq from head and neck tumors to place each biomarker in malignant, immune or stromal cells, and tests within each patient whether it is higher in the cancer cells.

The analysis runs as a **Nextflow** pipeline inside a **Docker** container, so the same code, package versions and results can be reproduced on any machine.

## Data

[GSE103322](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103322) (Puram et al., *Cell* 2017): 5,902 single cells from head and neck squamous cell carcinomas, Smart-seq2, expression in log2(TPM/10 + 1), with the authors' annotations of malignant cells and non-malignant cell types.

| | Cells |
|---|---|
| Malignant | 2,215 |
| Non-malignant (T, B, macrophage, dendritic, mast, fibroblast, endothelial, myocyte) | 3,363 |
| Unresolved (authors could not classify) | 324 |
| **Total** | **5,902** cells × 23,686 genes |

## Biomarkers tested

The 20-gene shortlist locked in the oral-cancer-biomarkers project, plus **CXCL14**, added from the literature and labelled as such in [`config/biomarkers.csv`](config/biomarkers.csv). 19 of the 21 genes are present in this dataset (LOC100506098 and LOC441178 are not).

## Pipeline

```
GSE103322 matrix ──► LOAD_DATA ──► hnscc.h5ad ──┬──► LOCALIZE_MARKERS ──► dot plot, placement tables
                                                ├──► PER_PATIENT_TEST ──► per-patient tests, summary, heatmap
                                                └──► MAKE_UMAP ─────────► UMAP figures
```

| Step | Script | What it does |
|---|---|---|
| `LOAD_DATA` | `bin/load_data.py` | Reads the GEO matrix in chunks into a sparse AnnData object; cleans labels (patient IDs, malignant / non-malignant / unresolved). |
| `LOCALIZE_MARKERS` | `bin/localize_markers.py` | Mean expression and % of cells expressing each gene per cell type; places each gene in the compartment where it is highest (not detected if < 5% of cells everywhere). |
| `PER_PATIENT_TEST` | `bin/per_patient_test.py` | Within each eligible patient, Wilcoxon rank-sum test of malignant vs non-malignant cells; Benjamini-Hochberg FDR across all patient × gene tests. |
| `MAKE_UMAP` | `bin/make_umap.py` | 2,000 most variable genes → PCA (30 components) → neighbour graph → UMAP, with a fixed random seed so the map is identical on every run. |

## Decisions (made before looking at the results)

1. **Cell labels:** the authors' published annotations are used as given.
2. **Unresolved cells** (324) are excluded from comparisons.
3. **Patient IDs** come from the cell names, which use three spellings (`HN28`, `HNSCC20`, `HNSCC_17`). 109 cells from two combined plates (`HNSCC_combo1/2`) have no patient ID; they are kept for cell-type placement and excluded from per-patient tests.
4. **Eligible patients:** at least 10 malignant and 10 non-malignant cells. 10 patients qualify: HNSCC5, 6, 16, 17, 18, 20, 22, 25, 26, 28.
5. **Wilcoxon rank-sum test** rather than a t-test, because single-cell values are mostly zeros and far from normally distributed.

## Results

### A map of all 5,902 cells

![UMAP by cell type and patient](results/umap_celltype_patient.png)

Each dot is a cell; cells with similar gene activity sit close together. Immune and stromal cells form one island per cell type, mixing all patients. Malignant cells instead form a separate island for each patient: every tumor has its own expression profile (inter-tumor heterogeneity, as reported by Puram et al.). This is why biomarkers are tested within each patient rather than across pooled cells.

![UMAP coloured by biomarker](results/umap_markers.png)

KRT16, WDR66 and CXCL14 light up the malignant islands; LRRC15 and ADAMTS2 light up the fibroblast island. CXCL14 is also expressed by a subset of fibroblasts.

### Where each biomarker is made

![Dot plot](results/marker_dotplot.png)

| Placed in | Genes |
|---|---|
| Malignant cells | KRT16, WDR66, MMP1, CLDN10, SCIN, (CXCL14) |
| Stromal cells | ADAMTS2, LRRC15 |
| Immune cells | none |
| Not detected | CRISP3, KRT4, CAPN14, C21orf15, SPRR2G, FAM3D, ANKRD20A11P, ATP6V0A4, ZG16B, FMO9P, PSCA |

- Of the six genes that rose in cancer in the bulk analysis, five are detected here: three in malignant cells and two (ADAMTS2, LRRC15) in fibroblast-type stromal cells. LRRC15 is a known marker of cancer-associated fibroblasts.
- Most genes that fell in cancer are not detected. They are genes of normal mucosa, and these tumor samples contain no normal epithelium, so this is the expected result rather than a failure.

### Higher in malignant cells, patient by patient

![Per-patient heatmap](results/per_patient_heatmap.png)

| Gene | Higher in malignant | Lower | No difference |
|---|---|---|---|
| **WDR66** | **10 / 10** | 0 | 0 |
| **KRT16** | **10 / 10** | 0 | 0 |
| **CXCL14** | **9 / 10** | 0 | 1 |
| MMP1 | 6 | 1 | 3 |
| ADAMTS2 | 0 | 5 | 5 |
| LRRC15 | 0 | 3 | 7 |

Full tables: [`results/per_patient_summary.csv`](results/per_patient_summary.csv), [`results/per_patient_tests.csv`](results/per_patient_tests.csv).

ADAMTS2 and LRRC15 being *lower* in malignant cells agrees with the placement step: they are made by the surrounding fibroblasts.

## Run it

Requirements: [Docker](https://www.docker.com/) and [Nextflow](https://www.nextflow.io/).

```bash
# 1. get the data (86 MB)
mkdir -p data/raw
curl -L -o data/raw/GSE103322_HNSCC_all_data.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/GSE103322/suppl/GSE103322_HNSCC_all_data.txt.gz

# 2. build the container
docker build -t hnscc-sc:1.0 .

# 3. run the pipeline (-resume reuses finished steps)
nextflow run main.nf -resume
```

Results are written to `results/`. Settings such as the minimum cells per patient can be changed on the command line, e.g. `nextflow run main.nf --min_cells 20`.

## Limitations

- **Significant is not the same as large.** With hundreds of cells, very small differences (for example 3% vs 0% of cells expressing) can pass FDR < 0.05. PSCA and CAPN14 show this pattern; a minimum effect size would be a sensible addition.
- Non-malignant cells are compared as one group, which mixes immune and stromal cell types.
- One dataset, tumor tissue only: no normal epithelium, so genes lost in cancer cannot be studied here.
- Cell labels come from the original authors and are not re-derived.

## Repository layout

```
bin/            pipeline scripts (one per step)
config/         biomarker list
main.nf         Nextflow pipeline
nextflow.config Docker settings
Dockerfile      container recipe
requirements.txt exact Python package versions
explore.ipynb   initial data exploration
results/        tables and figures
```

## Author

Srushti Shekar, M.S. Bioinformatics, Northeastern University