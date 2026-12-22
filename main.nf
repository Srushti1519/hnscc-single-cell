params.input   = "data/raw/GSE103322_HNSCC_all_data.txt.gz"
params.markers = "config/biomarkers.csv"
params.outdir  = "results"
params.min_cells = 10
params.umap_genes = "KRT16,WDR66,CXCL14,MMP1,LRRC15,ADAMTS2"

process LOAD_DATA {
    publishDir params.outdir, mode: 'copy'

    input:
    path matrix

    output:
    path "hnscc.h5ad"

    script:
    """
    load_data.py --input ${matrix} --output hnscc.h5ad
    """
}

process LOCALIZE_MARKERS {
    publishDir params.outdir, mode: 'copy'

    input:
    path h5ad
    path markers

    output:
    path "marker_*"

    script:
    """
    localize_markers.py --h5ad ${h5ad} --markers ${markers} --outdir .
    """
}

process PER_PATIENT_TEST {
    publishDir params.outdir, mode: 'copy'

    input:
    path h5ad
    path markers

    output:
    path "p*_*"

    script:
    """
    per_patient_test.py --h5ad ${h5ad} --markers ${markers} --min-cells ${params.min_cells} --outdir .
    """
}

process MAKE_UMAP {
    publishDir params.outdir, mode: 'copy'

    input:
    path h5ad

    output:
    path "umap_*.png"

    script:
    """
    make_umap.py --h5ad ${h5ad} --genes ${params.umap_genes} --outdir .
    """
}

workflow {
    matrix_ch  = channel.fromPath(params.input,   checkIfExists: true)
    markers_ch = channel.fromPath(params.markers, checkIfExists: true)

    h5ad_ch = LOAD_DATA(matrix_ch)
    LOCALIZE_MARKERS(h5ad_ch, markers_ch)
    PER_PATIENT_TEST(h5ad_ch, markers_ch)
    MAKE_UMAP(h5ad_ch)
}
