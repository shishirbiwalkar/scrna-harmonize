process QC_FILTER {
    tag "${sample_id}"

    input:
    tuple val(sample_id), val(modality), path(rds)

    output:
    tuple val(sample_id), val(modality), path("${sample_id}_qcfiltered.rds"), emit: rds
    path("${sample_id}_qc.tsv"), emit: qc

    script:
    """
    Rscript ${projectDir}/bin/qc_filter.R \\
        --sample_id '${sample_id}' \\
        --modality  '${modality}' \\
        --input     '${rds}' \\
        --outdir    ./
    """
}
