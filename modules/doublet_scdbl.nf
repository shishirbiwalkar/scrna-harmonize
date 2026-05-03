process DOUBLET_SCDBL {
    tag "${sample_id}"

    input:
    tuple val(sample_id), val(modality), path(rds)

    output:
    tuple val(sample_id), val(modality), path("${sample_id}_nodbl.rds"), emit: rds
    path("${sample_id}_doublet_qc.tsv"), emit: qc

    script:
    """
    Rscript ${projectDir}/bin/doublet_scdbl.R \\
        --sample_id '${sample_id}' \\
        --modality  '${modality}' \\
        --input     '${rds}' \\
        --outdir    ./
    """
}
