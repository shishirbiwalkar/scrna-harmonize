process AMBIENT_SOUPX {
    tag "${sample_id}"

    input:
    tuple val(sample_id), val(modality), path(rds), val(raw_path_str)

    output:
    tuple val(sample_id), val(modality), path("${sample_id}_soupx.rds"), emit: rds
    path("${sample_id}_soupx_qc.tsv"), emit: qc

    script:
    """
    Rscript ${projectDir}/bin/ambient_soupx.R \\
        --sample_id '${sample_id}' \\
        --modality  '${modality}' \\
        --input     '${rds}' \\
        --raw_path  '${raw_path_str}' \\
        --outdir    ./
    """
}
