process LOAD_COUNTS {
    tag "${sample_id}"

    input:
    tuple val(sample_id), val(modality), path(data_path), val(raw_path_str)

    output:
    tuple val(sample_id), val(modality), path("${sample_id}_loaded.rds"), val(raw_path_str), emit: rds
    path("${sample_id}_load_qc.tsv"), emit: qc

    script:
    """
    Rscript ${projectDir}/bin/load_counts.R \\
        --sample_id '${sample_id}' \\
        --modality  '${modality}' \\
        --path      '${data_path}' \\
        --raw_path  '${raw_path_str}' \\
        --outdir    ./
    """
}
