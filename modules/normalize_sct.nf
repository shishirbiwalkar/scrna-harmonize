process NORMALIZE_SCT {
    //receives all per-sample rds; merges and runs SCTransform v2

    input:
    path(rds_files)

    output:
    path("merged_normalized.rds"), emit: rds
    path("normalize_summary.tsv"), emit: summary

    script:
    """
    Rscript ${projectDir}/bin/normalize_sct.R \\
        --outdir ./
    """
}
