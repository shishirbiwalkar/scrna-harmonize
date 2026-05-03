process CLUSTER_MARKERS {
    input:
    path(rds)

    output:
    path("clustered.rds"), emit: rds
    path("cluster_markers.tsv"), emit: markers
    path("cluster_summary.tsv"), emit: summary

    script:
    """
    Rscript ${projectDir}/bin/cluster_markers.R \\
        --input      '${rds}' \\
        --resolution '${params.leiden_res}' \\
        --outdir     ./
    """
}
