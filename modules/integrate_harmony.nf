process INTEGRATE_HARMONY {
    input:
    path(rds)

    output:
    path("integrated_harmony.rds"), emit: rds
    path("harmony_summary.tsv"), emit: summary

    script:
    """
    Rscript ${projectDir}/bin/integrate_harmony.R \\
        --input  '${rds}' \\
        --outdir ./
    """
}
