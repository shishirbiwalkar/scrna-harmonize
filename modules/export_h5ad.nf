process EXPORT_H5AD {
    input:
    path(rds)

    output:
    path("kidney_harmonized.h5ad"), emit: h5ad

    script:
    """
    Rscript ${projectDir}/bin/export_h5ad.R \\
        --input   '${rds}' \\
        --outfile kidney_harmonized.h5ad \\
        --outdir  ./
    """
}
