nextflow.enable.dsl = 2

include { LOAD_COUNTS      } from './modules/load_counts'
include { AMBIENT_SOUPX    } from './modules/ambient_soupx'
include { QC_FILTER        } from './modules/qc_filter'
include { DOUBLET_SCDBL    } from './modules/doublet_scdbl'
include { NORMALIZE_SCT    } from './modules/normalize_sct'
include { INTEGRATE_HARMONY } from './modules/integrate_harmony'
include { CLUSTER_MARKERS  } from './modules/cluster_markers'
include { EXPORT_H5AD      } from './modules/export_h5ad'

workflow {
    ch_input = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def raw = row.raw_path ? row.raw_path : ''
            tuple(row.sample_id, row.modality, file(row.path), raw)
        }

    LOAD_COUNTS(ch_input)

    //soupx runs for all; R script skips for sn internally
    AMBIENT_SOUPX(LOAD_COUNTS.out.rds)

    QC_FILTER(AMBIENT_SOUPX.out.rds)

    DOUBLET_SCDBL(QC_FILTER.out.rds)

    //collect all per-sample rds before merge
    ch_all_rds = DOUBLET_SCDBL.out.rds
        .map { sample_id, modality, rds -> rds }
        .collect()

    NORMALIZE_SCT(ch_all_rds)

    INTEGRATE_HARMONY(NORMALIZE_SCT.out.rds)

    CLUSTER_MARKERS(INTEGRATE_HARMONY.out.rds)

    EXPORT_H5AD(CLUSTER_MARKERS.out.rds)
}
