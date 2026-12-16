// METER steps. METER_SAMPLE runs per sample; the others on the whole cohort.

process METER_SAMPLE {
    tag "${sample}"
    label 'process_meter_sample'

    input:
    tuple val(sample), path(cpg)
    path dmr

    output:
    tuple val(sample), path("${sample}.rds"), emit: read_table
    tuple val(sample), path("${sample}.alpha100.cov.gz"), emit: cov

    script:
    """
    meter_sample.R \\
        --sample ${sample} \\
        --cpg ${cpg} \\
        --dmr ${dmr} \\
        --min_sites ${params.min_sites}
    """

    stub:
    """
    touch ${sample}.rds ${sample}.alpha100.cov.gz
    """
}

process METER_QUANT {
    label 'process_meter_cohort'

    input:
    path covs, stageAs: 'cov/*'
    path dms

    output:
    path "dms_beta.rds", emit: beta
    path "meter_quant_PTS.{rds,csv}", emit: pts

    script:
    """
    meter_quant.R --cov_dir cov --dms ${dms}
    """

    stub:
    """
    touch dms_beta.rds meter_quant_PTS.rds meter_quant_PTS.csv
    """
}

process METER_DETECT {
    label 'process_meter_cohort'

    input:
    path read_tables, stageAs: 'read_tables/*'
    path ptr_zscores

    output:
    path "meter_detect_PTR.{rds,csv}", emit: ptr

    script:
    """
    meter_detect.R \\
        --read_tables read_tables \\
        --ptr_zscores ${ptr_zscores} \\
        --z_col ${params.ptr_z} \\
        --min_sites ${params.min_sites} \\
        --cores ${task.cpus}
    """

    stub:
    """
    touch meter_detect_PTR.rds meter_detect_PTR.csv
    """
}

process METER_SUBTYPE {
    label 'process_meter_cohort'

    input:
    path covs, stageAs: 'cov/*'
    path subtype_dmr
    path subtype_ref

    output:
    path "dmr_beta_subtype.rds", emit: beta
    path "RPC_components.{rds,csv}", emit: rpc

    script:
    """
    meter_subtype.R \\
        --cov_dir cov \\
        --subtype_dmr ${subtype_dmr} \\
        --subtype_ref ${subtype_ref} \\
        --min_sites ${params.min_sites_subtype}
    """

    stub:
    """
    touch dmr_beta_subtype.rds RPC_components.rds RPC_components.csv
    """
}
