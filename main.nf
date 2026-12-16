#!/usr/bin/env nextflow
/*
 * kiloMETER: 5base (Illumina DRAGEN) BAM -> Bismark-like BAM -> METER
 *
 *   CONVERT_5BASE    per sample  name sort, proper pairs, optional subsampling
 *   BISMARK_EXTRACT  per sample  bismark_methylation_extractor (CpG)
 *   METER_SAMPLE     per sample  create_read_table + filter_cov_alpha100
 *   METER_QUANT      cohort      DMS beta table + PTS
 *   METER_DETECT     cohort      PTR + detection call
 *   METER_SUBTYPE    cohort      only with --tumor_type breast
 */

include { CONVERT_5BASE   } from './modules/convert_5base'
include { BISMARK_EXTRACT } from './modules/bismark_extract'
include { METER_SAMPLE ; METER_QUANT ; METER_DETECT ; METER_SUBTYPE } from './modules/meter'

def helpMessage() {
    return """
    Usage:
      nextflow run main.nf --input samplesheet.csv --outdir results \\
          [--tumor_type custom|breast|colon] [--dmr dmr.rds --dms dms.rds] \\
          [--subsample 0.1 --seed 42]

    Samplesheet (CSV, header required): sample,bam

    Main options:
      --tumor_type   custom (default: requires --dmr and --dms)
                     breast (assets/breast_*.rds, also runs METER subtype)
                     colon  (assets/crc_*.rds)
      --subsample    fraction of read pairs to keep, in (0, 1] (default: off)
      --seed         subsampling seed (default: 42)
      --ptr_zscores  PTR threshold table (default: assets/PTR_z_scores.rds)
      --ptr_z        threshold column of --ptr_zscores (default: z3)
    """.stripIndent()
}

// Pick DMR/DMS (and subtype references) from --tumor_type.
def resolveReferences(p) {
    def assets = "${projectDir}/assets"
    def builtin = [
        breast: [dmr: "${assets}/breast_dmr_filtered.rds",
                 dms: "${assets}/breast_dms_filtered.rds", subtype: true],
        colon : [dmr: "${assets}/crc_dmr.rds",
                 dms: "${assets}/crc_dms.rds", subtype: false]
    ]
    def refs
    if (p.tumor_type == 'custom') {
        if (!p.dmr || !p.dms) {
            error "--tumor_type custom requires --dmr and --dms"
        }
        refs = [dmr: p.dmr, dms: p.dms, subtype: false]
    }
    else if (builtin.containsKey(p.tumor_type)) {
        if (p.dmr || p.dms) {
            error "--dmr/--dms are only allowed with --tumor_type custom"
        }
        refs = new LinkedHashMap(builtin[p.tumor_type])
    }
    else {
        error "Invalid --tumor_type '${p.tumor_type}': use custom, breast or colon"
    }
    refs.ptr_zscores = p.ptr_zscores
    refs.subtype_dmr = p.subtype_dmr
    refs.subtype_ref = p.subtype_ref
    return refs
}

def readSamplesheet(path) {
    def rows = file(path, checkIfExists: true).splitCsv(header: true, strip: true)
    if (!rows) {
        error "Samplesheet ${path} is empty"
    }
    def missing = ['sample', 'bam'].findAll { col -> !rows[0].containsKey(col) }
    if (missing) {
        error "Samplesheet ${path}: missing column(s) ${missing.join(', ')}"
    }
    def seen = [] as Set
    return rows.collect { row ->
        def sample = row.sample
        if (!(sample ==~ /[A-Za-z0-9_-]+/)) {
            error "Invalid sample name '${sample}': use only letters, digits, '_' and '-'"
        }
        if (!seen.add(sample)) {
            error "Duplicated sample name '${sample}' in ${path}"
        }
        tuple(sample, file(row.bam, checkIfExists: true))
    }
}

workflow {
    main:
    if (params.help) {
        log.info helpMessage()
        return
    }
    if (!params.input) {
        error "Missing --input samplesheet.csv\n${helpMessage()}"
    }
    if (params.subsample != null) {
        def rate = params.subsample as double
        if (!(rate > 0 && rate <= 1)) {
            error "--subsample must be in (0, 1], got ${params.subsample}"
        }
    }

    def refs = resolveReferences(params)
    def samples = readSamplesheet(params.input)

    log.info """
    kiloMETER ${workflow.manifest.version}
      samples     : ${samples.size()}
      tumor_type  : ${params.tumor_type}
      DMR / DMS   : ${refs.dmr} / ${refs.dms}
      PTR zscores : ${refs.ptr_zscores} (${params.ptr_z})
      subtype     : ${refs.subtype}
      subsample   : ${params.subsample != null ? "${params.subsample} (seed ${params.seed})" : 'off'}
      outdir      : ${params.outdir}
      workDir     : ${workflow.workDir}
    """.stripIndent()

    if (params.tumor_type != 'breast' && params.ptr_zscores == "${projectDir}/assets/PTR_z_scores.rds") {
        log.warn "PTR threshold: using the default METER z-scores (assets/PTR_z_scores.rds) with --tumor_type ${params.tumor_type}"
    }

    ch_dmr = channel.value(file(refs.dmr, checkIfExists: true))
    ch_dms = channel.value(file(refs.dms, checkIfExists: true))
    ch_zscores = channel.value(file(refs.ptr_zscores, checkIfExists: true))

    CONVERT_5BASE(channel.fromList(samples))
    BISMARK_EXTRACT(CONVERT_5BASE.out.bam)
    METER_SAMPLE(BISMARK_EXTRACT.out.cpg, ch_dmr)

    METER_QUANT(
        METER_SAMPLE.out.cov.map { _sample, cov -> cov }.collect(),
        ch_dms
    )
    METER_DETECT(
        METER_SAMPLE.out.read_table.map { _sample, rt -> rt }.collect(),
        ch_zscores
    )
    if (refs.subtype) {
        METER_SUBTYPE(
            BISMARK_EXTRACT.out.cov.map { _sample, cov -> cov }.collect(),
            file(refs.subtype_dmr, checkIfExists: true),
            file(refs.subtype_ref, checkIfExists: true)
        )
    }
}
