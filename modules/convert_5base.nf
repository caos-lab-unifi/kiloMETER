// 5base (DRAGEN) BAM -> Bismark-like, name-sorted, properly paired BAM.
// Optional per-pair subsampling (--subsample RATE, --seed N).
process CONVERT_5BASE {
    tag "${sample}"
    label 'process_convert'

    input:
    // staged in a subfolder: the output name can never clobber the input link
    tuple val(sample), path(bam, stageAs: 'input/*')

    output:
    tuple val(sample), path("${sample}.bam"), emit: bam
    path "${sample}.convert.log", emit: log

    script:
    def subsample = params.subsample != null
        ? "--subsample ${params.subsample} --seed ${params.seed}"
        : ''
    def mem_mb = Math.max(256L, (task.memory.toMega() * 0.7 / task.cpus) as long)
    """
    mkdir -p sort_tmp
    samtools sort -n -l 0 -@ ${task.cpus} -m ${mem_mb}M \\
        -T sort_tmp/${sample} -o - ${bam} \\
    | create_bismark_bam_from_5base_and_subset.py \\
        - ${sample}.bam --already-namesorted ${subsample} \\
    | tee ${sample}.convert.log
    rm -rf sort_tmp
    """

    stub:
    """
    touch ${sample}.bam ${sample}.convert.log
    """
}
