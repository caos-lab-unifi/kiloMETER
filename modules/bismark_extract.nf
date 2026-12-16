// Bismark methylation extractor (CpG context only is kept).
process BISMARK_EXTRACT {
    tag "${sample}"
    label 'process_bismark'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("CpG_context_${sample}.txt.gz"), emit: cpg
    tuple val(sample), path("${sample}.bismark.cov.gz"), emit: cov
    tuple val(sample), path("${sample}.bedGraph.gz"), emit: bedgraph
    path "${sample}*{splitting_report.txt,M-bias.txt}", emit: reports

    script:
    // each --parallel worker uses ~3 cores (perl + samtools + gzip)
    def workers = Math.max(1, task.cpus.intdiv(3))
    def buffer_gb = Math.max(1L, (task.memory.toGiga() * 0.5) as long)
    """
    bismark_methylation_extractor \\
        --paired-end \\
        --comprehensive \\
        --no_overlap \\
        --gzip \\
        --bedGraph \\
        --parallel ${workers} \\
        --buffer_size ${buffer_gb}G \\
        --output . \\
        ${bam}
    rm -f CHG_context_* CHH_context_* Non_CpG_context_*
    """

    stub:
    """
    touch CpG_context_${sample}.txt.gz ${sample}.bismark.cov.gz \\
        ${sample}.bedGraph.gz ${sample}_splitting_report.txt \\
        ${sample}.M-bias.txt
    """
}
