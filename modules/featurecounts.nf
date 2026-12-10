// featureCounts: counts how many reads from one sample fall in each gene.
// Settings are the same as the original counter.sh script.

process FEATURECOUNTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam)
    path(gtf)                     // gene annotation file (same for every sample)

    output:
    path("${meta.id}.txt"),         emit: counts    // gene counts for this sample
    path("${meta.id}.txt.summary"), emit: summary   // how many reads were counted or not (MultiQC can read it)

    script:
    // What the options do:
    //   -a ...        the GTF annotation file
    //   -o ...        name of the count file
    //   -T            number of threads
    //   -s 2          reverse-stranded counting (NEBNext Ultra II Directional kit)
    //   -t exon       count reads that overlap exons
    //   -g gene_id    add the exon counts up for each gene_id
    // No -p option: the reads are single-end.
    """
    featureCounts -a ${gtf} \\
        -o ${meta.id}.txt \\
        -T ${task.cpus} \\
        -s 2 \\
        -t exon \\
        -g gene_id \\
        ${bam}
    """
}
