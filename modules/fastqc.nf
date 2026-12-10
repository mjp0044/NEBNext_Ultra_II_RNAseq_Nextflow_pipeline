// FastQC on one single-end FASTQ file.
// Used twice in main.nf (before and after trimming) via include aliases.
// Where the results are published and the resources requested are set
// per alias in nextflow.config.

process FASTQC {
    tag "${meta.id}"

    input:
    tuple val(meta), path(reads)

    output:
    path("*_fastqc.html"), emit: html
    path("*_fastqc.zip"),  emit: zip

    script:
    """
    fastqc ${reads}
    """
}
