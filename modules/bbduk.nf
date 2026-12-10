// BBDuk: trims adapters, poly-A tails and low-quality bases from one single-end FASTQ file.
// Settings are the same as the original trimmer.sh script.

process BBDUK {
    tag "${meta.id}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.clean.fastq.gz"), emit: reads   // trimmed reads, labelled with the same meta
    path("${meta.id}.log"),                             emit: log     // trimming summary (MultiQC can read it)

    script:
    // Java memory for BBDuk: 80% of the memory requested in nextflow.config
    def heap_gb = (task.memory.toGiga() * 0.8).toInteger()

    // What the trimming options do:
    //   ref=...           adapter and poly-A sequences to look for
    //   ftl=12            force-trim the first 12 bases (messy start of NEBNext reads)
    //   k=13 mink=5       match adapter pieces of 13 bases, down to 5 at the read end
    //   ktrim=r           when an adapter is found, remove it and everything after it
    //   useshortkmers=t   allow the shorter (mink) matches at the read end
    //   qtrim=r trimq=20  trim low-quality bases (below 20) from the read end
    //   minlength=25      drop reads shorter than 25 bases after trimming
    // BBDuk prints its summary to the error stream, so '2>' saves it to a log file.
    // The log is named <sample>.log (no extra word in the name) because MultiQC builds
    // the sample name from the file name, and this way it matches the FastQC sample name.
    """
    bbduk.sh -Xmx${heap_gb}g \\
        t=${task.cpus} \\
        in=${reads} \\
        out=${meta.id}.clean.fastq.gz \\
        ref=${params.bbduk_polya},${params.bbduk_truseq} \\
        ftl=12 k=13 ktrim=r useshortkmers=t mink=5 qtrim=r trimq=20 minlength=25 \\
        2> ${meta.id}.log
    """
}
