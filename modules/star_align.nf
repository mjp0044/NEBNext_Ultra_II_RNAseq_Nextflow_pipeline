// STAR: maps one sample's trimmed reads to the yeast genome.
// Settings are the same as the original starmapper.sh script.

process STAR_ALIGN {
    tag "${meta.id}"

    input:
    tuple val(meta), path(reads)
    path(star_index)              // the STAR genome index folder (made once beforehand)

    output:
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam"), emit: bam   // reads mapped to the genome, sorted
    path("${meta.id}.Log.final.out"),                                  emit: log   // mapping summary (MultiQC can read it)

    script:
    // What the options do:
    //   --genomeDir ...                  the STAR index to map against
    //   --readFilesCommand gunzip -c     unzip the .gz reads while reading them
    //   --outSAMtype BAM SortedByCoordinate   write a BAM file sorted by position
    //   --limitBAMsortRAM 6000000000     use up to 6 GB of memory for sorting
    //                                    (the memory set in nextflow.config must be larger than this)
    //   --outFilterMultimapNmax 20       drop reads that map to more than 20 places
    //   --outFilterType BySJout          keep only reads whose splice junctions pass STAR's filters
    //   --alignIntronMax 100             longest intron allowed (yeast introns are short)
    //   --alignMatesGapMax 100           longest gap between read mates (no effect on single-end reads)
    //   --outFileNamePrefix              start of every output file name, e.g. Anc1_wk0_S1.
    """
    STAR --runThreadN ${task.cpus} \\
        --genomeDir ${star_index} \\
        --readFilesIn ${reads} \\
        --readFilesCommand gunzip -c \\
        --outSAMtype BAM SortedByCoordinate \\
        --limitBAMsortRAM 6000000000 \\
        --outFilterMultimapNmax 20 \\
        --outFilterType BySJout \\
        --alignIntronMax 100 \\
        --alignMatesGapMax 100 \\
        --outFileNamePrefix ${meta.id}.
    """
}
