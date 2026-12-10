#!/usr/bin/env nextflow

// RNA-seq pipeline for single-end NEBNext Ultra II Directional libraries:
// QC of the raw reads, BBDuk trimming, QC of the trimmed reads, STAR mapping, featureCounts.

include { FASTQC     as FASTQC_RAW   } from './modules/fastqc'
include { FASTQC     as FASTQC_TRIM  } from './modules/fastqc'
include { MULTIQC    as MULTIQC_RAW  } from './modules/multiqc'
include { MULTIQC    as MULTIQC_TRIM } from './modules/multiqc'
include { MULTIQC    as MULTIQC_MAPPING } from './modules/multiqc'
include { BBDUK                      } from './modules/bbduk'
include { STAR_ALIGN                 } from './modules/star_align'
include { FEATURECOUNTS              } from './modules/featurecounts'

// Checks the samplesheet and returns a list of the problems it found (an empty list
// means the samplesheet is fine). It does not stop the pipeline itself: the workflow
// below calls error() with this list. (error() raised inside a function that is called
// from a channel operator is reported as a confusing "InvocationTargetException".)
def validateSamplesheet(rows) {
    if( rows.isEmpty() ) {
        return [ "the samplesheet has no samples" ]
    }

    // Column names come from the first line of the file
    def columns = rows[0].keySet()

    // Single-end only: one FASTQ column, named exactly 'fastq'
    // (checked first, so a paired-end sheet with fastq_1 and fastq_2 gets this explanation)
    def extraFastq = columns.findAll { col -> col.toLowerCase().startsWith('fastq') && col != 'fastq' }
    if( extraFastq ) {
        return [ "column(s) ${extraFastq.join(', ')} found. This pipeline is for single-end reads only: use one FASTQ column named 'fastq'" ]
    }

    // Stop early if the required columns are missing
    def missing = ['sample', 'fastq'].findAll { col -> !(col in columns) }
    if( missing ) {
        return [ "missing the required column(s): ${missing.join(', ')}. The first line must contain at least 'sample' and 'fastq'. Columns found: ${columns.join(', ')}" ]
    }

    // Check every row and collect the problems
    def problems = []
    def seen = []
    rows.eachWithIndex { row, i ->
        def line  = i + 2                     // line 1 of the file is the header
        def name  = row.sample ?: ''
        def fastq = row.fastq ?: ''

        // matches() must fit the whole name: a letter or number first, then letters, numbers, _ or -
        if( !name.matches('[A-Za-z0-9][A-Za-z0-9_-]*') ) {
            problems.add("line ${line}: sample name '${name}' must start with a letter or number and use only letters, numbers, underscores and hyphens")
        }
        else if( name in seen ) {
            problems.add("line ${line}: sample name '${name}' is used more than once")
        }
        seen.add(name)

        if( !(fastq.endsWith('.fastq.gz') || fastq.endsWith('.fq.gz')) ) {
            problems.add("line ${line}: fastq '${fastq}' must be a .fastq.gz (or .fq.gz) file")
        }
        else if( !file(fastq).exists() ) {
            problems.add("line ${line}: fastq file not found: ${fastq}")
        }
    }

    return problems
}

workflow {

    main:
    // One item per sample: [ meta, fastq ]
    // 'meta' holds the sample name (meta.id) plus every other column in the
    // samplesheet (for example lane, replicate, week), so any extra columns come along.
    // params.max_samples = -1 keeps all samples; use --max_samples 2 to test on two.
    ch_reads = channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .toList()                                   // gather every row so they can be checked together
        .flatMap { rows ->
            def problems = validateSamplesheet(rows)
            if( problems ) {
                error("Problems found in the samplesheet ${params.samplesheet}:\n  - " + problems.join('\n  - '))
            }
            rows
        }
        .map { row ->
            // every column except sample, fastq and id goes into meta (id is always the sample name)
            def meta = [ id: row.sample ] + row.findAll { key, value -> !(key in ['sample', 'fastq', 'id']) }
            [ meta, file(row.fastq) ]
        }
        .take(params.max_samples.toInteger())   // values typed on the command line arrive as text, so convert to integer


    // Run initial fastqc quality check prior to trimming
    FASTQC_RAW(ch_reads)

    // Wait until FastQC has finished for every sample, then gather all the
    // zip files into one list ('collect') so MultiQC runs just once.
    ch_multiqc_raw = FASTQC_RAW.out.zip.collect()
    MULTIQC_RAW(ch_multiqc_raw, 'multiqc_pre_trim')

    // Trim adapters and low-quality bases. Each sample keeps its meta label.
    BBDUK(ch_reads)

    // Run FastQC again on the trimmed reads (same process, run under a new name)
    FASTQC_TRIM(BBDUK.out.reads)

    // 'mix' puts the FastQC zips and the BBDuk logs into one channel, and
    // 'collect' gathers them so the post-trim MultiQC report is made once.
    ch_multiqc_trim = FASTQC_TRIM.out.zip.mix(BBDUK.out.log).collect()
    MULTIQC_TRIM(ch_multiqc_trim, 'multiqc_post_trim')

    // Map the trimmed reads to the genome. The STAR index folder is the same for
    // every sample, so it is passed in once and reused.
    STAR_ALIGN(BBDUK.out.reads, file(params.star_index, checkIfExists: true))

    // Gather the STAR summary files from every sample and make one MultiQC report
    // of the mapping results (same idea as the two reports above).
    ch_multiqc_mapping = STAR_ALIGN.out.log.collect()
    MULTIQC_MAPPING(ch_multiqc_mapping, 'multiqc_mapping')

    // Count reads per gene for each sample's BAM. The GTF is passed in once and reused.
    FEATURECOUNTS(STAR_ALIGN.out.bam, file(params.gtf, checkIfExists: true))

    publish:
    // Declare outputs to publish
    fastqc_raw_zip      = FASTQC_RAW.out.zip
    fastqc_raw_html     = FASTQC_RAW.out.html
    multiqc_raw_report  = MULTIQC_RAW.out.report
    multiqc_raw_data    = MULTIQC_RAW.out.data
    bbduk_log           = BBDUK.out.log
    trimmed_reads       = BBDUK.out.reads
    fastqc_trim_zip     = FASTQC_TRIM.out.zip
    fastqc_trim_html    = FASTQC_TRIM.out.html
    multiqc_trim_report = MULTIQC_TRIM.out.report
    multiqc_trim_data   = MULTIQC_TRIM.out.data
    star_bam            = STAR_ALIGN.out.bam
    star_log            = STAR_ALIGN.out.log
    multiqc_map_report  = MULTIQC_MAPPING.out.report
    multiqc_map_data    = MULTIQC_MAPPING.out.data
    counts              = FEATURECOUNTS.out.counts
    counts_summary      = FEATURECOUNTS.out.summary
}

output {
    // Configure publish targets (folders are relative to outputDir in nextflow.config)
    fastqc_raw_zip {
        path 'fastqc_raw'
    }
    fastqc_raw_html {
        path 'fastqc_raw'
    }
    multiqc_raw_report {
        path 'multiqc'
    }
    multiqc_raw_data {
        path 'multiqc'
    }
    bbduk_log {
        path 'trimming'
    }
    trimmed_reads {
        path 'trimmed_reads'
    }
    fastqc_trim_zip {
        path 'fastqc_trim'
    }
    fastqc_trim_html {
        path 'fastqc_trim'
    }
    multiqc_trim_report {
        path 'multiqc'
    }
    multiqc_trim_data {
        path 'multiqc'
    }
    star_bam {
        path 'star_mapping'
    }
    star_log {
        path 'star_mapping'
    }
    multiqc_map_report {
        path 'multiqc'
    }
    multiqc_map_data {
        path 'multiqc'
    }
    // Count files go alone in 'counts' so R can read the whole folder;
    // the summaries go in a separate folder.
    counts {
        path 'counts'
    }
    counts_summary {
        path 'counts_summary'
    }
}
