# NEBNext Ultra II RNA-seq pipeline (Nextflow)

A [Nextflow](https://www.nextflow.io/) pipeline for yeast RNA-seq data made with the
NEBNext Ultra II Directional RNA Library Prep Kit. It takes a samplesheet of
single-end FASTQ files, runs quality control, trimming, mapping and counting on every
sample in parallel, and writes MultiQC reports and a gene count table for each sample.

It was written for the Burke Lab (Oregon State University) and runs on the CQLS HPC
cluster, which uses SLURM and the `hqsub` job-submission wrapper. It was built and
checked on 96 single-end 100-bp libraries from an ethanol evolution experiment, and the
results match the lab's earlier script-based analysis exactly (trimming statistics, STAR
mapping statistics, gene counts and featureCounts summaries).

## Contents

- [Pipeline overview](#pipeline-overview)
- [What this pipeline is designed for](#what-this-pipeline-is-designed-for)
- [Quick start](#quick-start)
- [Reference files](#reference-files)
- [Setting up the samplesheet](#setting-up-the-samplesheet)
- [Running the pipeline](#running-the-pipeline)
- [If a run fails](#if-a-run-fails)
- [Where the results go](#where-the-results-go)
- [Tools used](#tools-used)
- [Resources requested per step](#resources-requested-per-step)
- [SLURM account](#slurm-account)
- [License](#license)

## Pipeline overview

```mermaid
flowchart LR
    S[samplesheet.csv] --> FQ1[FastQC<br>raw reads]
    FQ1 --> MQ1[MultiQC<br>pre-trim report]
    S --> BB[BBDuk<br>trimming]
    BB --> FQ2[FastQC<br>trimmed reads]
    FQ2 --> MQ2[MultiQC<br>post-trim report]
    BB --> MQ2
    BB --> ST[STAR<br>mapping]
    ST --> MQ3[MultiQC<br>mapping report]
    ST --> FC[featureCounts<br>gene counts]
```

1. FastQC on the raw reads
2. MultiQC report of the raw reads (`multiqc_pre_trim`)
3. BBDuk trimming
4. FastQC on the trimmed reads
5. MultiQC report of the trimmed reads, with the BBDuk trimming statistics (`multiqc_post_trim`)
6. STAR mapping to the genome, with a MultiQC report of the mapping statistics (`multiqc_mapping`)
7. featureCounts (reads per gene)

## What this pipeline is designed for

- **Library prep:** NEBNext Ultra II Directional RNA Library Prep Kit (reverse-stranded reads).
  Several settings are specific to this kit, so check them before using another prep:
  BBDuk force-trims the first 12 bases of every read (`ftl=12`), and featureCounts uses
  reverse-stranded counting (`-s 2`).
- **Reads:** **single-end only** (the original data are 100-bp single-end reads).
  Paired-end data are not supported.
- **Organism:** *Saccharomyces cerevisiae*, pipeline built and tested using the
  S288C reference genome R64-5-1 with the Ensembl release 114 annotation.
- **Computing environment:** the CQLS HPC cluster (SLURM, `hqsub`). The settings in
  `nextflow.config` (queue, SLURM account, file paths) are specific to that cluster
  and would need to be changed to run anywhere else.

## Quick start

On the Burke Lab cluster:

1. Get the pipeline files into your own project folder on the HPC:

   ```bash
   git clone https://github.com/mjp0044/NEBNext_Ultra_II_RNAseq_Nextflow_pipeline.git
   cd NEBNext_Ultra_II_RNAseq_Nextflow_pipeline
   ```

2. Open `nextflow.config` and set `project_dir` (in section 1) to your own project
   folder. It ships with the placeholder `/path/to/your/project`.
3. Put your `samplesheet.csv` in that folder (see [Setting up the samplesheet](#setting-up-the-samplesheet)).
4. Test on two samples:

   ```bash
   hqsub 'nextflow run main.nf --max_samples 2 -ansi-log false' -q burke_lab -p 2 -r test.hpc
   ```

5. If the test works, run all samples (`-resume` reuses anything that already finished):

   ```bash
   hqsub 'nextflow run main.nf -resume -ansi-log false' -q burke_lab -p 2 -r full_run.hpc
   ```

The reference files are **not** part of this repository (they are large). On the Burke
Lab cluster, `nextflow.config` already points to them. Anywhere else, you need your own
reference files: see [Reference files](#reference-files).

## Reference files

The pipeline maps reads and counts genes with a set of yeast reference files (`ref_dir`
in `nextflow.config`). On the Burke Lab cluster this is a shared, read-only folder:

```
/nfs5/IB/Burke_Lab/shared_data/NEBNext_Ultra_II_RNAseq_Nextflow_pipeline/reference/R64-5-1_ensembl114
```

It holds the genome sequence (SGD R64-5-1), the GTF annotation (Ensembl release 114) and
the STAR index, with its own `README.md` that records the versions. The genome
sequence, the GTF annotation and the STAR index are a **matched set**: the index was
built from that exact reference genome and annotation.

**Do not change or rebuild anything in the shared reference folder.** It is read only
for everyone, so that earlier results can always be traced to the files that made them.

**Do not swap in a different genome or annotation without rebuilding the STAR
index.** If you change the sequence or the annotation (a newer release, another
strain or species), or if you use this pipeline outside the Burke Lab cluster, build the
new files and index in **your own project folder** (not in the shared folder), and then
point your copy of `nextflow.config` at them. In this event, you need to:

1. Build a new STAR index from the new FASTA and GTF. The current index was built
   with STAR 2.7.11b like this:

   ```bash
   STAR --runMode genomeGenerate --runThreadN 12 \
        --genomeDir star_genome \
        --genomeFastaFiles ./reference/yeast_genome_fixed_headers.fasta \
        --genomeSAindexNbases 10 \
        --sjdbGTFfile ./reference/Saccharomyces_cerevisiae.R64-1-1.114.gtf
   ```

   `--genomeSAindexNbases 10` is the setting for a small genome like yeast. The
   `--sjdbOverhang` setting was left at STAR's default of 100, which suits 100-bp
   reads. For other read lengths, set it to the read length minus 1 (check the STAR
   manual). Run this as a job through `hqsub`, not on the login node.
2. Check that the chromosome names in the FASTA match the first column of the GTF.
   For example, the GTF lists the chromosomes as I, II, III, ... XVI and Mito (the
   mitochondrial genome), while the header in a freshly downloaded reference genome
   FASTA looks something like this:

   ```
   >ref|NC_001133| [org=Saccharomyces cerevisiae] [strain=S288C] [moltype=genomic] [chromosome=I]
   ```

   An easy way to get them to match is to change each FASTA header to just the
   chromosome name used in the GTF, for example:

   ```
   >I
   ```

   The rest of the information in the header is not needed.
3. Keep the new files and index together in their own folder inside your project
   folder, and set `ref_dir` in your copy of `nextflow.config` to that folder (and the
   `gtf` file name, if it differs). The `star_index` setting follows `ref_dir`, so the
   index folder must be named `star_genome`, or change `star_index` as well.
4. Run a small test first (`--max_samples 2`) and check the mapping rates in the MultiQC report.

This pipeline does not build the index for you.

## Setting up the samplesheet

The samplesheet is a CSV file with **one row per sample** (one FASTQ file per sample).
The pipeline reads it to find your samples, and it uses the `sample` column as the
name of each sample in all outputs.

### Columns

| Column      | Required | What goes in it                                                      |
|-------------|----------|-----------------------------------------------------------------------|
| `sample`    | yes      | A unique sample name, e.g. `Anc1_wk0_S1`. Used in output file names.  |
| `fastq`     | yes      | The **full path** to the sample's `.fastq.gz` file.                   |
| anything else | no     | Extra columns are allowed (for example `lane`, `replicate`, `week`). They are kept with each sample but the current pipeline does not use them. |

The column names go in the first line of the file, and the names `sample` and `fastq`
must be spelled exactly like that.

### Example

The full 96-sample samplesheet from the ethanol experiment is in
[`examples/samplesheet_example.csv`](examples/samplesheet_example.csv). The first rows
look like this:

```
sample,fastq,lane,replicate,week
Anc1_wk0_S1,/nfs5/IB/Burke_Lab/Ethanol_RNAseq/raw/lane1-s001-index-ATCACG-Anc1_wk0_S1_L001_R1_001.fastq.gz,lane1,Anc1,wk0
rep66_wk1_S2,/nfs5/IB/Burke_Lab/Ethanol_RNAseq/raw/lane1-s002-index-CGATGT-rep66_wk1_S2_L001_R1_001.fastq.gz,lane1,rep66,wk1
```

### Rules

- **Sample names must be unique.** Two rows with the same name would overwrite each
  other's results.
- **Use letters, numbers, underscores and hyphens only.** No spaces, and no commas
  anywhere in a row (commas separate the columns).
- **Start each sample name with a letter or a number.** A name that starts with a
  hyphen or an underscore (for example `-rep1` or `_rep1`) is rejected, because the
  name is used in output file names and a leading hyphen can be read as an option by
  command-line tools. `rep1`, `1_rep` and `S1-rep` are fine.
- **Give the real path to each FASTQ in the `fastq` column.**
  The pipeline only reads your FASTQ files and never changes them. If your FASTQ files
  are symbolic links (a folder of links to the originals), use `readlink -f` to get the real path.
  Links can break or point somewhere else if folders are moved, and a real path keeps the samplesheet working correctly.
- **One FASTQ column only, named `fastq`.** The reads are single-end, so a second
  column such as `fastq_2` is rejected.
- **FASTQ files must end in `.fastq.gz` (or `.fq.gz`).**

### Checks at the start of a run

Before any job is submitted, the pipeline checks the samplesheet: the required columns,
unique and valid sample names, `.fastq.gz` file names, and that every file exists. If
anything is wrong it stops and lists **every** problem with its line number, for example:

```
Problems found in the samplesheet /path/samplesheet.csv:
  - line 3: sample name 'rep 66' must start with a letter or number and use only letters, numbers, underscores and hyphens
  - line 5: fastq file not found: /path/to/missing.fastq.gz
```

Make your samplesheet however suits your own file naming. A spreadsheet saved as CSV
works well, with one warning: **in Excel, choose plain "CSV" (Comma delimited), not
"CSV UTF-8".** The UTF-8 version can put an invisible marker at the start of the file,
which may make the first column name (`sample`) unrecognized even though it looks
correct. If you see "missing the required column(s): sample" and the column is
clearly there, this is the likely cause.

## Running the pipeline

The [Quick start](#quick-start) shows the short version. The details are here.

1. Get the pipeline files (`main.nf`, `nextflow.config`, `modules/`) into your own
   project folder on the HPC, with `git clone` as in the Quick start.
2. Open `nextflow.config` and check **section 1** of the `params` block. Set
   `project_dir` to your own project folder (it ships with the placeholder
   `/path/to/your/project`; it is where the samplesheet lives and where results are
   written), and check `samplesheet`, `outdir`, and `slurm_account`. Section 2 holds the
   reference files (genome annotation and STAR index) and section 3 the BBDuk adapter
   files; these normally stay the same.
3. Put your `samplesheet.csv` in the project folder if you haven't already.
4. **Test on two samples first**, then run all samples (see the Quick start).

### What the submission line means

```bash
hqsub 'nextflow run main.nf -resume -ansi-log false' -q burke_lab -p 2 -r full_run.hpc
```

| Part                    | What it does                                                                 |
|-------------------------|------------------------------------------------------------------------------|
| `hqsub '...'`           | Submits the quoted command to SLURM as a job (the "head job" that runs Nextflow). Nextflow then submits one SLURM job per task. |
| `nextflow run main.nf`  | Starts the pipeline.                                                         |
| `-resume`               | Skips steps that already finished with the same inputs. Leave it off for a brand-new run. |
| `-ansi-log false`       | **Needed when Nextflow runs through `hqsub`.** Nextflow normally redraws a live progress display using terminal control codes. In a job's output file these codes make the log unreadable and can garble your terminal when you `cat` the file. This option writes plain text, one line per event. With it, the progress messages go to the `.e` file. |
| `-q burke_lab`          | The SLURM queue (partition) for the head job.                                |
| `-p 2`                  | Number of processors requested for the head job. `hqsub` says to match this to the threads the command uses. Nextflow itself uses little, so 2 is enough. The tasks it submits (STAR, etc.) get their own CPUs from `nextflow.config`. Without `-m`, `hqsub` gives the head job 4000 MB per CPU, so `-p 2` gets 8 GB. |
| `-r full_run.hpc`       | Name of the run. `hqsub` makes a folder with this name holding the `.o` and `.e` files. Each run needs a new name; reusing one is refused unless you add `--force`. |

To check a submission without running it, add `--dry-run` (sets up the run folder but submits nothing) or `--check`.

Always launch through `hqsub` as above. Do **not** run `nextflow run` directly on the
login node: it has memory and CPU-time limits, and Java crashes there.

Check progress with `hqstat`. The run's output is in the `<name>.hpc` folder that
`hqsub` creates (the `.o` file has the Nextflow messages and the `.e` file has errors).

Useful options (add them after `main.nf`):

| Option                  | What it does                                                          |
|-------------------------|-----------------------------------------------------------------------|
| `--max_samples 2`       | Run only the first 2 samples (for testing)                            |
| `-resume`               | Skip steps that already finished with the same inputs                 |
| `-ansi-log false`       | Plain-text log (keeps the `.o` file readable)                         |
| `--slurm_account NAME`  | Charge jobs to a different SLURM account                              |

## If a run fails

`hqstat` shows the run as `failed` whenever Nextflow stops with an error. That includes
a samplesheet that does not pass the checks, which stops within seconds. **To find out
why, open the `.e` file** in the run's folder (for example
`my_run.hpc/my_run.hpc.e<jobid>`). The error message is at the end of the file.

```bash
tail -n 30 my_run.hpc/*.e*
```

Common messages:

| Message                                              | What to do                                                                |
|------------------------------------------------------|---------------------------------------------------------------------------|
| `Problems found in the samplesheet ...`              | Fix the lines listed (see [Setting up the samplesheet](#setting-up-the-samplesheet)) and run again. |
| `No such file or directory: /path/to/your/project/samplesheet.csv` | `project_dir` in `nextflow.config` is still the placeholder. Set it to your project folder. |
| `Invalid account or account/partition combination`   | Check `slurm_account` in `nextflow.config` (see [SLURM account](#slurm-account)). |
| `Unable to contact slurm controller`                 | SLURM was briefly unavailable. Wait until `hqstat` works again, then relaunch with `-resume` (finished steps are reused). |
| `Error executing process > 'STAR_ALIGN (sample)'`    | A step failed for that sample. The message shows the command and the task's `Work dir`; look at `.command.err` and `.command.log` in that folder. |

For more detail, the file `.nextflow.log` in the project folder records everything
Nextflow did in the last run.

After fixing the problem, relaunch with `-resume` and a **new run name** (`hqsub`
refuses a name that already exists).

## Where the results go

All outputs go under `results/` in the project folder:

| Folder                       | Contents                                                      |
|------------------------------|---------------------------------------------------------------|
| `results/fastqc_raw/`        | FastQC reports for the raw reads                              |
| `results/trimmed_reads/`     | Trimmed reads (`<sample>.clean.fastq.gz`)                     |
| `results/trimming/`          | BBDuk trimming summary for each sample (`<sample>.log`)       |
| `results/fastqc_trim/`       | FastQC reports for the trimmed reads                          |
| `results/multiqc/`           | `multiqc_pre_trim.html`, `multiqc_post_trim.html` and `multiqc_mapping.html` (STAR mapping rates for all samples) |
| `results/star_mapping/`      | STAR output: sorted BAM (`<sample>.Aligned.sortedByCoord.out.bam`) and mapping summary (`<sample>.Log.final.out`) |
| `results/counts/`            | featureCounts gene counts, one file per sample (`<sample>.txt`). Only count files, so a whole folder can be read into R at once |
| `results/counts_summary/`    | featureCounts summaries (`<sample>.txt.summary`): reads counted and not counted |
| `results/pipeline_info/`     | Run report, timeline, task table (`trace.txt`) and workflow diagram |

The working files that Nextflow creates while it runs are in the `work/` folder. It can
be large. Delete it when you have finished and checked your results.

## Tools used

Versions of the CQLS installs at the time of writing:

Nextflow 26.10.6, FastQC 0.12.1, BBTools (BBDuk) 39.33, STAR 2.7.11b, MultiQC 1.33,
featureCounts 1.6.3 (the CQLS install at `/local/cluster/bin/featureCounts`).

The STAR index must have been built with a compatible STAR version (this one was built
with 2.7.11b, with `--sjdbOverhang 100` for 100-bp reads).

## Resources requested per step

Set in `nextflow.config` from the 96-sample run (peak use in brackets):

| Step          | CPUs | Memory | Peak memory seen |
|---------------|------|--------|------------------|
| FastQC        | 1    | 1 GB   | about 500 MB     |
| MultiQC       | 1    | 4 GB   | about 280 MB     |
| BBDuk         | 4    | 5 GB   | about 2.5 GB     |
| STAR          | 4    | 8 GB   | about 3 GB       |
| featureCounts | 2    | 1 GB   | about 120 MB     |

At most 8 tasks run at the same time (`queueSize` in `nextflow.config`), to share the
`burke_lab` node.

## SLURM account

On the CQLS HPC, jobs for the `burke_lab` queue must be charged to the `burke_lab`
account. `hqsub` does this for you, but Nextflow submits its own jobs, so the account is
set in `nextflow.config` (`slurm_account`). If you see
`Invalid account or account/partition combination specified`, check that setting.

## License

This pipeline is released under the Apache License 2.0. See the `LICENSE` file in
this repository.
