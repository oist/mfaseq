# oist/mfaseq: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Reference genome](#reference-genome) - Uncompressed genome and BWA index
- [FastQC](#fastqc) - Raw read QC
- [BWA and SAMtools](#bwa-and-samtools) - Read mapping and mapping statistics
- [Mappability](#mappability) - Regions where reads cannot be mapped reliably
- [Abundance](#abundance) - DNA abundance along the genome
- [VeloGP](#velogp) - Replisome velocity and delays at stall sites
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Reference genome

<details markdown="1">
<summary>Output files</summary>

- `genome/`
  - `*.fasta`: the uncompressed genome, if `--fasta` was gzip-compressed.
  - `bwa/`: BWA index of the genome, unless one was given with `--bwa_index`.

</details>

These files are only saved with `--save_reference`. Pass `genome/bwa` with `--bwa_index` to reuse the index in later runs.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

### BWA and SAMtools

<details markdown="1">
<summary>Output files</summary>

- `bwa/`
  - `<sample>.sorted.bam`: reads mapped with `bwa mem`, sorted by coordinate.
  - `<sample>.sorted.bam.bai`: BAM index.
- `bwa/samtools_stats/`
  - `<sample>.stats`, `<sample>.flagstat`, `<sample>.idxstats`: mapping statistics from `samtools stats`, `samtools flagstat` and `samtools idxstats`.

</details>

[BWA](https://github.com/lh3/bwa) maps the reads of each sample to the reference genome; the reads of samples with multiple runs are concatenated first. [SAMtools](https://www.htslib.org/) sorts and indexes the alignments and computes mapping statistics, which are summarised in the MultiQC report.

### Mappability

<details markdown="1">
<summary>Output files</summary>

- `mappability/`
  - `<sample>.stats`: total, mapped and properly paired reads, and the median read length and insert size.
  - `<sample>.mappability.bed`: regions where reads like those of the sample cannot be mapped reliably.

</details>

Reads (or read pairs) with the read length and insert size of the sample are simulated at every position of the genome and mapped with `bwa mem`. Positions from which they are not mapped back with at least `--mapping_quality` are non-mappable. Regions listed with `--exclude_regions` are non-mappable too.

### Abundance

<details markdown="1">
<summary>Output files</summary>

- `abundance/`
  - `<sample>.abd.w<windowsize>bp.gz`: table of the coverage of the sample (and of its reference sample) in windows of `--windowsize` bases, with their ratio and standard error, and the fraction of each window that is mappable.

</details>

### VeloGP

<details markdown="1">
<summary>Output files</summary>

- `velogp/`
  - `<sample>.velogp.abd.gz`, `<sample>.velogp.abd.pdf`: observed and fitted abundances.
  - `<sample>.velogp.vt.gz`, `<sample>.velogp.vt.pdf`: trajectories of the replisomes, and their velocity over time.
  - `<sample>.velogp.vx.gz`: delays at the sites listed with `--velogp_vx_types` and `--velogp_vx_names`.
  - `<sample>.velogp.pkl`: the fitted model, for further analysis in Python.

</details>

[VeloGP](https://github.com/oist/VeloGP) fits a model of replisomes moving from the origins with a velocity that varies over time to the abundance profile of each sample with a growth rate.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

The MFA-seq section of the report shows the read length, insert size and mapping rates of each sample, the abundance profiles of all samples (one plot per chromosome), the replisome velocity over time, and the delays at the sites listed with `--velogp_vx_types` and `--velogp_vx_names`.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
