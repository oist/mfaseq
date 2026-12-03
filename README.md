# oist/mfaseq

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/oist/mfaseq)
[![GitHub Actions CI Status](https://github.com/oist/mfaseq/actions/workflows/nf-test.yml/badge.svg)](https://github.com/oist/mfaseq/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/oist/mfaseq/actions/workflows/linting.yml/badge.svg)](https://github.com/oist/mfaseq/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/oist/mfaseq)

## Introduction

**oist/mfaseq** is a bioinformatics pipeline for marker frequency analysis (MFA-seq) data. It maps the reads of replicating (exponentially growing) samples and of non-replicating reference samples to a reference genome. From these, it computes DNA abundance profiles along the genome, and estimates replication fork velocities with [VeloGP](https://github.com/oist/VeloGP). It is the Nextflow version of [MFASeqPipeline](https://github.com/oist/MFASeqPipeline).

<p align="center">
  <img src="docs/images/mfaseq_overview.png" alt="oist/mfaseq overview: sample and reference reads are each mapped with bwa/mem, then analysed with mfaseq/mapstats and mfaseq/mappability; mfaseq/abundance combines both, and mfaseq/velogp estimates fork velocity from the abundance profile" width="400">
</p>

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Concatenation of multiple runs per sample
3. Read mapping ([`BWA-MEM`](https://github.com/lh3/bwa)), sorting and mapping statistics ([`SAMtools`](https://www.htslib.org/))
4. Read length and insert size of each sample, and the regions where its reads cannot be mapped reliably ([`MFASeqPipeline`](https://github.com/oist/MFASeqPipeline))
5. DNA abundance in windows along the genome, relative to the reference sample if there is one (`MFASeqPipeline`)
6. Replisome velocity over time, and delays at stall sites ([`VeloGP`](https://github.com/oist/VeloGP))
7. Present QC, mapping statistics, abundance profiles, velocities and delays ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2,reference,growthrate_perhour
stationary,stationary_R1.fastq.gz,stationary_R2.fastq.gz,,
exponential,exponential_R1.fastq.gz,exponential_R2.fastq.gz,stationary,1.386
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end). Each growing sample names its non-replicating reference sample and its exponential growth rate in 1/hour; reference samples leave both empty. See the [usage documentation](docs/usage.md) for details.

Now, you can run the pipeline using:

```bash
nextflow run oist/mfaseq \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta genome.fasta \
   --gff genome.gff \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Credits

oist/mfaseq was originally written by Florian G. Pflug.

We thank the following people for their extensive assistance in the development of this pipeline:

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use oist/mfaseq for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
