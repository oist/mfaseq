# oist/mfaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.2.0dev - [unreleased]

### `Added`

- Modules `mfaseq/mapstats`, `mfaseq/mappability`, `mfaseq/abundance` and `mfaseq/velogp`, which run the steps of MFASeqPipeline from its bioconda package `mfaseq-pipeline`
- Mappability of each sample, abundance profiles relative to the reference sample (or of the sample alone), and replisome velocities estimated with VeloGP for samples with a growth rate
- Options `--gff`, `--genome_circular`, `--mapping_quality`, `--regions_bed`, `--exclude_regions`, `--windowsize`, `--origins`, `--origin_bed`, `--skip_velogp`, and `--velogp_*` for all settings of VeloGP in MFASeqPipeline
- MultiQC sections with the read statistics, abundance profiles, replisome velocities and delays at stall sites of all samples
- Test profile with a simulated MFA-seq dataset with known replisome velocity and a stall site, hosted on the `test-datasets` branch

## v0.1.0 - [2026-12-03]

First pre-release of oist/mfaseq, created with the [nf-core](https://nf-co.re/) template. It maps reads and pairs each growing sample with its reference sample; abundance profiles and fork velocity estimation with VeloGP will follow.

### `Added`

- Samplesheet with `reference` and `growthrate_perhour` columns, which pair growing samples with their non-replicating reference sample
- Reference genome options `--fasta`, `--bwa_index` and `--save_reference`
- Concatenation of multiple runs per sample, read mapping with BWA-MEM, and sorting, indexing and mapping statistics with SAMtools
