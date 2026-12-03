# oist/mfaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.2.0dev - [unreleased]

### `Added`

## v0.1.0 - [2026-12-03]

First pre-release of oist/mfaseq, created with the [nf-core](https://nf-co.re/) template. It maps reads and pairs each growing sample with its reference sample; abundance profiles and fork velocity estimation with VeloGP will follow.

### `Added`

- Samplesheet with `reference` and `growthrate_perhour` columns, which pair growing samples with their non-replicating reference sample
- Reference genome options `--fasta`, `--bwa_index` and `--save_reference`
- Concatenation of multiple runs per sample, read mapping with BWA-MEM, and sorting, indexing and mapping statistics with SAMtools
