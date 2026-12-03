# oist/mfaseq: test datasets

Test data for the [oist/mfaseq](https://github.com/oist/mfaseq) pipeline. The `test` profile reads them from this branch.

## `simulated/`

A small MFA-seq dataset simulated by [`simulate_test_data.py`](simulated/simulate_test_data.py) (`python3 simulate_test_data.py simulated`, needs numpy), with a known replisome velocity and stall site:

- `genome.fasta`: a random circular chromosome `simchr` of 120 kb.
- `genome.gff`: the origin `oriS` (type `origin_of_replication`) at 40 kb, and ten 1 kb stall sites `stall1`–`stall10` (type `stall_site`). Only `stall8`, at 80 kb, delays replisomes, by 10 minutes.
- `stationary_R{1,2}.fastq.gz`: 50,000 read pairs of a non-replicating reference sample, with uniform coverage.
- `exponential_R{1,2}.fastq.gz`: 50,000 read pairs of an exponentially growing sample, with a doubling time of 1 hour (growth rate 0.693 per hour). Replisomes move at 5 bp/s for the first 30 minutes, then at 15 bp/s. Replication takes about 92 minutes, so replication cycles overlap.
- `truth.tsv.gz`: the simulated replication time and abundance (relative to the origin) in 1 kb windows.

Reads are 100 bp, from fragments of 300 ± 30 bp, with a substitution error rate of 0.2%.

## `samplesheet/`

- `samplesheet_test.csv`: the samplesheet of the `test` profile, with the exponential sample and its stationary reference.
- `samplesheet_full.csv`: the samplesheet of the `test_full` profile, which also analyses the exponential sample without its reference, as `noreference`.
