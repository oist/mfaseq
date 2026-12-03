#!/usr/bin/env python3
"""
Simulates a small MFA-seq dataset for the pipeline tests

The genome is a random circular chromosome of 120 kb with a single origin at 40 kb.
Cells grow exponentially with a doubling time of 1 hour. Replisomes start at the
origin at time 0 with a speed of 5 bp/s, which increases smoothly (logistically) to 15 bp/s,
reaching 10 bp/s after 30 minutes.
Since replicating the chromosome takes longer than a doubling time, replication
cycles overlap. A stall site at 80 kb delays every replisome passing it by 10
minutes. The annotation (GFF3) contains the origin and ten 1 kb stall sites: the
one at 80 kb and nine at random positions at least 10 kb from the origin, which don't delay
replisomes.

Replication times are computed like the reference implementation in VeloGP's
tests (tests/test_velocity_model.py): each replisome is tracked with a forward
Euler scheme that advances it by one base pair per step, and each position is
replicated by the replisome that reaches it first. In an exponentially growing
population, the abundance of position x relative to the origin is
P(x) = exp(-growthrate * t_rep(x)).

The stationary (non-replicating) sample has uniform coverage, the exponential
sample coverage proportional to P(x). Reads are paired-end Illumina-like reads
with a small substitution error rate.

Usage: simulate_test_data.py OUTPUT_DIR
"""

import argparse
import gzip
import math
import os

import numpy as np

SEED = 20261203
CHROMOSOME = "simchr"
GENOME_LENGTH = 120_000
ORIGIN = 40_000
DOUBLING_TIME = 3600.0  # seconds
GROWTHRATE = math.log(2) / DOUBLING_TIME  # per second
# Replisome speed v(t) = SPEED_START + (SPEED_END - SPEED_START) / (1 + exp(-(t - SPEED_MIDPOINT) / SPEED_TIMESCALE))
# (bp/s, seconds): from 5 to 15 bp/s, with 10 bp/s after 30 minutes, and 10% to 90% of the change within 22 minutes
SPEED_START, SPEED_END = 5.0, 15.0
SPEED_MIDPOINT = 1800.0
SPEED_TIMESCALE = 300.0
# Stall sites are [start, start + STALL_LENGTH), 0-based
STALL_LENGTH = 1000
DELAYING_STALL_SITE = 80_000
STALL_DELAY = 600.0  # seconds, spread evenly over the stall site
N_RANDOM_STALL_SITES = 9
# Random stall sites are this far from the origin at least, so replisomes reach them only after the first
# minutes, in which the velocity is hard to tell apart from delays at nearby sites
MIN_STALL_DISTANCE_FROM_ORIGIN = 10_000
# Reads
N_PAIRS = 50_000  # per sample
READ_LENGTH = 100
FRAGMENT_MEAN, FRAGMENT_SD = 300, 30
ERROR_RATE = 0.002
QUALITY = "I"

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def place_stall_sites(rng: np.random.Generator) -> list[int]:
    """ Start positions of the stall sites: the delaying one plus random non-overlapping ones """
    starts = [DELAYING_STALL_SITE]
    # Keep sites at least 1 kb apart from each other, and away from the origin (around the circular chromosome)
    while len(starts) < N_RANDOM_STALL_SITES + 1:
        s = int(rng.integers(0, GENOME_LENGTH - STALL_LENGTH))
        midpoint_distance = abs(s + STALL_LENGTH // 2 - ORIGIN)
        midpoint_distance = min(midpoint_distance, GENOME_LENGTH - midpoint_distance)
        if midpoint_distance - STALL_LENGTH // 2 < MIN_STALL_DISTANCE_FROM_ORIGIN:
            continue
        if any(abs(s - t) < 2 * STALL_LENGTH for t in starts):
            continue
        starts.append(s)
    return sorted(starts)


def replication_times() -> np.ndarray:
    """ Replication time of every position (seconds), with forward Euler steps of one base pair """
    L = GENOME_LENGTH
    # Extra time per base pair at the delaying stall site
    extra = np.zeros(L)
    extra[DELAYING_STALL_SITE:DELAYING_STALL_SITE + STALL_LENGTH] = STALL_DELAY / STALL_LENGTH

    def speed(t: float) -> float:
        return SPEED_START + (SPEED_END - SPEED_START) / (1.0 + math.exp(-(t - SPEED_MIDPOINT) / SPEED_TIMESCALE))

    t_rep = np.full(L, np.inf)
    for direction in (+1, -1):
        # With a single origin on a circular chromosome, each replisome may travel all
        # the way around; the replisome coming from the other side replicates the rest
        t, x = 0.0, ORIGIN
        t_rep[x % L] = min(t_rep[x % L], t)
        for _ in range(L):
            cell = x if direction > 0 else x - 1
            t += 1.0 / speed(t) + extra[cell % L]
            x += direction
            t_rep[x % L] = min(t_rep[x % L], t)
    return t_rep


def simulate_reads(rng: np.random.Generator, genome: str, weights: np.ndarray, prefix: str, sample: str):
    """ Writes gzipped paired FASTQ files with fragment midpoints drawn proportionally to weights """
    L = len(genome)
    p = weights / weights.sum()
    reads1, reads2 = [], []
    while len(reads1) < N_PAIRS:
        n = N_PAIRS - len(reads1)
        midpoints = rng.choice(L, size=n, p=p)
        lengths = np.maximum(np.rint(rng.normal(FRAGMENT_MEAN, FRAGMENT_SD, size=n)).astype(int), READ_LENGTH)
        minus = rng.random(n) < 0.5
        for m, f, neg in zip(midpoints, lengths, minus):
            start = m - f // 2
            # Skip fragments spanning the end of the (linear) reference sequence
            if start < 0 or start + f > L:
                continue
            fragment = genome[start:start + f]
            if neg:
                fragment = revcomp(fragment)
            reads1.append(fragment[:READ_LENGTH])
            reads2.append(revcomp(fragment)[:READ_LENGTH])

    def with_errors(read: str) -> str:
        r = np.frombuffer(read.encode(), dtype="S1").copy()
        hits = np.flatnonzero(rng.random(len(r)) < ERROR_RATE)
        for i in hits:
            r[i] = rng.choice([b for b in (b"A", b"C", b"G", b"T") if b != r[i]])
        return r.tobytes().decode()

    quality = QUALITY * READ_LENGTH
    for mate, reads in (("1", reads1), ("2", reads2)):
        # mtime=0 for reproducible files
        with open(f"{prefix}_R{mate}.fastq.gz", "wb") as raw, \
                gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
            for i, read in enumerate(reads):
                gz.write(f"@{sample}.{i + 1} {mate}\n{with_errors(read)}\n+\n{quality}\n".encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("output_dir")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    out = lambda name: os.path.join(args.output_dir, name)
    rng = np.random.default_rng(SEED)

    # Genome
    genome = "".join(rng.choice(list("ACGT"), size=GENOME_LENGTH))
    with open(out("genome.fasta"), "w") as f:
        f.write(f">{CHROMOSOME}\n")
        for i in range(0, GENOME_LENGTH, 80):
            f.write(genome[i:i + 80] + "\n")

    # Annotation. GFF coordinates are 1-based and inclusive. The origin feature is
    # 100 bp long, with its midpoint at ORIGIN (0-based), where VeloGP places it.
    stall_starts = place_stall_sites(rng)
    with open(out("genome.gff"), "w") as f:
        f.write("##gff-version 3\n")
        f.write(f"##sequence-region {CHROMOSOME} 1 {GENOME_LENGTH}\n")
        f.write(f"{CHROMOSOME}\tsimulation\tregion\t1\t{GENOME_LENGTH}\t.\t+\t.\t"
                f"ID={CHROMOSOME};Is_circular=true\n")
        features = [(ORIGIN - 50, ORIGIN + 50, "origin_of_replication", "oriS")]
        features += [(s, s + STALL_LENGTH, "stall_site", f"stall{i + 1}") for i, s in enumerate(stall_starts)]
        for start, end, ftype, name in sorted(features):
            f.write(f"{CHROMOSOME}\tsimulation\t{ftype}\t{start + 1}\t{end}\t.\t.\t.\tID={name};Name={name}\n")

    # Replication times and expected abundance, per 1 kb window
    t_rep = replication_times()
    abundance = np.exp(-GROWTHRATE * t_rep)
    with gzip.open(out("truth.tsv.gz"), "wt") as f:
        f.write("start\tend\treplication_time_s\tabundance\n")
        for s in range(0, GENOME_LENGTH, 1000):
            f.write(f"{s}\t{s + 1000}\t{t_rep[s:s + 1000].mean():.1f}\t{abundance[s:s + 1000].mean():.5f}\n")

    # Reads
    simulate_reads(rng, genome, np.ones(GENOME_LENGTH), out("stationary"), "stationary")
    simulate_reads(rng, genome, abundance, out("exponential"), "exponential")

    terminus = int(np.argmax(t_rep))
    print(f"Stall sites (0-based starts): {stall_starts}")
    print(f"Replication completes at {terminus} after {t_rep.max() / 60:.1f} min "
          f"({t_rep.max() / DOUBLING_TIME:.2f} doubling times); abundance there {abundance.min():.3f}")


if __name__ == "__main__":
    main()
