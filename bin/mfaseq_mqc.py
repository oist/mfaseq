#!/usr/bin/env python3
"""
Converts the results of oist/mfaseq into MultiQC custom content

Writes, into the current directory:
  mfaseq_mapstats_mqc.yaml   table of read length, insert size and read counts (mfaseq_mapstats)
  mfaseq_abundance_mqc.yaml  observed and fitted abundance profiles, one dataset per chromosome
  mfaseq_velocity_mqc.yaml   replisome velocity over time (VeloGP trajectories)
  mfaseq_delays_mqc.yaml     delays at stall sites and other v(x) features (VeloGP)

Sample names are taken from the file names: <sample>.stats, <sample>.abd.w<size>bp.gz,
<sample>.velogp.abd.gz, <sample>.velogp.vt.gz and <sample>.velogp.vx.gz. Files that are missing produce no section.
"""

import argparse
import csv
import gzip
import math
import os
import re
import statistics

import yaml

PARENT = {
    "parent_id": "mfaseq",
    "parent_name": "MFA-seq",
    "parent_description": "Results of the MFA-seq analysis: mapping statistics, DNA abundance along the genome, "
    "and replisome velocities and delays estimated with VeloGP.",
}


# Colours of the samples in the plots (Tableau 10)
PALETTE = ["#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac"]


def transparent(color: str, alpha: float) -> str:
    """ The colour #rrggbb with the given opacity, as rgba() """
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return f"rgba({r},{g},{b},{alpha})"


def sample_name(path: str, suffix_regex: str) -> str:
    return re.sub(suffix_regex, "", os.path.basename(path))


def read_tsv(path: str) -> list[dict]:
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))


def number(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return math.nan


def write(name: str, content: dict):
    with open(f"{name}_mqc.yaml", "w") as f:
        yaml.safe_dump({**PARENT, **content}, f, sort_keys=False)


def mapstats(files: list[str]):
    data = {}
    for path in sorted(files):
        with open(path) as f:
            fields = dict(line.rstrip("\n").split("\t", 1) for line in f if "\t" in line)
        total = number(fields.get("total_reads", "nan"))
        data[sample_name(path, r"\.stats$")] = {
            "read_length": number(fields.get("read_length", "nan")),
            "insert_size": number(fields.get("insert_size", "nan")),
            "total_reads": total,
            "mapped_pct": 100 * number(fields.get("mapped_reads", "nan")) / total if total else math.nan,
            "properly_paired_pct": 100 * number(fields.get("properly_paired_reads", "nan")) / total if total else math.nan,
        }
    if not data:
        return
    write("mfaseq_mapstats", {
        "id": "mfaseq_mapstats",
        "section_name": "Read statistics",
        "description": "Read length and insert size (medians) used to simulate reads for the mappability, "
        "and the fraction of reads that are mapped and properly paired.",
        "plot_type": "table",
        "pconfig": {"id": "mfaseq_mapstats_table", "title": "MFA-seq: read statistics"},
        "headers": {
            "read_length": {"title": "Read length", "suffix": " bp", "format": "{:,.0f}", "scale": False},
            "insert_size": {"title": "Insert size", "suffix": " bp", "format": "{:,.0f}", "scale": False},
            "total_reads": {"title": "Reads", "format": "{:,.0f}", "scale": "Blues"},
            "mapped_pct": {"title": "Mapped", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}", "scale": "RdYlGn"},
            "properly_paired_pct": {"title": "Properly paired", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}", "scale": "RdYlGn"},
        },
        "data": data,
    })


def abundance(files: list[str], fitted_files: list[str], colors: dict[str, str]):
    # Abundances fitted by VeloGP, per sample: {(chromosome, position): abundance}
    fitted: dict[str, dict[tuple[str, float], float]] = {}
    for path in fitted_files:
        fitted[sample_name(path, r"\.velogp\.abd(\.gz)?$")] = {
            (r["chr"], number(r["pos"])): number(r["y_pred"]) for r in read_tsv(path)
        }

    # observed/fits[chromosome][sample] = {position: abundance}
    observed: dict[str, dict[str, dict[float, float]]] = {}
    fits: dict[str, dict[str, dict[float, float]]] = {}
    for path in sorted(files):
        sample = sample_name(path, r"\.abd\.w[^.]*bp(\.gz)?$")
        rows = read_tsv(path)
        # Relative to the reference sample if there is one, otherwise the coverage of the sample alone
        with_reference = any(not math.isnan(number(r["coverage_ratio"])) for r in rows)
        value, mappable = ("coverage_ratio", "ratio_mappable") if with_reference else ("sample_coverage_avg", "sample_mappable")
        # Only well mappable windows, which are also the ones VeloGP uses
        points = [(r["seq"], number(r["midpoint"]), number(r[value])) for r in rows
                  if number(r[mappable]) > 0 and not math.isnan(number(r[value]))]
        if not points:
            continue
        # Scale each profile to a median of one, so that profiles with and without reference are comparable.
        # The fit is scaled by the same factor as the observed abundances it was fitted to.
        median = statistics.median(v for _, _, v in points)
        for chromosome, position, v in points:
            observed.setdefault(chromosome, {}).setdefault(sample, {})[position] = round(v / median, 5)
        if sample in fitted:
            # VeloGP reports windows at their midpoint rounded down; plot them at the exact midpoint
            midpoints = {(r["seq"], math.floor(number(r["midpoint"]))): number(r["midpoint"]) for r in rows}
            for (chromosome, position), v in sorted(fitted[sample].items()):
                if not math.isnan(v):
                    x = midpoints.get((chromosome, position), position)
                    fits.setdefault(chromosome, {}).setdefault(sample, {})[x] = round(v / median, 5)
    if not observed:
        return
    chromosomes = list(observed)
    # Observed abundances as half-transparent solid lines, the fits as dashed lines in the same colour
    data, series_colors, dash_styles = [], {}, {}
    for c in chromosomes:
        dataset = {}
        for sample, profile in observed[c].items():
            dataset[sample] = profile
            series_colors[sample] = transparent(colors[sample], 0.5)
            if sample in fits.get(c, {}):
                name = f"{sample} (fitted)"
                dataset[name] = fits[c][sample]
                series_colors[name] = colors[sample]
                dash_styles[name] = "dash"
        data.append(dataset)
    write("mfaseq_abundance", {
        "id": "mfaseq_abundance",
        "section_name": "Abundance",
        "description": "DNA abundance of each sample along the genome (pale solid lines), relative to its reference sample "
        "if it has one, and the abundance fitted by VeloGP (dashed lines). Windows that are not well mappable are "
        "omitted. Each profile is scaled to a median of one, and its fit by the same factor. "
        "For genomes with several chromosomes, select one with the buttons above the plot.",
        "plot_type": "linegraph",
        "pconfig": {
            "id": "mfaseq_abundance_plot",
            "title": "MFA-seq: abundance",
            "xlab": "Position (bp)",
            "ylab": "Relative abundance",
            "ymin": 0,
            "colors": series_colors,
            "dash_styles": dash_styles,
            # Don't average windows: MultiQC by default reduces each line to 500 points
            "smooth_points": None,
            "data_labels": [{"name": c, "xlab": f"Position on {c} (bp)"} for c in chromosomes],
        },
        "data": data,
    })


def velocity(files: list[str], colors: dict[str, str]):
    data = {}
    for path in sorted(files):
        rows = read_tsv(path)
        if not rows:
            continue
        # Beyond the replication time, no replisome is left and v(t) is the prior
        tmax = number(rows[0]["replicationtime"])
        data[sample_name(path, r"\.velogp\.vt(\.gz)?$")] = {
            round(number(r["t"]) / 60, 3): round(number(r["vt"]), 4) for r in rows if number(r["t"]) <= tmax
        }
    if not data:
        return
    write("mfaseq_velocity", {
        "id": "mfaseq_velocity",
        "section_name": "Replisome velocity",
        "description": "Replisome velocity over time since initiation at the origin, estimated with "
        "<a href='https://github.com/oist/VeloGP'>VeloGP</a>, up to the time replication completes.",
        "plot_type": "linegraph",
        "pconfig": {
            "id": "mfaseq_velocity_plot",
            "title": "MFA-seq: replisome velocity",
            "xlab": "Time (min)",
            "ylab": "Velocity (bp/s)",
            "ymin": 0,
            "colors": {sample: colors[sample] for sample in data},
        },
        "data": data,
    })


def delays(files: list[str]):
    # One row per sample, one column per site, in the order of the VeloGP output (by position)
    data: dict[str, dict[str, float]] = {}
    sites: dict[str, str] = {}
    for path in sorted(files):
        sample = sample_name(path, r"\.velogp\.vx(\.gz)?$")
        for r in read_tsv(path):
            sites.setdefault(r["name"], f"{r['chr']}:{int(number(r['begin'])) + 1:,}-{int(number(r['end'])):,}")
            data.setdefault(sample, {})[r["name"]] = number(r["delay_s"])
    if not data:
        return
    # A common colour scale for all sites
    largest = max((v for row in data.values() for v in row.values() if not math.isnan(v)), default=0)
    write("mfaseq_delays", {
        "id": "mfaseq_delays",
        "section_name": "Replisome delays",
        "description": "Delays of replisomes (in seconds) at the sites listed with <code>--velogp_vx_types</code> "
        "and <code>--velogp_vx_names</code>, estimated with VeloGP. Hover over a site for its location.",
        "plot_type": "table",
        "pconfig": {"id": "mfaseq_delays_table", "title": "MFA-seq: replisome delays", "no_violin": True},
        "headers": {
            name: {"title": name, "description": f"Delay at {name} ({location})", "suffix": " s",
                   "format": "{:,.0f}", "min": 0, "max": max(largest, 1), "scale": "Oranges"}
            for name, location in sites.items()
        },
        "data": data,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--stats", nargs="*", default=[], help="statistics from mfaseq_mapstats")
    parser.add_argument("--abundance", nargs="*", default=[], help="abundance tables from mfaseq_abundance")
    parser.add_argument("--velogp-abd", nargs="*", default=[], help="fitted abundances from VeloGP (--out-abundance)")
    parser.add_argument("--velogp-vt", nargs="*", default=[], help="trajectories from VeloGP (--out-trajectories)")
    parser.add_argument("--velogp-vx", nargs="*", default=[], help="feature delays from VeloGP (--out-vx-feature-delays)")
    args = parser.parse_args()
    # The same colour for a sample in all plots
    samples = sorted({sample_name(p, r"\.abd\.w[^.]*bp(\.gz)?$") for p in args.abundance}
                     | {sample_name(p, r"\.velogp\.vt(\.gz)?$") for p in args.velogp_vt})
    colors = {sample: PALETTE[i % len(PALETTE)] for i, sample in enumerate(samples)}
    mapstats(args.stats)
    abundance(args.abundance, args.velogp_abd, colors)
    velocity(args.velogp_vt, colors)
    delays(args.velogp_vx)


if __name__ == "__main__":
    main()
