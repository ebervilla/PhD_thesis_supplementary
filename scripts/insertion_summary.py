"""
insertion_summary.py
====================
Compute per-sample insertion-site summary statistics.

Output columns (TSV):
    sample
    total_sites         – number of unique insertion sites detected
    total_reads         – total reads mapping to insertion sites
    median_reads        – median reads per insertion site
    max_reads           – highest read count at any single site
    genome_size_bp      – total reference genome length
    fraction_covered    – fraction of genome positions that are insertion sites

Snakemake interface
-------------------
snakemake.input.tsvs        – list of per-sample insertion TSV paths
snakemake.input.genome_fai  – samtools .fai index of reference genome
snakemake.output.summary    – output TSV path
snakemake.log               – stderr log path
"""

import logging
import pandas as pd
import numpy as np

logging.basicConfig(
    filename=snakemake.log[0],
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
log = logging.getLogger(__name__)

# ── Genome size from .fai ─────────────────────────────────────────────────────
fai = pd.read_csv(
    snakemake.input.genome_fai,
    sep="\t",
    header=None,
    usecols=[0, 1],
    names=["chrom", "length"],
)
genome_size = fai["length"].sum()
log.info("Genome size: %d bp", genome_size)

# ── Per-sample statistics ─────────────────────────────────────────────────────
rows = []
for tsv in snakemake.input.tsvs:
    df = pd.read_csv(tsv, sep="\t")
    sample = df["sample"].iloc[0] if len(df) > 0 else tsv

    total_sites  = len(df)
    total_reads  = int(df["reads"].sum()) if total_sites > 0 else 0
    median_reads = float(df["reads"].median()) if total_sites > 0 else 0.0
    max_reads    = int(df["reads"].max()) if total_sites > 0 else 0
    frac_covered = total_sites / genome_size if genome_size > 0 else 0.0

    rows.append({
        "sample":          sample,
        "total_sites":     total_sites,
        "total_reads":     total_reads,
        "median_reads":    round(median_reads, 2),
        "max_reads":       max_reads,
        "genome_size_bp":  genome_size,
        "fraction_covered": round(frac_covered, 6),
    })

    log.info(
        "%s: sites=%d  reads=%d  median=%.1f  max=%d  frac=%.6f",
        sample, total_sites, total_reads, median_reads, max_reads, frac_covered,
    )

summary = pd.DataFrame(rows)
summary.to_csv(snakemake.output.summary, sep="\t", index=False)
log.info("Summary written to %s", snakemake.output.summary)
