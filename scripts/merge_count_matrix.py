"""
merge_count_matrix.py
=====================
Merge per-sample insertion-site TSV files into a single wide-format
count matrix.

Rows    = insertion sites  (chrom, start, end, strand)
Columns = one column per sample (raw read counts)

Missing values (site not detected in a sample) are filled with 0.

Snakemake interface
-------------------
snakemake.input.tsvs  – list of per-sample TSV paths
snakemake.output.matrix – output TSV path
snakemake.log         – stderr log path
"""

import logging
import pandas as pd

# ── Logging ──────────────────────────────────────────────────────────────────
logging.basicConfig(
    filename=snakemake.log[0],
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
log = logging.getLogger(__name__)

# ── Load each sample ──────────────────────────────────────────────────────────
frames = []
for tsv in snakemake.input.tsvs:
    df = pd.read_csv(tsv, sep="\t")
    # Keep only site identity + read count
    df = df[["chrom", "start", "end", "sample", "strand", "reads"]]
    frames.append(df)

combined = pd.concat(frames, ignore_index=True)
log.info("Total records loaded: %d", len(combined))

# ── Pivot to wide format ──────────────────────────────────────────────────────
matrix = combined.pivot_table(
    index=["chrom", "start", "end", "strand"],
    columns="sample",
    values="reads",
    aggfunc="sum",
    fill_value=0,
).reset_index()

matrix.columns.name = None

# Sort by genomic coordinates
matrix = matrix.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

log.info("Unique insertion sites: %d", len(matrix))
log.info("Samples: %s", list(matrix.columns[4:]))

# ── Write ──────────────────────────────────────────────────────────────────────
matrix.to_csv(snakemake.output.matrix, sep="\t", index=False)
log.info("Written to %s", snakemake.output.matrix)
