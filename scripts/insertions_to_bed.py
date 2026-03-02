"""
insertions_to_bed.py
====================
Convert the merged count matrix to BED format for genome-browser
visualisation.

BED columns:
    chrom  chromStart  chromEnd  name  score  strand

score = total reads across all samples (capped at 1000 per BED specification).

Snakemake interface
-------------------
snakemake.input.matrix  – merged count matrix TSV
snakemake.output.bed    – output BED path
snakemake.log           – stderr log path
"""

import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
log = logging.getLogger(__name__)

# ── Load ──────────────────────────────────────────────────────────────────────
matrix = pd.read_csv(snakemake.input.matrix, sep="\t")

coord_cols  = ["chrom", "start", "end", "strand"]
sample_cols = [c for c in matrix.columns if c not in coord_cols]

# ── Build BED ─────────────────────────────────────────────────────────────────
bed = matrix[coord_cols].copy()
bed["total_reads"] = matrix[sample_cols].sum(axis=1)
bed["score"] = bed["total_reads"].clip(upper=1000).astype(int)
bed["name"]  = (
    bed["chrom"].astype(str) + ":" +
    bed["start"].astype(str) + "-" +
    bed["end"].astype(str)
)

# Reorder to BED6
bed_out = bed[["chrom", "start", "end", "name", "score", "strand"]]

log.info("Insertion sites exported to BED: %d", len(bed_out))

# ── Write ──────────────────────────────────────────────────────────────────────
bed_out.to_csv(snakemake.output.bed, sep="\t", index=False, header=False)
log.info("BED file written to %s", snakemake.output.bed)
