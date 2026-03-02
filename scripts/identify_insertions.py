"""
identify_insertions.py
======================
Extract transposon insertion sites from a sorted, indexed BAM file.

For each aligned read the 5' genomic coordinate is used as the insertion
position (the point where Tn5 cleaved the DNA).  An optional TSD offset
can shift the coordinate to the centre of the target-site duplication.

Snakemake interface
-------------------
snakemake.input.bam       – path to sorted, indexed BAM
snakemake.output.tsv      – output TSV path
snakemake.params.*        – see config/config.yaml → counting section
snakemake.log             – stderr log path
snakemake.wildcards.sample – sample name
"""

import sys
import logging
from collections import defaultdict

import pysam


# ── Logging ──────────────────────────────────────────────────────────────────
log_path = snakemake.log[0]
logging.basicConfig(
    filename=log_path,
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
log = logging.getLogger(__name__)


# ── Parameters ────────────────────────────────────────────────────────────────
bam_path      = snakemake.input.bam
out_path      = snakemake.output.tsv
insertion_end = snakemake.params.insertion_end   # "5prime" | "3prime"
tsd_offset    = int(snakemake.params.tsd_offset)
min_reads     = int(snakemake.params.min_reads)
strand_filter = snakemake.params.strand          # "both" | "forward" | "reverse"
sample_name   = snakemake.params.sample_name

log.info("BAM:           %s", bam_path)
log.info("insertion_end: %s", insertion_end)
log.info("tsd_offset:    %d", tsd_offset)
log.info("min_reads:     %d", min_reads)
log.info("strand:        %s", strand_filter)


# ── Helper functions ──────────────────────────────────────────────────────────
def get_insertion_pos(read: pysam.AlignedSegment, end: str, offset: int) -> int:
    """Return the insertion coordinate (0-based) for a read.

    Parameters
    ----------
    read   : pysam.AlignedSegment
    end    : "5prime" or "3prime"
    offset : TSD half-offset to shift towards the duplication centre
    """
    if end == "5prime":
        if read.is_reverse:
            pos = read.reference_end - 1 + offset
        else:
            pos = read.reference_start - offset
    else:  # 3prime
        if read.is_reverse:
            pos = read.reference_start - offset
        else:
            pos = read.reference_end - 1 + offset
    return max(pos, 0)


def strand_passes(read: pysam.AlignedSegment, filter_: str) -> bool:
    if filter_ == "both":
        return True
    if filter_ == "forward":
        return not read.is_reverse
    if filter_ == "reverse":
        return read.is_reverse
    return True


# ── Main ──────────────────────────────────────────────────────────────────────
# counts[(chrom, pos, strand)] = int
counts: dict = defaultdict(int)
total_reads = 0
skipped_reads = 0

with pysam.AlignmentFile(bam_path, "rb") as bam:
    for read in bam.fetch():
        # Skip unmapped, secondary, supplementary
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            skipped_reads += 1
            continue

        if not strand_passes(read, strand_filter):
            skipped_reads += 1
            continue

        chrom  = read.reference_name
        strand = "-" if read.is_reverse else "+"
        pos    = get_insertion_pos(read, insertion_end, tsd_offset)

        counts[(chrom, pos, strand)] += 1
        total_reads += 1

log.info("Total reads processed: %d", total_reads)
log.info("Reads skipped:         %d", skipped_reads)
log.info("Unique sites (pre-filter): %d", len(counts))

# ── Compute RPM ───────────────────────────────────────────────────────────────
rpm_factor = total_reads / 1_000_000 if total_reads > 0 else 1.0

# ── Write output ──────────────────────────────────────────────────────────────
sites_written = 0
with open(out_path, "w") as fh:
    fh.write("chrom\tstart\tend\tsample\tstrand\treads\trpm\n")
    for (chrom, pos, strand), n in sorted(counts.items()):
        if n < min_reads:
            continue
        rpm = n / rpm_factor
        fh.write(
            f"{chrom}\t{pos}\t{pos + 1}\t{sample_name}\t{strand}\t{n}\t{rpm:.4f}\n"
        )
        sites_written += 1

log.info("Insertion sites written: %d", sites_written)
log.info("Done.")
