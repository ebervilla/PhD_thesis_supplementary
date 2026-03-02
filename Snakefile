##############################################################################
# TnSeq Tn5 Analysis Pipeline – Read1
# ============================================================================
# Workflow:
#   1. FastQC (raw Read1)
#   2. Cutadapt  – remove Tn5 Mosaic End (ME) + Illumina adapter
#   3. FastQC (trimmed Read1)
#   4. Bowtie2   – align trimmed Read1 to reference genome
#   5. Filter    – MAPQ filter + remove secondary/supplementary alignments
#   6. Markdup   – mark (or remove) PCR duplicates
#   7. Flagstat / idxstats – alignment statistics
#   8. Identify insertion sites (5' end of aligned reads)
#   9. Merge count matrix across samples
#  10. RPM normalisation
#  11. BED export
#  12. MultiQC
##############################################################################

from pathlib import Path
import pandas as pd


# ── Configuration ─────────────────────────────────────────────────────────────
configfile: "config/config.yaml"

OUTPUT_DIR = config["output_dir"]

# ── Sample table ──────────────────────────────────────────────────────────────
samples = (
    pd.read_table(config["samples"], dtype=str)
      .set_index("sample", drop=False)
)
samples.index.names = ["sample_id"]

SAMPLES = samples.index.tolist()


# ── Include rule modules ───────────────────────────────────────────────────────
include: "rules/qc.smk"
include: "rules/trim.smk"
include: "rules/align.smk"
include: "rules/count.smk"


# ── Target rule ───────────────────────────────────────────────────────────────
rule all:
    """Collect all final outputs."""
    input:
        # QC report
        expand(
            "{output_dir}/qc/raw/{sample}_R1_fastqc.html",
            output_dir=OUTPUT_DIR,
            sample=SAMPLES,
        ),
        expand(
            "{output_dir}/qc/trimmed/{sample}_R1_trimmed_fastqc.html",
            output_dir=OUTPUT_DIR,
            sample=SAMPLES,
        ),
        f"{OUTPUT_DIR}/qc/multiqc/multiqc_report.html",
        # Alignment QC
        expand(
            "{output_dir}/qc/flagstat/{sample}_flagstat.txt",
            output_dir=OUTPUT_DIR,
            sample=SAMPLES,
        ),
        expand(
            "{output_dir}/qc/idxstats/{sample}_idxstats.txt",
            output_dir=OUTPUT_DIR,
            sample=SAMPLES,
        ),
        # Insertion-site tables
        expand(
            "{output_dir}/insertions/{sample}_insertions.tsv",
            output_dir=OUTPUT_DIR,
            sample=SAMPLES,
        ),
        # Merged outputs
        f"{OUTPUT_DIR}/insertions/count_matrix.tsv",
        f"{OUTPUT_DIR}/insertions/rpm_matrix.tsv",
        f"{OUTPUT_DIR}/insertions/all_insertions.bed",
        f"{OUTPUT_DIR}/insertions/insertion_summary.tsv",
