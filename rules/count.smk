##############################################################################
# rules/count.smk  –  Transposon insertion-site identification and counting
##############################################################################

# ── Per-sample insertion-site table ──────────────────────────────────────────
rule identify_insertions:
    """
    Call transposon insertion sites from aligned Read1 BAM.

    The Python script extracts the 5' coordinate of each aligned read
    (adjusting for strand), applies the TSD offset, and counts unique
    read-start positions per genomic location.

    Output columns (TSV, zero-based half-open BED-like coordinates):
        chrom  start  end  sample  strand  reads  rpm
    """
    input:
        bam = "{output_dir}/aligned/{sample}_dedup.bam",
        bai = "{output_dir}/aligned/{sample}_dedup.bam.bai",
    output:
        tsv = "{output_dir}/insertions/{sample}_insertions.tsv",
    params:
        insertion_end = config["counting"]["insertion_end"],
        tsd_offset    = config["counting"]["tsd_offset"],
        min_reads     = config["counting"]["min_reads"],
        strand        = config["counting"]["strand"],
        sample_name   = "{sample}",
    log:
        "{output_dir}/logs/insertions/{sample}.log",
    conda:
        "../envs/count.yaml"
    script:
        "../scripts/identify_insertions.py"


# ── Merge all samples into one count matrix ───────────────────────────────────
rule merge_count_matrix:
    """
    Merge per-sample insertion tables into a single wide-format count matrix.

    Rows   = insertion sites (chrom, start, end, strand)
    Columns = samples (raw read counts)
    Missing values are filled with 0.
    """
    input:
        tsvs = expand(
            "{output_dir}/insertions/{sample}_insertions.tsv",
            output_dir=config["output_dir"],
            sample=samples.index,
        ),
    output:
        matrix = "{output_dir}/insertions/count_matrix.tsv",
    log:
        "{output_dir}/logs/insertions/merge_matrix.log",
    conda:
        "../envs/count.yaml"
    script:
        "../scripts/merge_count_matrix.py"


# ── Normalised (RPM) matrix ───────────────────────────────────────────────────
rule normalize_matrix:
    """
    Produce a reads-per-million (RPM) normalised count matrix.
    """
    input:
        matrix = "{output_dir}/insertions/count_matrix.tsv",
    output:
        rpm = "{output_dir}/insertions/rpm_matrix.tsv",
    log:
        "{output_dir}/logs/insertions/normalize.log",
    conda:
        "../envs/count.yaml"
    script:
        "../scripts/normalize_matrix.py"


# ── BED file of insertion sites ───────────────────────────────────────────────
rule insertions_to_bed:
    """
    Convert the merged count matrix to a BED file for genome-browser viewing.
    Score column = total reads across all samples (capped at 1000 for BED spec).
    """
    input:
        matrix = "{output_dir}/insertions/count_matrix.tsv",
    output:
        bed = "{output_dir}/insertions/all_insertions.bed",
    log:
        "{output_dir}/logs/insertions/to_bed.log",
    conda:
        "../envs/count.yaml"
    script:
        "../scripts/insertions_to_bed.py"


# ── Summary statistics ────────────────────────────────────────────────────────
rule insertion_summary:
    """
    Calculate per-sample insertion statistics:
      - Total insertion sites detected
      - Total reads at insertion sites
      - Median reads per site
      - Fraction of genome covered
    """
    input:
        tsvs = expand(
            "{output_dir}/insertions/{sample}_insertions.tsv",
            output_dir=config["output_dir"],
            sample=samples.index,
        ),
        genome_fai = config["genome"]["fasta"] + ".fai",
    output:
        summary = "{output_dir}/insertions/insertion_summary.tsv",
    log:
        "{output_dir}/logs/insertions/summary.log",
    conda:
        "../envs/count.yaml"
    script:
        "../scripts/insertion_summary.py"
