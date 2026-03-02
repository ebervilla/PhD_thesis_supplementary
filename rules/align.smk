##############################################################################
# rules/align.smk  –  Genome alignment with Bowtie2
##############################################################################

# ── Build Bowtie2 index (only if not already present) ────────────────────────
rule bowtie2_build:
    """Build a Bowtie2 genome index from the reference FASTA."""
    input:
        fasta = config["genome"]["fasta"],
    output:
        # Bowtie2 creates 6 index files; we track the .1.bt2 as a sentinel.
        multiext(
            config["genome"]["bowtie2_index"],
            ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2",
            ".rev.1.bt2", ".rev.2.bt2",
        ),
    params:
        index_prefix = config["genome"]["bowtie2_index"],
    log:
        "resources/logs/bowtie2_build.log",
    conda:
        "../envs/align.yaml"
    threads: 4
    shell:
        "bowtie2-build --threads {threads} {input.fasta} {params.index_prefix} 2>{log}"


# ── Align Read1 to reference genome ──────────────────────────────────────────
rule bowtie2_align:
    """
    Align trimmed Read1 to the reference genome.

    Output is coordinate-sorted BAM, ready for downstream processing.
    Unmapped reads are discarded (--no-unal via config).
    """
    input:
        fq    = "{output_dir}/trimmed/{sample}_R1_trimmed.fastq.gz",
        index = multiext(
            config["genome"]["bowtie2_index"],
            ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2",
            ".rev.1.bt2", ".rev.2.bt2",
        ),
    output:
        bam = temp("{output_dir}/aligned/{sample}_raw.bam"),
    params:
        index_prefix = config["genome"]["bowtie2_index"],
        extra        = config["bowtie2"]["extra"],
    log:
        "{output_dir}/logs/bowtie2/{sample}.log",
    conda:
        "../envs/align.yaml"
    threads: config["threads"]["alignment"]
    shell:
        """
        bowtie2 \
            --threads {threads} \
            -x {params.index_prefix} \
            -U {input.fq} \
            {params.extra} \
            2>{log} \
        | samtools view -bS - \
        | samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """


# ── MAPQ filtering ────────────────────────────────────────────────────────────
rule filter_bam:
    """
    Filter alignments by:
      • Minimum MAPQ (removes multi-mappers and low-confidence alignments)
      • Remove secondary / supplementary alignments
    """
    input:
        bam = "{output_dir}/aligned/{sample}_raw.bam",
    output:
        bam = temp("{output_dir}/aligned/{sample}_filtered.bam"),
        bai = temp("{output_dir}/aligned/{sample}_filtered.bam.bai"),
    params:
        min_mapq = config["bowtie2"]["min_mapq"],
    log:
        "{output_dir}/logs/filter/{sample}.log",
    conda:
        "../envs/align.yaml"
    threads: config["threads"]["sorting"]
    shell:
        """
        samtools view \
            -b \
            -F 0x904 \
            -q {params.min_mapq} \
            --threads {threads} \
            {input.bam} \
        > {output.bam} \
        2>{log}
        samtools index {output.bam}
        """


# ── Mark / remove PCR duplicates ─────────────────────────────────────────────
rule mark_duplicates:
    """Mark (and optionally remove) PCR duplicates with samtools markdup."""
    input:
        bam = "{output_dir}/aligned/{sample}_filtered.bam",
        bai = "{output_dir}/aligned/{sample}_filtered.bam.bai",
    output:
        bam     = "{output_dir}/aligned/{sample}_dedup.bam",
        bai     = "{output_dir}/aligned/{sample}_dedup.bam.bai",
        metrics = "{output_dir}/logs/markdup/{sample}_markdup_metrics.txt",
    params:
        remove_flag = lambda wc: "-r" if config["dedup"]["remove_duplicates"] else "",
    log:
        "{output_dir}/logs/markdup/{sample}.log",
    conda:
        "../envs/align.yaml"
    threads: config["threads"]["dedup"]
    shell:
        """
        samtools collate -@ {threads} -O {input.bam} \
        | samtools fixmate -m - - \
        | samtools sort -@ {threads} - \
        | samtools markdup \
            {params.remove_flag} \
            --threads {threads} \
            --json \
            - {output.bam} \
            2>{output.metrics} \
        2>{log}
        samtools index {output.bam}
        """


# ── Alignment statistics ──────────────────────────────────────────────────────
rule samtools_flagstat:
    """Compute alignment statistics with samtools flagstat."""
    input:
        bam = "{output_dir}/aligned/{sample}_dedup.bam",
    output:
        txt = "{output_dir}/qc/flagstat/{sample}_flagstat.txt",
    log:
        "{output_dir}/logs/flagstat/{sample}.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools flagstat {input.bam} > {output.txt} 2>{log}"


rule samtools_idxstats:
    """Per-chromosome read counts."""
    input:
        bam = "{output_dir}/aligned/{sample}_dedup.bam",
        bai = "{output_dir}/aligned/{sample}_dedup.bam.bai",
    output:
        txt = "{output_dir}/qc/idxstats/{sample}_idxstats.txt",
    log:
        "{output_dir}/logs/idxstats/{sample}.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools idxstats {input.bam} > {output.txt} 2>{log}"
