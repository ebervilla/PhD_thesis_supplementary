##############################################################################
# rules/qc.smk  –  Quality-control rules
##############################################################################

# ── Raw-read QC ──────────────────────────────────────────────────────────────
rule fastqc_raw:
    """Run FastQC on the raw Read1 FASTQ."""
    input:
        fq = lambda wc: samples.loc[wc.sample, "read1"],
    output:
        html = "{output_dir}/qc/raw/{sample}_R1_fastqc.html",
        zip  = "{output_dir}/qc/raw/{sample}_R1_fastqc.zip",
    params:
        outdir = "{output_dir}/qc/raw",
    log:
        "{output_dir}/logs/fastqc_raw/{sample}.log",
    conda:
        "../envs/qc.yaml"
    threads: 2
    shell:
        """
        fastqc --threads {threads} \
               --outdir {params.outdir} \
               {input.fq} \
               2>{log}
        # Rename to predictable names
        base=$(basename {input.fq} .fastq.gz)
        base=$(basename $base .fq.gz)
        mv {params.outdir}/${{base}}_fastqc.html {output.html} 2>/dev/null || true
        mv {params.outdir}/${{base}}_fastqc.zip  {output.zip}  2>/dev/null || true
        """


# ── Post-trim QC ─────────────────────────────────────────────────────────────
rule fastqc_trimmed:
    """Run FastQC on the trimmed Read1 FASTQ."""
    input:
        fq = "{output_dir}/trimmed/{sample}_R1_trimmed.fastq.gz",
    output:
        html = "{output_dir}/qc/trimmed/{sample}_R1_trimmed_fastqc.html",
        zip  = "{output_dir}/qc/trimmed/{sample}_R1_trimmed_fastqc.zip",
    params:
        outdir = "{output_dir}/qc/trimmed",
    log:
        "{output_dir}/logs/fastqc_trimmed/{sample}.log",
    conda:
        "../envs/qc.yaml"
    threads: 2
    shell:
        "fastqc --threads {threads} --outdir {params.outdir} {input.fq} 2>{log}"


# ── MultiQC aggregate ─────────────────────────────────────────────────────────
rule multiqc:
    """Aggregate all QC reports with MultiQC."""
    input:
        raw_zips     = expand(
            "{output_dir}/qc/raw/{sample}_R1_fastqc.zip",
            output_dir=config["output_dir"],
            sample=samples.index,
        ),
        trimmed_zips = expand(
            "{output_dir}/qc/trimmed/{sample}_R1_trimmed_fastqc.zip",
            output_dir=config["output_dir"],
            sample=samples.index,
        ),
        trim_logs    = expand(
            "{output_dir}/logs/cutadapt/{sample}.json",
            output_dir=config["output_dir"],
            sample=samples.index,
        ),
    output:
        html = "{output_dir}/qc/multiqc/multiqc_report.html",
    params:
        indir  = "{output_dir}",
        outdir = "{output_dir}/qc/multiqc",
    log:
        "{output_dir}/logs/multiqc/multiqc.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc {params.indir} \
                --outdir {params.outdir} \
                --force \
                2>{log}
        """
