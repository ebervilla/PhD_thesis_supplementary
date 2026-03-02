##############################################################################
# rules/trim.smk  –  Adapter / transposon-sequence trimming with Cutadapt
#
# Tn5 inserts its Mosaic End (ME) sequence at the 5' end of Read1.
# We trim the ME (and any downstream Illumina adapter) before alignment.
##############################################################################

rule cutadapt:
    """
    Trim the Tn5 ME sequence from the 5' end of Read1.

    Strategy
    --------
    -g  (5' adapter on read)   removes everything 5' of the ME, including the
        ME itself, leaving only the genomic insert.
    -a  (3' adapter on read)   removes the Illumina universal adapter that may
        be present on short inserts.
    --discard-untrimmed        optionally discard reads where the ME was not
        found (controlled via config).

    The JSON log is parsed by MultiQC for trimming statistics.
    """
    input:
        fq = lambda wc: samples.loc[wc.sample, "read1"],
    output:
        fq  = "{output_dir}/trimmed/{sample}_R1_trimmed.fastq.gz",
        log = "{output_dir}/logs/cutadapt/{sample}.json",
    params:
        me_seq     = config["transposon"]["me_sequence"],
        min_len    = config["transposon"]["min_length"],
        error_rate = config["transposon"]["error_rate"],
        overlap    = config["transposon"]["overlap"],
        # Illumina TruSeq Read1 universal adapter (trim if insert is short)
        illumina_r1_adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    log:
        stderr = "{output_dir}/logs/cutadapt/{sample}.log",
    conda:
        "../envs/trim.yaml"
    threads: config["threads"]["trimming"]
    shell:
        """
        cutadapt \
            --cores {threads} \
            -g {params.me_seq} \
            -a {params.illumina_r1_adapter} \
            --error-rate {params.error_rate} \
            --overlap {params.overlap} \
            --minimum-length {params.min_len} \
            --json {output.log} \
            -o {output.fq} \
            {input.fq} \
            2>{log.stderr}
        """
