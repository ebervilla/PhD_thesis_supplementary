# TnSeq Tn5 Analysis Pipeline – Read1

A Snakemake workflow for processing **Transposon Sequencing (TnSeq)** data
generated with the **Tn5** transposon system, focusing on **Read1** of
paired-end (or single-end) Illumina sequencing.

---

## Background

TnSeq couples high-density transposon mutagenesis with next-generation
sequencing to map transposon insertion sites across a bacterial genome and
quantify the fitness contribution of every gene under any growth condition.

**Tn5** inserts its **Mosaic End (ME)** sequence (`AGATGTGTATAAGAGACAG`) at
both ends of the transposon.  In a standard library preparation Read1 begins
with the ME sequence followed by the genomic DNA adjacent to the insertion
site.  This pipeline:

1. Trims the ME (and any residual Illumina adapter) from Read1.
2. Aligns trimmed reads to a reference genome with Bowtie2.
3. Identifies the 5′ coordinate of each aligned read as the insertion site.
4. Produces a per-sample insertion-site table, a merged count matrix, and an
   RPM-normalised matrix.

---

## Pipeline overview

```
Raw Read1 FASTQ
       │
       ▼
  [FastQC – raw]
       │
       ▼
  [Cutadapt]   ← remove Tn5 ME + Illumina adapter
       │
       ▼
  [FastQC – trimmed]
       │
       ▼
  [Bowtie2]    ← align to reference genome
       │
       ▼
  [MAPQ filter + remove secondary/supplementary]
       │
       ▼
  [samtools markdup]   ← mark / remove PCR duplicates
       │
       ▼
  [flagstat / idxstats]
       │
       ▼
  [identify_insertions.py]   ← 5′ coordinate per read → site counts
       │
       ▼
  [merge_count_matrix.py]    ← wide-format matrix across samples
       │
       ├─▶ [normalize_matrix.py]  → RPM matrix
       ├─▶ [insertions_to_bed.py] → BED file for genome browsers
       └─▶ [insertion_summary.py] → per-sample summary statistics
       │
       ▼
  [MultiQC]   ← aggregate QC report
```

---

## Repository structure

```
.
├── Snakefile                    # Main workflow entry point
├── config/
│   ├── config.yaml              # All pipeline parameters
│   └── samples.tsv              # Sample → FASTQ mapping
├── rules/
│   ├── qc.smk                   # FastQC + MultiQC rules
│   ├── trim.smk                 # Cutadapt trimming
│   ├── align.smk                # Bowtie2 alignment + filtering
│   └── count.smk                # Insertion-site counting
├── scripts/
│   ├── identify_insertions.py   # Per-sample insertion calling
│   ├── merge_count_matrix.py    # Merge per-sample tables
│   ├── normalize_matrix.py      # RPM normalisation
│   ├── insertions_to_bed.py     # Export BED for genome browser
│   └── insertion_summary.py     # Summary statistics
├── envs/
│   ├── pipeline.yaml            # Snakemake environment
│   ├── qc.yaml                  # FastQC / MultiQC
│   ├── trim.yaml                # Cutadapt
│   ├── align.yaml               # Bowtie2 / samtools
│   └── count.yaml               # pysam / pandas
└── results/                     # All outputs (created at runtime)
```

---

## Quick start

### 1. Install Snakemake

```bash
conda env create -f envs/pipeline.yaml
conda activate tnseq_pipeline
```

### 2. Prepare inputs

| File | Description |
|------|-------------|
| `config/samples.tsv` | Tab-separated table with columns `sample`, `read1`, and optionally `read2`. Paths to raw FASTQ files. |
| `resources/genome.fa` | Reference genome FASTA. |

Edit `config/config.yaml` to adjust paths, the ME sequence, MAPQ threshold,
deduplication settings, and thread counts.

### 3. Run the pipeline

**Dry run (check the workflow without executing):**

```bash
snakemake --use-conda -n
```

**Full run (local execution):**

```bash
snakemake --use-conda --cores 16
```

**HPC / SLURM execution:**

```bash
snakemake --use-conda \
          --executor slurm \
          --jobs 50 \
          --default-resources slurm_partition=short mem_mb=8000
```

---

## Configuration reference

All parameters are in `config/config.yaml`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `transposon.me_sequence` | `AGATGTGTATAAGAGACAG` | Tn5 Mosaic End sequence trimmed from 5′ of Read1 |
| `transposon.min_length` | `18` | Minimum read length after trimming (bp) |
| `transposon.error_rate` | `0.1` | Maximum adapter-matching error rate (0–1) |
| `transposon.overlap` | `10` | Minimum adapter overlap (bp) |
| `bowtie2.extra` | `--very-sensitive --no-unal` | Additional Bowtie2 flags |
| `bowtie2.min_mapq` | `20` | Minimum MAPQ to retain an alignment |
| `dedup.remove_duplicates` | `true` | Remove (`true`) or just mark (`false`) PCR duplicates |
| `counting.insertion_end` | `5prime` | Read end used to define insertion site |
| `counting.tsd_offset` | `0` | Coordinate shift for TSD centre (Tn5 TSD = 9 bp) |
| `counting.min_reads` | `1` | Minimum read depth to report a site |
| `counting.strand` | `both` | Strand filter: `both`, `forward`, or `reverse` |

---

## Output files

| Path | Description |
|------|-------------|
| `results/qc/raw/` | Raw-read FastQC reports |
| `results/qc/trimmed/` | Post-trim FastQC reports |
| `results/qc/flagstat/` | samtools flagstat per sample |
| `results/qc/idxstats/` | Per-chromosome read counts |
| `results/qc/multiqc/multiqc_report.html` | Aggregated QC report |
| `results/aligned/{sample}_dedup.bam` | Final deduplicated BAM |
| `results/insertions/{sample}_insertions.tsv` | Per-sample insertion table |
| `results/insertions/count_matrix.tsv` | Raw count matrix (all samples) |
| `results/insertions/rpm_matrix.tsv` | RPM-normalised count matrix |
| `results/insertions/all_insertions.bed` | BED6 file of all insertion sites |
| `results/insertions/insertion_summary.tsv` | Per-sample summary statistics |

### Insertion TSV columns

| Column | Description |
|--------|-------------|
| `chrom` | Chromosome / contig name |
| `start` | Insertion site start (0-based) |
| `end` | Insertion site end (= start + 1) |
| `sample` | Sample name |
| `strand` | Strand of the read (`+` or `-`) |
| `reads` | Raw read count at this site |
| `rpm` | Reads per million (within-sample) |

---

## Notes on Tn5 biology

* Tn5 generates a **9-bp target-site duplication (TSD)**.  By default this
  pipeline uses the unmodified 5′ read start as the insertion coordinate.
  Set `counting.tsd_offset` to `4` or `5` to shift to the TSD centre if your
  downstream analysis requires exact insertion points.
* The canonical ME sequence used for trimming is `AGATGTGTATAAGAGACAG`
  (19 bp).  Some Tn5 library protocols append extra bases before the ME;
  adjust `transposon.me_sequence` accordingly.
* If your library includes a unique molecular identifier (UMI) before the ME,
  pre-process reads with a UMI-extraction tool (e.g. `umi_tools extract`)
  before running this pipeline.

---

## Citation

If you use this pipeline please cite the relevant tools:

* **Snakemake**: Mölder *et al.*, F1000Research 2021
* **Cutadapt**: Martin, EMBnet.journal 2011
* **Bowtie2**: Langmead & Salzberg, Nature Methods 2012
* **samtools**: Danecek *et al.*, GigaScience 2021
* **FastQC**: Andrews, Babraham Institute 2010
* **MultiQC**: Ewels *et al.*, Bioinformatics 2016

---

## License

MIT
