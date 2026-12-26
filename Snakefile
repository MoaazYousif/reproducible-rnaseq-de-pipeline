"""Reproducible RNA-seq differential-expression workflow.

Mode A (default, mode: counts in config/config.yaml):
    raw count matrix + metadata
      -> input validation & QC (Python)
      -> DESeq2 differential expression (R)
      -> Markdown report

Mode B (mode: fastq):
    additionally runs FASTQ QC/trimming first:
      FastQC (raw) -> fastp (trim) -> FastQC (trimmed) -> MultiQC
    Mode B requires fastqc, fastp and multiqc on PATH (see
    environment.yml). It does NOT align or quantify reads: producing
    the count matrix (e.g. with STAR + featureCounts, or Salmon) is
    deliberately out of scope and must be done before Mode A inputs
    exist. The DE steps in Mode B therefore still read the count
    matrix named in the config.

Run from the project root:
    snakemake --cores 4            # full workflow for the configured mode
    snakemake --cores 1 qc         # validation + QC only (no R needed)
    snakemake -n                   # dry run: show what would execute
"""

import csv
from pathlib import Path

configfile: "config/config.yaml"

OUT = config["outdir"]
MODE = config.get("mode", "counts")

QC_OUTPUTS = [
    f"{OUT}/qc/qc_summary.csv",
    f"{OUT}/qc/library_size_qc.svg",
    f"{OUT}/qc/aligned_metadata.csv",
    f"{OUT}/qc/filtered_counts.csv",
    f"{OUT}/qc/validation_report.md",
    f"{OUT}/qc/validation_report.json",
]
DE_OUTPUTS = [
    f"{OUT}/de/deseq2_results.csv",
    f"{OUT}/de/significant_genes.csv",
    f"{OUT}/de/normalized_counts.csv",
    f"{OUT}/de/size_factors.csv",
    f"{OUT}/de/volcano.svg",
    f"{OUT}/de/ma_plot.svg",
    f"{OUT}/de/pca.svg",
    f"{OUT}/de/session_info.txt",
]

# ---- Mode B sample sheet (only read when mode == "fastq") -------------------
FASTQ = {}
if MODE == "fastq":
    with open(config["fastq_samples"], newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            FASTQ[row["sample_id"]] = row
    if not FASTQ:
        raise ValueError(f"No samples found in {config['fastq_samples']}")

FASTQ_QC_OUTPUTS = (
    [f"{OUT}/fastq_qc/multiqc/multiqc_report.html"] if MODE == "fastq" else []
)


rule all:
    input:
        QC_OUTPUTS,
        DE_OUTPUTS,
        f"{OUT}/report.md",
        FASTQ_QC_OUTPUTS,


rule qc:
    """Validation + QC only; needs Python, not R/DESeq2."""
    input:
        QC_OUTPUTS,


rule validate_and_qc:
    input:
        counts=config["counts"],
        metadata=config["metadata"],
        script="scripts/prepare_inputs.py",
    output:
        QC_OUTPUTS,
    params:
        outdir=f"{OUT}/qc",
        sample_column=config["sample_column"],
        group_column=config["group_column"],
        min_count=config["min_count"],
        min_samples=config["min_samples"],
        min_replicates=config["min_replicates"],
    log:
        f"{OUT}/logs/validate_and_qc.log",
    shell:
        """
        mkdir -p $(dirname {log})
        python {input.script} \
            --counts {input.counts} \
            --metadata {input.metadata} \
            --outdir {params.outdir} \
            --sample-column {params.sample_column} \
            --group-column {params.group_column} \
            --min-count {params.min_count} \
            --min-samples {params.min_samples} \
            --min-replicates {params.min_replicates} \
            > {log} 2>&1
        """


rule deseq2:
    """DESeq2 DE analysis. Requires R with DESeq2 (environment.yml)."""
    input:
        counts=config["counts"],
        metadata=f"{OUT}/qc/aligned_metadata.csv",
        script="scripts/deseq2_de.R",
    output:
        DE_OUTPUTS,
    params:
        outdir=f"{OUT}/de",
        design=config["design"],
        contrast=config["contrast"],
        alpha=config["alpha"],
    log:
        f"{OUT}/logs/deseq2.log",
    shell:
        """
        mkdir -p $(dirname {log})
        Rscript {input.script} \
            --counts {input.counts} \
            --metadata {input.metadata} \
            --outdir {params.outdir} \
            --design "{params.design}" \
            --contrast "{params.contrast}" \
            --alpha {params.alpha} \
            > {log} 2>&1
        """


rule report:
    input:
        qc=f"{OUT}/qc/validation_report.json",
        de=f"{OUT}/de/deseq2_results.csv",
        script="scripts/make_report.py",
    output:
        f"{OUT}/report.md",
    params:
        qc_dir=f"{OUT}/qc",
        de_dir=f"{OUT}/de",
        alpha=config["alpha"],
    log:
        f"{OUT}/logs/report.log",
    shell:
        """
        mkdir -p $(dirname {log})
        python {input.script} \
            --qc-dir {params.qc_dir} \
            --de-dir {params.de_dir} \
            --output {output} \
            --alpha {params.alpha} \
            > {log} 2>&1
        """


# ---- Mode B: FASTQ QC / trimming (requires fastqc, fastp, multiqc) ----------
# These rules are only reachable when mode: fastq. They perform QC and
# adapter/quality trimming; they do not produce a count matrix.

if MODE == "fastq":

    def raw_fastqs(wildcards):
        row = FASTQ[wildcards.sample]
        files = [row["fastq_r1"]]
        if row.get("fastq_r2"):
            files.append(row["fastq_r2"])
        return files

    rule fastqc_raw:
        input:
            raw_fastqs,
        output:
            directory(f"{OUT}/fastq_qc/fastqc_raw/{{sample}}"),
        log:
            f"{OUT}/logs/fastqc_raw_{{sample}}.log",
        shell:
            """
            mkdir -p {output} $(dirname {log})
            fastqc --outdir {output} {input} > {log} 2>&1
            """

    rule fastp_trim:
        input:
            raw_fastqs,
        output:
            r1=f"{OUT}/fastq_qc/trimmed/{{sample}}_R1.fastq.gz",
            r2=f"{OUT}/fastq_qc/trimmed/{{sample}}_R2.fastq.gz",
            html=f"{OUT}/fastq_qc/fastp/{{sample}}.html",
            json=f"{OUT}/fastq_qc/fastp/{{sample}}.json",
        threads: config.get("threads", 4)
        log:
            f"{OUT}/logs/fastp_{{sample}}.log",
        shell:
            """
            mkdir -p $(dirname {output.r1}) $(dirname {output.html}) $(dirname {log})
            if [ "$(echo {input} | wc -w)" -eq 2 ]; then
                fastp --in1 {input[0]} --in2 {input[1]} \
                      --out1 {output.r1} --out2 {output.r2} \
                      --html {output.html} --json {output.json} \
                      --thread {threads} > {log} 2>&1
            else
                fastp --in1 {input[0]} --out1 {output.r1} \
                      --html {output.html} --json {output.json} \
                      --thread {threads} > {log} 2>&1
                # Single-end: create the declared R2 output as an empty
                # placeholder so downstream rules stay uniform. It is
                # NOT trimmed data and must not be used as such.
                : > {output.r2}
            fi
            """

    rule fastqc_trimmed:
        input:
            r1=f"{OUT}/fastq_qc/trimmed/{{sample}}_R1.fastq.gz",
            r2=f"{OUT}/fastq_qc/trimmed/{{sample}}_R2.fastq.gz",
        output:
            directory(f"{OUT}/fastq_qc/fastqc_trimmed/{{sample}}"),
        log:
            f"{OUT}/logs/fastqc_trimmed_{{sample}}.log",
        shell:
            """
            mkdir -p {output} $(dirname {log})
            # Skip the empty single-end R2 placeholder (see fastp_trim).
            files="{input.r1}"
            if [ -s {input.r2} ]; then files="$files {input.r2}"; fi
            fastqc --outdir {output} $files > {log} 2>&1
            """

    rule multiqc:
        input:
            expand(f"{OUT}/fastq_qc/fastqc_raw/{{sample}}", sample=FASTQ),
            expand(f"{OUT}/fastq_qc/fastqc_trimmed/{{sample}}", sample=FASTQ),
            expand(f"{OUT}/fastq_qc/fastp/{{sample}}.json", sample=FASTQ),
        output:
            f"{OUT}/fastq_qc/multiqc/multiqc_report.html",
        params:
            outdir=f"{OUT}/fastq_qc/multiqc",
            scan_dir=f"{OUT}/fastq_qc",
        log:
            f"{OUT}/logs/multiqc.log",
        shell:
            """
            mkdir -p {params.outdir} $(dirname {log})
            multiqc {params.scan_dir} --outdir {params.outdir} \
                --force > {log} 2>&1
            """
