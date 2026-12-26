#!/usr/bin/env python3
"""Validate a count matrix + metadata and write QC outputs.

Usage:
    python scripts/prepare_inputs.py \
        --counts data/example_counts.csv \
        --metadata data/example_metadata.csv \
        --outdir results/qc

Outputs in --outdir:
    qc_summary.csv          per-sample library size / detection / CPM QC
    library_size_qc.svg     library size + detected genes figure
    aligned_metadata.csv    metadata reordered to match count columns
    filtered_counts.csv     counts after the low-count pre-filter (QC view)
    validation_report.md    human-readable summary of every check
    validation_report.json  machine-readable summary (for the report step)

Exits non-zero with a specific message if any input check fails; samples
are never dropped or renamed silently.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from rnaseq_qc import (  # noqa: E402
    ValidationError,
    align_metadata,
    filter_low_counts,
    library_size_table,
    load_counts,
    load_metadata,
    plot_library_sizes,
    validate_design,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--counts", required=True, help="Raw count matrix CSV (genes x samples)")
    parser.add_argument("--metadata", required=True, help="Sample metadata CSV")
    parser.add_argument("--outdir", required=True, help="Output directory for QC results")
    parser.add_argument("--gene-column", default="gene_id")
    parser.add_argument("--sample-column", default="sample_id")
    parser.add_argument("--group-column", default="condition")
    parser.add_argument("--min-count", type=int, default=10,
                        help="Low-count filter: minimum count (default 10)")
    parser.add_argument("--min-samples", type=int, default=3,
                        help="Low-count filter: in at least this many samples (default 3)")
    parser.add_argument("--min-replicates", type=int, default=2,
                        help="Minimum replicates required per group (default 2)")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    try:
        counts = load_counts(args.counts, gene_column=args.gene_column)
        metadata = load_metadata(
            args.metadata,
            sample_column=args.sample_column,
            required_columns=(args.group_column,),
        )
        aligned = align_metadata(counts, metadata, sample_column=args.sample_column)
        group_sizes = validate_design(
            aligned, group_column=args.group_column,
            min_replicates=args.min_replicates,
        )
    except ValidationError as exc:
        print(f"INPUT VALIDATION FAILED: {exc}", file=sys.stderr)
        return 1

    qc_table = library_size_table(
        counts, aligned,
        sample_column=args.sample_column, group_column=args.group_column,
    )
    filtered, filter_summary = filter_low_counts(
        counts, min_count=args.min_count, min_samples=args.min_samples
    )

    qc_table.to_csv(outdir / "qc_summary.csv", index=False)
    aligned.to_csv(outdir / "aligned_metadata.csv", index=False)
    filtered.reset_index().to_csv(outdir / "filtered_counts.csv", index=False)
    plot_library_sizes(qc_table, str(outdir / "library_size_qc.svg"),
                       group_column=args.group_column)

    report = {
        "counts_file": Path(args.counts).name,
        "metadata_file": Path(args.metadata).name,
        "n_genes": int(counts.shape[0]),
        "n_samples": int(counts.shape[1]),
        "group_column": args.group_column,
        "group_sizes": group_sizes,
        "library_size_min": int(qc_table["library_size"].min()),
        "library_size_max": int(qc_table["library_size"].max()),
        "low_count_filter": filter_summary,
        "checks_passed": [
            "gene IDs unique and present",
            "counts are non-negative integers (raw counts, not TPM/FPKM)",
            "metadata sample IDs unique, group column complete",
            "count-matrix samples match metadata samples exactly",
            f"every group has >= {args.min_replicates} replicates",
        ],
    }
    (outdir / "validation_report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "# Input validation & QC report",
        "",
        f"- Count matrix: `{report['counts_file']}` "
        f"({report['n_genes']} genes x {report['n_samples']} samples)",
        f"- Metadata: `{report['metadata_file']}`",
        f"- Groups (`{args.group_column}`): "
        + ", ".join(f"{g} = {n}" for g, n in sorted(group_sizes.items())),
        f"- Library size range: {report['library_size_min']:,} - "
        f"{report['library_size_max']:,} counts",
        f"- Low-count pre-filter (>= {args.min_count} counts in "
        f">= {args.min_samples} samples): kept "
        f"{filter_summary['genes_kept']} / {filter_summary['genes_total']} genes",
        "",
        "## Checks passed",
        "",
        *[f"- {check}" for check in report["checks_passed"]],
        "",
        "Per-sample detail: `qc_summary.csv`. Figure: `library_size_qc.svg`.",
        "Note: the low-count filter above is a QC view. DESeq2 receives the",
        "full validated matrix and applies its own independent filtering",
        "when computing adjusted p-values.",
        "",
    ]
    (outdir / "validation_report.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"Validation passed: {report['n_genes']} genes x {report['n_samples']} samples; "
          f"groups {group_sizes}; QC outputs in {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
