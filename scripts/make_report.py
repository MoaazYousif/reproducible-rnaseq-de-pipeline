#!/usr/bin/env python3
"""Assemble a short Markdown report from QC (+ DE, if present) outputs.

Usage:
    python scripts/make_report.py --qc-dir results/qc \
        --de-dir results/de --output results/report.md

If the DE directory or its results table is absent, the report says so
explicitly instead of implying the DE step ran.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def markdown_table(frame: pd.DataFrame) -> str:
    """Render a DataFrame as a GitHub-flavoured Markdown table (no tabulate)."""
    header = "| " + " | ".join(str(c) for c in frame.columns) + " |"
    divider = "| " + " | ".join("---" for _ in frame.columns) + " |"
    rows = [
        "| " + " | ".join(
            f"{v:.4g}" if isinstance(v, float) else str(v) for v in row
        ) + " |"
        for row in frame.itertuples(index=False)
    ]
    return "\n".join([header, divider, *rows])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--qc-dir", required=True)
    parser.add_argument("--de-dir", default=None)
    parser.add_argument("--output", required=True)
    parser.add_argument("--alpha", type=float, default=0.05,
                        help="Adjusted p-value threshold for the DE summary")
    args = parser.parse_args()

    qc_dir = Path(args.qc_dir)
    validation = json.loads((qc_dir / "validation_report.json").read_text())
    qc_table = pd.read_csv(qc_dir / "qc_summary.csv")

    lines = [
        "# RNA-seq differential-expression report",
        "",
        "## Inputs & QC",
        "",
        f"- {validation['n_genes']} genes x {validation['n_samples']} samples; "
        f"groups: "
        + ", ".join(f"{g} = {n}" for g, n in sorted(validation["group_sizes"].items())),
        f"- Library sizes: {validation['library_size_min']:,} - "
        f"{validation['library_size_max']:,} counts",
        f"- Genes passing the low-count pre-filter: "
        f"{validation['low_count_filter']['genes_kept']} / {validation['n_genes']}",
        "",
        markdown_table(qc_table),
        "",
        "## Differential expression (DESeq2)",
        "",
    ]

    de_results = Path(args.de_dir) / "deseq2_results.csv" if args.de_dir else None
    if de_results is not None and de_results.exists():
        results = pd.read_csv(de_results)
        significant = results[results["padj"] < args.alpha].copy()
        up = int((significant["log2FoldChange"] > 0).sum())
        down = int((significant["log2FoldChange"] < 0).sum())
        lines += [
            f"- Genes tested: {results['padj'].notna().sum()} "
            f"(of {len(results)}; remainder removed by independent filtering "
            "or outlier handling)",
            f"- Significant at padj < {args.alpha}: {len(significant)} "
            f"({up} up, {down} down)",
            "",
            "Top genes by adjusted p-value:",
            "",
            markdown_table(
                significant.nsmallest(10, "padj")[
                    ["gene_id", "baseMean", "log2FoldChange", "padj"]
                ]
            ),
            "",
            "Full results: `de/deseq2_results.csv`; figures: "
            "`de/volcano.svg`, `de/ma_plot.svg`, `de/pca.svg`.",
        ]
    else:
        lines += [
            "DESeq2 results were **not** found, so no differential-expression",
            "conclusions are reported here. Run the DE step (see README,",
            "'Mode A') and regenerate this report.",
        ]
    lines.append("")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
