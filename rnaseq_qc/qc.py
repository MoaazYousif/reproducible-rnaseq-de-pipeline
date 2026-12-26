"""Library-size / detection QC and low-count filtering summaries."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # headless: no display needed on servers/CI
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402


def library_size_table(
    counts: pd.DataFrame,
    metadata: pd.DataFrame | None = None,
    sample_column: str = "sample_id",
    group_column: str = "condition",
) -> pd.DataFrame:
    """Per-sample QC: library size, detected genes, and CPM summaries.

    CPM (counts per million) is reported only as a QC descriptor here.
    It is never fed to the DE model, which works on raw counts.
    """
    library_size = counts.sum(axis=0)
    cpm = counts.div(library_size, axis=1) * 1e6
    table = pd.DataFrame(
        {
            "sample_id": counts.columns,
            "library_size": library_size.to_numpy(),
            "detected_genes": (counts > 0).sum(axis=0).to_numpy(),
            "genes_cpm_ge_1": (cpm >= 1).sum(axis=0).to_numpy(),
            "median_cpm_detected": cpm.where(counts > 0).median(axis=0).to_numpy(),
            "zero_count_fraction": (counts == 0).mean(axis=0).to_numpy(),
        }
    )
    if metadata is not None and group_column in metadata.columns:
        groups = metadata.set_index(sample_column)[group_column]
        table.insert(1, group_column, [groups[s] for s in table["sample_id"]])
    return table


def filter_low_counts(
    counts: pd.DataFrame, min_count: int = 10, min_samples: int = 3
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Keep genes with at least ``min_count`` counts in >= ``min_samples``.

    This is a transparent pre-filter for reporting/QC. DESeq2 additionally
    applies its own independent filtering when computing adjusted p-values,
    so the R step receives the full (validated) matrix by default.
    """
    if min_count < 0 or min_samples < 1:
        raise ValueError("min_count must be >= 0 and min_samples >= 1.")
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    summary = {
        "genes_total": int(counts.shape[0]),
        "genes_kept": int(keep.sum()),
        "genes_removed_low_count": int((~keep).sum()),
        "min_count": int(min_count),
        "min_samples": int(min_samples),
    }
    return counts.loc[keep], summary


def plot_library_sizes(
    qc_table: pd.DataFrame, output_path: str, group_column: str = "condition"
) -> str:
    """Two-panel SVG: library size and detected genes per sample.

    SVG (text) is used deliberately so figures diff cleanly in git and
    scale for manuscripts/slides. Samples are coloured by group when the
    grouping column is present.
    """
    samples = qc_table["sample_id"].tolist()
    if group_column in qc_table.columns:
        levels = sorted(qc_table[group_column].unique())
        palette = plt.get_cmap("tab10")
        colour = {level: palette(i % 10) for i, level in enumerate(levels)}
        colours = [colour[g] for g in qc_table[group_column]]
    else:
        levels, colours = [], ["#4C72B0"] * len(samples)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].bar(samples, qc_table["library_size"], color=colours)
    axes[0].set_ylabel("Library size (total counts)")
    axes[0].set_title("Library size per sample")
    axes[1].bar(samples, qc_table["detected_genes"], color=colours)
    axes[1].set_ylabel("Detected genes (count > 0)")
    axes[1].set_title("Detected genes per sample")
    for ax in axes:
        ax.tick_params(axis="x", rotation=45)
        for label in ax.get_xticklabels():
            label.set_ha("right")
        ax.spines[["top", "right"]].set_visible(False)
    if levels:
        handles = [
            plt.Rectangle((0, 0), 1, 1, color=colour[level]) for level in levels
        ]
        fig.legend(handles, levels, title=group_column, loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(output_path, format="svg")
    plt.close(fig)
    return output_path
