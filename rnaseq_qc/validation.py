"""Strict validation of a raw count matrix and its sample metadata.

The checks here run *before* any differential-expression model is fitted.
They exist because the most common RNA-seq analysis errors are mundane:
samples in the metadata that are not in the count matrix (or in a different
order), TPM/FPKM values passed off as raw counts, duplicated gene IDs, and
designs with a single replicate per group. Catching those here, with a
message that names the offending samples/genes, is cheaper than debugging
a model fit downstream.
"""

from __future__ import annotations

import pandas as pd


class ValidationError(ValueError):
    """Raised when an input file fails a validation check."""


def load_counts(path: str, gene_column: str = "gene_id") -> pd.DataFrame:
    """Load a raw count matrix (genes x samples) and validate its values.

    The CSV must have one row per gene, a ``gene_column`` identifier column,
    and one column per sample containing raw, non-negative, integer counts.
    Returns a DataFrame indexed by gene ID with integer count columns.
    """
    try:
        frame = pd.read_csv(path)
    except Exception as exc:  # unreadable / missing file
        raise ValidationError(f"Could not read count matrix '{path}': {exc}") from exc

    if gene_column not in frame.columns:
        raise ValidationError(
            f"Count matrix must contain a '{gene_column}' column; "
            f"found columns: {list(frame.columns)}"
        )
    sample_columns = [c for c in frame.columns if c != gene_column]
    if len(sample_columns) < 2:
        raise ValidationError(
            "Count matrix needs at least two sample columns; "
            f"found: {sample_columns}"
        )
    if frame[gene_column].isna().any():
        raise ValidationError(f"Count matrix has missing values in '{gene_column}'.")
    duplicated = frame.loc[frame[gene_column].duplicated(), gene_column].tolist()
    if duplicated:
        raise ValidationError(
            f"Count matrix has duplicated gene IDs, e.g. {duplicated[:5]}. "
            "Aggregate or disambiguate them before analysis."
        )

    counts = frame.set_index(gene_column)[sample_columns]
    numeric = counts.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().any().any():
        bad = numeric.columns[numeric.isna().any()].tolist()
        raise ValidationError(
            f"Count matrix contains non-numeric or missing values in sample(s): {bad}."
        )
    if (numeric < 0).any().any():
        raise ValidationError("Count matrix contains negative counts.")
    non_integer = (numeric % 1 != 0).any()
    if non_integer.any():
        bad = numeric.columns[non_integer].tolist()
        raise ValidationError(
            "Count matrix contains non-integer values in sample(s): "
            f"{bad}. DESeq2 requires raw integer counts, not TPM/FPKM or "
            "otherwise normalised values."
        )
    return numeric.astype(int)


def load_metadata(
    path: str,
    sample_column: str = "sample_id",
    required_columns: tuple[str, ...] = ("condition",),
) -> pd.DataFrame:
    """Load sample metadata and validate IDs and required columns."""
    try:
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    except Exception as exc:
        raise ValidationError(f"Could not read metadata '{path}': {exc}") from exc

    if sample_column not in frame.columns:
        raise ValidationError(
            f"Metadata must contain a '{sample_column}' column; "
            f"found columns: {list(frame.columns)}"
        )
    for column in required_columns:
        if column not in frame.columns:
            raise ValidationError(
                f"Metadata is missing required column '{column}'; "
                f"found columns: {list(frame.columns)}"
            )
    frame = frame.apply(lambda col: col.str.strip())
    if (frame[sample_column] == "").any():
        raise ValidationError(f"Metadata has empty values in '{sample_column}'.")
    duplicated = frame.loc[frame[sample_column].duplicated(), sample_column].tolist()
    if duplicated:
        raise ValidationError(f"Metadata has duplicated sample IDs: {duplicated}.")
    for column in required_columns:
        if (frame[column] == "").any():
            missing = frame.loc[frame[column] == "", sample_column].tolist()
            raise ValidationError(
                f"Metadata column '{column}' is empty for sample(s): {missing}."
            )
    return frame


def validate_matching_samples(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    sample_column: str = "sample_id",
) -> None:
    """Require the count-matrix samples and metadata samples to match exactly."""
    count_samples = set(counts.columns)
    metadata_samples = set(metadata[sample_column])
    only_counts = sorted(count_samples - metadata_samples)
    only_metadata = sorted(metadata_samples - count_samples)
    problems = []
    if only_counts:
        problems.append(f"in count matrix but not metadata: {only_counts}")
    if only_metadata:
        problems.append(f"in metadata but not count matrix: {only_metadata}")
    if problems:
        raise ValidationError(
            "Sample mismatch between count matrix and metadata ("
            + "; ".join(problems)
            + "). Fix the inputs; samples are never dropped silently."
        )


def align_metadata(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    sample_column: str = "sample_id",
) -> pd.DataFrame:
    """Return metadata rows ordered to match the count-matrix columns.

    Column/row order is a classic silent-error source in DESeq2 workflows,
    so alignment is explicit here and the aligned table is written to disk
    for inspection.
    """
    validate_matching_samples(counts, metadata, sample_column)
    aligned = metadata.set_index(sample_column).loc[list(counts.columns)]
    return aligned.reset_index()


def validate_design(
    metadata: pd.DataFrame,
    group_column: str = "condition",
    min_replicates: int = 2,
) -> dict[str, int]:
    """Check the grouping variable: >=2 levels, enough replicates per level."""
    if group_column not in metadata.columns:
        raise ValidationError(f"Metadata has no '{group_column}' column.")
    sizes = metadata[group_column].value_counts().to_dict()
    if len(sizes) < 2:
        raise ValidationError(
            f"Column '{group_column}' has only one level ({list(sizes)}); "
            "a differential-expression contrast needs at least two groups."
        )
    too_small = {g: n for g, n in sizes.items() if n < min_replicates}
    if too_small:
        raise ValidationError(
            f"Group(s) with fewer than {min_replicates} replicates: {too_small}. "
            "Dispersion cannot be estimated reliably without replicates."
        )
    return {str(k): int(v) for k, v in sizes.items()}
