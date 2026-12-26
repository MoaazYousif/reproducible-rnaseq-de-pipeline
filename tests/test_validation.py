import pandas as pd
import pytest

from rnaseq_qc import (
    ValidationError,
    align_metadata,
    load_counts,
    load_metadata,
    validate_design,
    validate_matching_samples,
)


def test_load_counts_happy_path(counts_csv):
    counts = load_counts(counts_csv)
    assert list(counts.index) == ["G1", "G2", "G3", "G4"]
    assert list(counts.columns) == ["S1", "S2", "S3", "S4"]
    assert counts.loc["G1", "S1"] == 100
    assert all(str(dtype).startswith("int") for dtype in counts.dtypes)


def test_load_counts_rejects_non_integer(tmp_path, counts_frame):
    counts_frame["S1"] = [10.5, 0.0, 5.0, 50.0]  # e.g. TPM passed as counts
    path = tmp_path / "counts.csv"
    counts_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="non-integer"):
        load_counts(str(path))


def test_load_counts_rejects_negative(tmp_path, counts_frame):
    counts_frame.loc[0, "S2"] = -3
    path = tmp_path / "counts.csv"
    counts_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="negative"):
        load_counts(str(path))


def test_load_counts_rejects_duplicate_genes(tmp_path, counts_frame):
    counts_frame.loc[1, "gene_id"] = "G1"
    path = tmp_path / "counts.csv"
    counts_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="duplicated gene"):
        load_counts(str(path))


def test_load_counts_rejects_missing_gene_column(tmp_path, counts_frame):
    path = tmp_path / "counts.csv"
    counts_frame.rename(columns={"gene_id": "gene"}).to_csv(path, index=False)
    with pytest.raises(ValidationError, match="gene_id"):
        load_counts(str(path))


def test_load_counts_rejects_missing_values(tmp_path, counts_frame):
    counts_frame.loc[0, "S1"] = None
    path = tmp_path / "counts.csv"
    counts_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="non-numeric or missing"):
        load_counts(str(path))


def test_load_metadata_happy_path(metadata_csv):
    metadata = load_metadata(metadata_csv)
    assert metadata["sample_id"].tolist() == ["S1", "S2", "S3", "S4"]


def test_load_metadata_rejects_duplicate_samples(tmp_path, metadata_frame):
    metadata_frame.loc[1, "sample_id"] = "S1"
    path = tmp_path / "metadata.csv"
    metadata_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="duplicated sample"):
        load_metadata(str(path))


def test_load_metadata_rejects_missing_group(tmp_path, metadata_frame):
    path = tmp_path / "metadata.csv"
    metadata_frame.drop(columns=["condition"]).to_csv(path, index=False)
    with pytest.raises(ValidationError, match="condition"):
        load_metadata(str(path))


def test_load_metadata_rejects_empty_group_value(tmp_path, metadata_frame):
    metadata_frame.loc[0, "condition"] = ""
    path = tmp_path / "metadata.csv"
    metadata_frame.to_csv(path, index=False)
    with pytest.raises(ValidationError, match="empty"):
        load_metadata(str(path))


def test_sample_mismatch_names_offenders(counts_csv, metadata_frame):
    counts = load_counts(counts_csv)
    metadata_frame.loc[3, "sample_id"] = "S99"
    with pytest.raises(ValidationError) as excinfo:
        validate_matching_samples(counts, metadata_frame)
    message = str(excinfo.value)
    assert "S4" in message and "S99" in message


def test_align_metadata_reorders_rows(counts_csv, metadata_frame):
    counts = load_counts(counts_csv)
    shuffled = metadata_frame.iloc[[2, 0, 3, 1]].reset_index(drop=True)
    aligned = align_metadata(counts, shuffled)
    assert aligned["sample_id"].tolist() == ["S1", "S2", "S3", "S4"]
    assert aligned["condition"].tolist() == ["control", "control", "case", "case"]


def test_validate_design_returns_group_sizes(metadata_frame):
    assert validate_design(metadata_frame) == {"control": 2, "case": 2}


def test_validate_design_rejects_single_level(metadata_frame):
    metadata_frame["condition"] = "control"
    with pytest.raises(ValidationError, match="only one level"):
        validate_design(metadata_frame)


def test_validate_design_rejects_single_replicate(metadata_frame):
    metadata_frame.loc[3, "condition"] = "rare"
    with pytest.raises(ValidationError, match="fewer than 2 replicates"):
        validate_design(metadata_frame)
