import pandas as pd
import pytest

from rnaseq_qc import filter_low_counts, library_size_table, load_counts, plot_library_sizes


def test_library_size_table_values(counts_csv, metadata_frame):
    counts = load_counts(counts_csv)
    table = library_size_table(counts, metadata_frame)
    assert table["sample_id"].tolist() == ["S1", "S2", "S3", "S4"]
    assert table.loc[table["sample_id"] == "S1", "library_size"].iloc[0] == 155
    assert table.loc[table["sample_id"] == "S1", "detected_genes"].iloc[0] == 3
    assert table["condition"].tolist() == ["control", "control", "case", "case"]
    # CPM descriptor: genes at >= 1 CPM are a subset of detected genes.
    assert (table["genes_cpm_ge_1"] <= table["detected_genes"]).all()


def test_library_size_table_without_metadata(counts_csv):
    table = library_size_table(load_counts(counts_csv))
    assert "condition" not in table.columns
    assert len(table) == 4


def test_filter_low_counts(counts_csv):
    counts = load_counts(counts_csv)
    filtered, summary = filter_low_counts(counts, min_count=10, min_samples=3)
    # G2 (0,1,0,2) and G3 (5,3,200,180) fail; G1 and G4 pass.
    assert list(filtered.index) == ["G1", "G4"]
    assert summary == {
        "genes_total": 4,
        "genes_kept": 2,
        "genes_removed_low_count": 2,
        "min_count": 10,
        "min_samples": 3,
    }


def test_filter_low_counts_rejects_bad_parameters(counts_csv):
    with pytest.raises(ValueError):
        filter_low_counts(load_counts(counts_csv), min_count=-1)
    with pytest.raises(ValueError):
        filter_low_counts(load_counts(counts_csv), min_samples=0)


def test_plot_library_sizes_writes_svg(tmp_path, counts_csv, metadata_frame):
    table = library_size_table(load_counts(counts_csv), metadata_frame)
    output = tmp_path / "qc.svg"
    plot_library_sizes(table, str(output))
    text = output.read_text(encoding="utf-8")
    assert "<svg" in text
    assert "Library size" in text
