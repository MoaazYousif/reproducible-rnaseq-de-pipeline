"""End-to-end tests of the Python CLI scripts on synthetic inputs."""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def run_script(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, *args], capture_output=True, text=True, cwd=ROOT
    )


def test_prepare_inputs_end_to_end(tmp_path, counts_csv, metadata_csv):
    outdir = tmp_path / "qc"
    result = run_script(
        "scripts/prepare_inputs.py",
        "--counts", counts_csv,
        "--metadata", metadata_csv,
        "--outdir", str(outdir),
    )
    assert result.returncode == 0, result.stderr
    for name in (
        "qc_summary.csv",
        "library_size_qc.svg",
        "aligned_metadata.csv",
        "filtered_counts.csv",
        "validation_report.md",
        "validation_report.json",
    ):
        assert (outdir / name).exists(), name
    report = json.loads((outdir / "validation_report.json").read_text())
    assert report["n_genes"] == 4
    assert report["group_sizes"] == {"case": 2, "control": 2}


def test_prepare_inputs_fails_on_mismatch(tmp_path, counts_csv, metadata_frame):
    metadata_frame.loc[0, "sample_id"] = "UNKNOWN"
    bad_metadata = tmp_path / "bad_metadata.csv"
    metadata_frame.to_csv(bad_metadata, index=False)
    result = run_script(
        "scripts/prepare_inputs.py",
        "--counts", counts_csv,
        "--metadata", str(bad_metadata),
        "--outdir", str(tmp_path / "qc"),
    )
    assert result.returncode == 1
    assert "INPUT VALIDATION FAILED" in result.stderr
    assert "UNKNOWN" in result.stderr


def test_make_report_without_de_says_so(tmp_path, counts_csv, metadata_csv):
    qc_dir = tmp_path / "qc"
    assert run_script(
        "scripts/prepare_inputs.py",
        "--counts", counts_csv,
        "--metadata", metadata_csv,
        "--outdir", str(qc_dir),
    ).returncode == 0
    report_path = tmp_path / "report.md"
    result = run_script(
        "scripts/make_report.py",
        "--qc-dir", str(qc_dir),
        "--de-dir", str(tmp_path / "de"),  # does not exist: DE not run
        "--output", str(report_path),
    )
    assert result.returncode == 0, result.stderr
    assert "not" in report_path.read_text()
    assert "no differential-expression" in report_path.read_text()


def test_make_report_with_de_results(tmp_path, counts_csv, metadata_csv):
    qc_dir = tmp_path / "qc"
    assert run_script(
        "scripts/prepare_inputs.py",
        "--counts", counts_csv,
        "--metadata", metadata_csv,
        "--outdir", str(qc_dir),
    ).returncode == 0
    de_dir = tmp_path / "de"
    de_dir.mkdir()
    pd.DataFrame(
        {
            "gene_id": ["G1", "G2", "G3"],
            "baseMean": [100.0, 5.0, 50.0],
            "log2FoldChange": [2.0, 0.1, -1.5],
            "padj": [0.001, 0.9, 0.01],
        }
    ).to_csv(de_dir / "deseq2_results.csv", index=False)
    report_path = tmp_path / "report.md"
    result = run_script(
        "scripts/make_report.py",
        "--qc-dir", str(qc_dir),
        "--de-dir", str(de_dir),
        "--output", str(report_path),
    )
    assert result.returncode == 0, result.stderr
    text = report_path.read_text()
    assert "Significant at padj < 0.05: 2 (1 up, 1 down)" in text
    assert "G1" in text


def test_example_data_is_synthetic_and_valid(tmp_path):
    """The shipped example must pass the pipeline's own validation."""
    outdir = tmp_path / "example_qc"
    result = run_script(
        "scripts/prepare_inputs.py",
        "--counts", "data/example_counts.csv",
        "--metadata", "data/example_metadata.csv",
        "--outdir", str(outdir),
    )
    assert result.returncode == 0, result.stderr
    report = json.loads((outdir / "validation_report.json").read_text())
    assert report["n_samples"] == 8
    assert report["group_sizes"] == {"case": 4, "control": 4}
