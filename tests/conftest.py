import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))


@pytest.fixture()
def counts_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "gene_id": ["G1", "G2", "G3", "G4"],
            "S1": [100, 0, 5, 50],
            "S2": [120, 1, 3, 60],
            "S3": [90, 0, 200, 55],
            "S4": [110, 2, 180, 65],
        }
    )


@pytest.fixture()
def metadata_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["S1", "S2", "S3", "S4"],
            "condition": ["control", "control", "case", "case"],
            "batch": ["b1", "b2", "b1", "b2"],
        }
    )


@pytest.fixture()
def counts_csv(tmp_path, counts_frame) -> str:
    path = tmp_path / "counts.csv"
    counts_frame.to_csv(path, index=False)
    return str(path)


@pytest.fixture()
def metadata_csv(tmp_path, metadata_frame) -> str:
    path = tmp_path / "metadata.csv"
    metadata_frame.to_csv(path, index=False)
    return str(path)
