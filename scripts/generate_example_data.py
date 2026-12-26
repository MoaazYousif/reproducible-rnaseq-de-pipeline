#!/usr/bin/env python3
"""Generate the small SYNTHETIC example dataset shipped with this repo.

The data are simulated from a negative-binomial model with a fixed seed:
200 synthetic genes (GENE001...GENE200), 8 synthetic samples
(4 control, 4 case, split across two batches), of which 30 genes are
truly differentially expressed. No real patient, cohort, or unpublished
data are used anywhere in this repository.

Regenerate with:  python scripts/generate_example_data.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261226
N_GENES = 200
N_DE_GENES = 30
SAMPLES = [f"CTRL{i}" for i in range(1, 5)] + [f"CASE{i}" for i in range(1, 5)]


def main() -> None:
    rng = np.random.default_rng(SEED)
    base_mean = rng.lognormal(mean=4.0, sigma=1.2, size=N_GENES)  # ~55 median
    dispersion = 0.15
    # Negative binomial via Gamma-Poisson mixture.
    size = 1.0 / dispersion

    fold_change = np.ones(N_GENES)
    de_idx = rng.choice(N_GENES, size=N_DE_GENES, replace=False)
    fold_change[de_idx] = rng.choice([0.25, 0.5, 2.0, 4.0], size=N_DE_GENES)

    counts = {}
    for sample in SAMPLES:
        is_case = sample.startswith("CASE")
        library_factor = rng.uniform(0.85, 1.15)
        mu = base_mean * library_factor * (fold_change if is_case else 1.0)
        lam = rng.gamma(shape=size, scale=mu / size)
        counts[sample] = rng.poisson(lam)

    frame = pd.DataFrame(counts)
    frame.insert(0, "gene_id", [f"GENE{i:03d}" for i in range(1, N_GENES + 1)])
    # A few all-zero / near-zero genes so the low-count filter has work to do.
    frame.loc[0, SAMPLES] = 0
    frame.loc[1, SAMPLES] = [0, 1, 0, 0, 1, 0, 0, 0]

    metadata = pd.DataFrame(
        {
            "sample_id": SAMPLES,
            "condition": ["control"] * 4 + ["case"] * 4,
            "batch": ["batch1", "batch1", "batch2", "batch2"] * 2,
        }
    )

    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(exist_ok=True)
    frame.to_csv(data_dir / "example_counts.csv", index=False)
    metadata.to_csv(data_dir / "example_metadata.csv", index=False)
    print(f"Wrote synthetic example data ({N_GENES} genes x {len(SAMPLES)} samples, "
          f"{N_DE_GENES} truly DE, seed={SEED}) to {data_dir}")


if __name__ == "__main__":
    main()
