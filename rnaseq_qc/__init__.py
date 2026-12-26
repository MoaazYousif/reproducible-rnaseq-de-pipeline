"""Input validation and QC utilities for the reproducible RNA-seq DE pipeline."""

from .validation import (
    ValidationError,
    align_metadata,
    load_counts,
    load_metadata,
    validate_design,
    validate_matching_samples,
)
from .qc import filter_low_counts, library_size_table, plot_library_sizes

__all__ = [
    "ValidationError",
    "align_metadata",
    "load_counts",
    "load_metadata",
    "validate_design",
    "validate_matching_samples",
    "filter_low_counts",
    "library_size_table",
    "plot_library_sizes",
]

__version__ = "0.1.0"
