# Input validation & QC report

- Count matrix: `example_counts.csv` (200 genes x 8 samples)
- Metadata: `example_metadata.csv`
- Groups (`condition`): case = 4, control = 4
- Library size range: 22,151 - 33,146 counts
- Low-count pre-filter (>= 10 counts in >= 3 samples): kept 187 / 200 genes

## Checks passed

- gene IDs unique and present
- counts are non-negative integers (raw counts, not TPM/FPKM)
- metadata sample IDs unique, group column complete
- count-matrix samples match metadata samples exactly
- every group has >= 2 replicates

Per-sample detail: `qc_summary.csv`. Figure: `library_size_qc.svg`.
Note: the low-count filter above is a QC view. DESeq2 receives the
full validated matrix and applies its own independent filtering
when computing adjusted p-values.
