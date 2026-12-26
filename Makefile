PYTHON ?= python3

.PHONY: help test example qc de report clean

help:
	@echo "Targets:"
	@echo "  make test     Run the Python test suite (pytest)"
	@echo "  make example  Run validation + QC + report on the synthetic example"
	@echo "                (Python only; DESeq2 step is reported as not run)"
	@echo "  make qc       Snakemake: validation + QC only"
	@echo "  make de       Snakemake: full workflow incl. DESeq2 (needs R/DESeq2)"
	@echo "  make clean    Remove generated results/"

test:
	$(PYTHON) -m pytest tests/ -q

example:
	$(PYTHON) scripts/prepare_inputs.py \
		--counts data/example_counts.csv \
		--metadata data/example_metadata.csv \
		--outdir results/qc
	$(PYTHON) scripts/make_report.py \
		--qc-dir results/qc \
		--de-dir results/de \
		--output results/report.md
	@echo "Example QC outputs in results/qc, report in results/report.md"

qc:
	snakemake --cores 1 qc

de:
	snakemake --cores 4

clean:
	rm -rf results .snakemake
