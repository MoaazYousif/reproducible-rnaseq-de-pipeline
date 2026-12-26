# Full pipeline image (Python QC + R/DESeq2 + FASTQ QC tools).
#   docker build -t rnaseq-de .
#   docker run --rm -v "$PWD/results:/work/results" rnaseq-de \
#       snakemake --cores 4
FROM condaforge/miniforge3:latest

WORKDIR /work

COPY environment.yml .
RUN mamba env create -f environment.yml && mamba clean -afy
ENV PATH=/opt/conda/envs/rnaseq-de/bin:$PATH

COPY . .

CMD ["snakemake", "--cores", "4"]
