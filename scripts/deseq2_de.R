#!/usr/bin/env Rscript
# Differential-expression analysis with DESeq2.
#
# Usage:
#   Rscript scripts/deseq2_de.R \
#     --counts data/example_counts.csv \
#     --metadata results/qc/aligned_metadata.csv \
#     --outdir results/de \
#     --design "~ batch + condition" \
#     --contrast "condition,case,control" \
#     --alpha 0.05
#
# Inputs must already have passed scripts/prepare_inputs.py validation
# (raw integer counts; metadata aligned to the count-matrix columns).
# This script re-checks alignment defensively and stops rather than
# guessing if anything is inconsistent.
#
# Outputs in --outdir:
#   deseq2_results.csv     all genes: baseMean, log2FoldChange, lfcSE,
#                          stat, pvalue, padj (Benjamini-Hochberg)
#   significant_genes.csv  genes with padj < alpha
#   normalized_counts.csv  DESeq2 size-factor-normalised counts
#   size_factors.csv       per-sample size factors
#   volcano.svg, ma_plot.svg, pca.svg
#   session_info.txt       R / package versions for reproducibility
#
# Method notes:
#   * Design formula comes from config; the variable of interest should
#     be last so DESeq2's default handling matches the contrast.
#   * results() is called with alpha = --alpha so DESeq2's independent
#     filtering optimises the number of rejections at that FDR level.
#   * p-values are adjusted with Benjamini-Hochberg (pAdjustMethod="BH").
#   * Log2 fold changes are shrunk with apeglm when that package is
#     installed; otherwise unshrunk MLE estimates are reported and the
#     session info records which was used. Shrinkage affects the LFC
#     estimates (ranking/visualisation), not the p-values.

args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(args) {
  out <- list(alpha = "0.05", design = "~ condition",
              contrast = "condition,case,control")
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (i == length(args)) stop("Missing value for --", key)
    out[[key]] <- args[i + 1]
    i <- i + 2
  }
  out
}

opts <- parse_args(args)
for (required in c("counts", "metadata", "outdir")) {
  if (is.null(opts[[required]])) stop("Missing required --", required)
}
alpha <- as.numeric(opts$alpha)
if (is.na(alpha) || alpha <= 0 || alpha >= 1) stop("--alpha must be in (0, 1)")

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("Package 'DESeq2' is not installed. Create the conda environment ",
       "from environment.yml (bioconductor-deseq2) and re-run. ",
       "No results were produced.")
}
suppressPackageStartupMessages(library(DESeq2))

dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)

## ---- Load and align inputs -------------------------------------------------
counts_df <- read.csv(opts$counts, check.names = FALSE)
if (!"gene_id" %in% colnames(counts_df)) stop("Count matrix has no 'gene_id' column")
rownames(counts_df) <- counts_df$gene_id
counts_df$gene_id <- NULL
count_matrix <- as.matrix(counts_df)
storage.mode(count_matrix) <- "integer"

metadata <- read.csv(opts$metadata, stringsAsFactors = FALSE, check.names = FALSE)
if (!"sample_id" %in% colnames(metadata)) stop("Metadata has no 'sample_id' column")
if (!setequal(metadata$sample_id, colnames(count_matrix))) {
  stop("Sample mismatch between count matrix and metadata. ",
       "Run scripts/prepare_inputs.py first and use aligned_metadata.csv.")
}
metadata <- metadata[match(colnames(count_matrix), metadata$sample_id), ]
rownames(metadata) <- metadata$sample_id

## ---- Design ----------------------------------------------------------------
design <- as.formula(opts$design)
design_vars <- all.vars(design)
missing_vars <- setdiff(design_vars, colnames(metadata))
if (length(missing_vars) > 0) {
  stop("Design variable(s) not in metadata: ", paste(missing_vars, collapse = ", "))
}
for (v in design_vars) metadata[[v]] <- factor(metadata[[v]])

contrast_parts <- trimws(strsplit(opts$contrast, ",", fixed = TRUE)[[1]])
if (length(contrast_parts) != 3) {
  stop("--contrast must be 'variable,numerator,denominator', got: ", opts$contrast)
}
contrast_var <- contrast_parts[1]
if (!contrast_var %in% design_vars) {
  stop("Contrast variable '", contrast_var, "' is not in the design formula.")
}
for (level in contrast_parts[2:3]) {
  if (!level %in% levels(metadata[[contrast_var]])) {
    stop("Contrast level '", level, "' not found in metadata column '",
         contrast_var, "' (levels: ",
         paste(levels(metadata[[contrast_var]]), collapse = ", "), ")")
  }
}

## ---- Fit DESeq2 -------------------------------------------------------------
# Reference level = contrast denominator, as DESeq2 recommends, so the
# reported coefficient is numerator vs denominator.
metadata[[contrast_var]] <- relevel(metadata[[contrast_var]],
                                    ref = contrast_parts[3])
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = metadata,
                              design = design)
# Minimal pre-filter only (genes with zero counts everywhere carry no
# information); DESeq2's independent filtering handles the rest.
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds)

res <- results(dds, contrast = contrast_parts, alpha = alpha,
               pAdjustMethod = "BH")

shrinkage <- "none (unshrunk MLE log2 fold changes)"
if (requireNamespace("apeglm", quietly = TRUE)) {
  coef_name <- paste0(contrast_var, "_", contrast_parts[2], "_vs_", contrast_parts[3])
  if (coef_name %in% resultsNames(dds)) {
    res <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = res)
    shrinkage <- "apeglm"
  }
}

results_df <- data.frame(gene_id = rownames(res), as.data.frame(res),
                         row.names = NULL, check.names = FALSE)
results_df <- results_df[order(results_df$padj), ]
write.csv(results_df, file.path(opts$outdir, "deseq2_results.csv"),
          row.names = FALSE)

significant <- subset(results_df, !is.na(padj) & padj < alpha)
write.csv(significant, file.path(opts$outdir, "significant_genes.csv"),
          row.names = FALSE)

normalised <- data.frame(gene_id = rownames(dds),
                         as.data.frame(counts(dds, normalized = TRUE)),
                         row.names = NULL, check.names = FALSE)
write.csv(normalised, file.path(opts$outdir, "normalized_counts.csv"),
          row.names = FALSE)
write.csv(data.frame(sample_id = colnames(dds),
                     size_factor = sizeFactors(dds)),
          file.path(opts$outdir, "size_factors.csv"), row.names = FALSE)

## ---- Figures (SVG, base graphics: no extra plotting dependency) ------------
plot_df <- results_df[!is.na(results_df$pvalue), ]
is_sig <- !is.na(plot_df$padj) & plot_df$padj < alpha

svg(file.path(opts$outdir, "volcano.svg"), width = 7, height = 5.5)
plot(plot_df$log2FoldChange, -log10(plot_df$pvalue),
     pch = 16, cex = 0.6,
     col = ifelse(is_sig, "#B2182B", "grey60"),
     xlab = sprintf("log2 fold change (%s vs %s)",
                    contrast_parts[2], contrast_parts[3]),
     ylab = "-log10 p-value",
     main = sprintf("Volcano plot (red: padj < %g)", alpha))
abline(v = 0, lty = 2, col = "grey40")
dev.off()

svg(file.path(opts$outdir, "ma_plot.svg"), width = 7, height = 5.5)
plot(log10(plot_df$baseMean + 1), plot_df$log2FoldChange,
     pch = 16, cex = 0.6,
     col = ifelse(is_sig, "#B2182B", "grey60"),
     xlab = "log10 mean normalised count",
     ylab = "log2 fold change",
     main = sprintf("MA plot (red: padj < %g)", alpha))
abline(h = 0, lty = 2, col = "grey40")
dev.off()

# PCA on variance-stabilised counts; blind = TRUE so the transformation
# does not use the design (appropriate for sample-level QC). vst()
# subsamples nsub = 1000 genes to fit the dispersion trend and errors
# on smaller matrices, so use the direct transformation there.
vsd <- if (nrow(dds) < 1000) {
  varianceStabilizingTransformation(dds, blind = TRUE)
} else {
  vst(dds, blind = TRUE)
}
pca <- prcomp(t(assay(vsd)), scale. = FALSE)
variance_pct <- round(100 * summary(pca)$importance[2, 1:2], 1)
group <- metadata[[contrast_var]]
svg(file.path(opts$outdir, "pca.svg"), width = 7, height = 5.5)
plot(pca$x[, 1], pca$x[, 2], pch = 19,
     col = as.integer(group) + 1,
     xlab = sprintf("PC1 (%s%% variance)", variance_pct[1]),
     ylab = sprintf("PC2 (%s%% variance)", variance_pct[2]),
     main = "PCA of variance-stabilised counts")
text(pca$x[, 1], pca$x[, 2], labels = rownames(pca$x), pos = 3, cex = 0.7)
legend("topright", legend = levels(group),
       col = seq_along(levels(group)) + 1, pch = 19, bty = "n",
       title = contrast_var)
dev.off()

## ---- Provenance --------------------------------------------------------------
# Scrub machine-specific absolute paths (home / conda env prefix) from
# sessionInfo() so the file is safe to commit/share as provenance.
session_lines <- capture.output(print(sessionInfo()))
for (prefix in c(Sys.getenv("CONDA_PREFIX"), R.home(), path.expand("~"))) {
  if (nzchar(prefix)) {
    session_lines <- gsub(prefix, "<env>", session_lines, fixed = TRUE)
  }
}
sink(file.path(opts$outdir, "session_info.txt"))
cat("Design:", opts$design, "\n")
cat("Contrast:", opts$contrast, "\n")
cat("Alpha (FDR):", alpha, "\n")
cat("LFC shrinkage:", shrinkage, "\n\n")
cat(session_lines, sep = "\n")
cat("\n")
sink()

message(sprintf("DESeq2 done: %d genes tested, %d significant at padj < %g. ",
                sum(!is.na(results_df$padj)), nrow(significant), alpha),
        "Outputs in ", opts$outdir)
