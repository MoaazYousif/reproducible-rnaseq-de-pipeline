# RNA-seq differential-expression report

## Inputs & QC

- 200 genes x 8 samples; groups: case = 4, control = 4
- Library sizes: 22,151 - 33,146 counts
- Genes passing the low-count pre-filter: 187 / 200

| sample_id | condition | library_size | detected_genes | genes_cpm_ge_1 | median_cpm_detected | zero_count_fraction |
| --- | --- | --- | --- | --- | --- | --- |
| CTRL1 | control | 29357 | 198 | 198 | 2350 | 0.01 |
| CTRL2 | control | 22763 | 199 | 199 | 2372 | 0.005 |
| CTRL3 | control | 22151 | 197 | 197 | 2483 | 0.015 |
| CTRL4 | control | 28012 | 198 | 198 | 2195 | 0.01 |
| CASE1 | case | 23806 | 198 | 198 | 2100 | 0.01 |
| CASE2 | case | 30095 | 198 | 198 | 2110 | 0.01 |
| CASE3 | case | 33146 | 197 | 197 | 1901 | 0.015 |
| CASE4 | case | 27117 | 198 | 198 | 2176 | 0.01 |

## Differential expression (DESeq2)

- Genes tested: 199 (of 199; remainder removed by independent filtering or outlier handling)
- Significant at padj < 0.05: 22 (11 up, 11 down)

Top genes by adjusted p-value:

| gene_id | baseMean | log2FoldChange | padj |
| --- | --- | --- | --- |
| GENE097 | 609.8 | 2.566 | 1.499e-09 |
| GENE158 | 205.3 | 2.065 | 1.227e-06 |
| GENE165 | 33.1 | -2.518 | 1.809e-06 |
| GENE056 | 306.2 | 1.482 | 2.463e-05 |
| GENE145 | 244.3 | 1.463 | 4.602e-05 |
| GENE146 | 737.9 | 1.562 | 0.0002755 |
| GENE156 | 845.7 | 1.47 | 0.0002755 |
| GENE153 | 88.66 | -1.338 | 0.0003843 |
| GENE021 | 57.34 | -1.778 | 0.0006248 |
| GENE008 | 205.3 | -1.531 | 0.0008576 |

Full results: `de/deseq2_results.csv`; figures: `de/volcano.svg`, `de/ma_plot.svg`, `de/pca.svg`.
