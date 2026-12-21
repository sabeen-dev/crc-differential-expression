# Colorectal Cancer Differential Gene Expression Analysis (GSE33126)

## Biological Question
Which genes are significantly upregulated or downregulated in primary colorectal cancer (CRC) tumour tissue compared to matched normal colon mucosa?

## Dataset
* **Source:** NCBI GEO accession **GSE33126**
* **Samples:** 18 paired samples (9 tumour, 9 normal colon tissue)
* **Platform:** 48,803 probes analyzed via `GEOquery` and `limma` in R (Posit Cloud)

## Methods
1. Downloaded and inspected expression data and metadata using `GEOquery` and `SummarizedExperiment`.
2. Applied log2 transformation (where needed) and fitted a linear model (`lmFit` + `eBayes`) in `limma` comparing **tumour vs. normal**.
3. Adjusted p-values using the Benjamini–Hochberg (FDR) method.
4. Classified genes as significant at **|log2FC| > 1** and **adjusted p-value < 0.05**.
5. Visualized results using a volcano plot built with `ggplot2`.

## Key Results
![CRC Volcano Plot](crc_volcano_plot.png)

* **Upregulated in Tumour (Red):** Classic CRC-associated genes including **`KIAA1199` (*CEMIP*)** (logFC = +4.75, FDR = 1.22e-7) and **`CLDN1`** (logFC = +3.62, FDR = 1.74e-7), which are frequently linked to Wnt signalling, cell invasion, and tight-junction remodelling.
* **Downregulated in Tumour (Blue):** Normal colonic differentiation and metabolic markers including **`CA1`** (logFC = -5.99, FDR = 4.72e-6) and **`GUCA2A`** (logFC = -5.04, FDR = 2.82e-6), reflecting the loss of normal mucosal function during tumour progression.

## Limitations
* **Small sample size:** Only 9 tumour/normal pairs (18 samples), which limits statistical power compared to larger cohorts (e.g., TCGA).
* **Microarray platform:** Measures predefined probes rather than full transcriptome RNA-seq.
* **Unpaired statistical model:** The linear model compared tumour vs. normal overall without explicitly modelling patient-pair IDs as a blocking factor—a natural next step for improvement.

## Files Included
* `01_crc_analysis.R`: Full reproducible R script
* `crc_deg_results.csv`: Complete differential expression table
* `crc_volcano_plot.png`: High-resolution volcano plot
