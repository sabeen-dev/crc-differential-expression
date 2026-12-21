# Step 1: Install required packages (only need to run this once!)
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("GEOquery", "limma"))
install.packages(c("ggplot2", "dplyr"))
# Step 2: Load libraries
library(GEOquery)
library(limma)
library(ggplot2)
library(dplyr)

# Step 3: Download the Colorectal Cancer dataset (GSE33126)
gse <- getGEO("GSE33126", GSEMatrix = TRUE)
eset <- gse[[1]]

# Quick check of the dataset size and metadata
dim(eset)
head(pData(eset)[, c("title", "source_name_ch1")])
# Step 4: Extract expression matrix & sample groups
expr_data <- assay(eset)
groups <- factor(colData(eset)$source_name_ch1, levels = c("normal", "tumor"))

# Check that we have 9 normal and 9 tumor samples
table(groups)

# Log2-transform the data (only if it isn't already log-transformed)
if (max(expr_data, na.rm = TRUE) > 50) {
  expr_data <- log2(expr_data + 1)
}

# Build the statistical model comparing tumor vs normal
design <- model.matrix(~ groups)
fit <- lmFit(expr_data, design)
fit <- eBayes(fit)

# Extract the results table for all genes
results <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH")

# Add gene symbols from the dataset annotation (if available)
gene_info <- as.data.frame(rowData(eset))
results$Symbol <- gene_info[rownames(results), "Symbol"]

# Peek at the top 10 most significant genes!
head(results[, c("Symbol", "logFC", "P.Value", "adj.P.Val")], 10)
# Step 5: Free up RAM by keeping only 'results'
rm(eset, expr_data, gene_info, fit, design)
gc()

# Save the full results table as a CSV for GitHub
write.csv(results, "crc_deg_results.csv", row.names = TRUE)

# Classify genes as Upregulated, Downregulated, or Not Significant
results$status <- "Not Significant"
results$status[results$logFC > 1 & results$adj.P.Val < 0.05] <- "Upregulated"
results$status[results$logFC < -1 & results$adj.P.Val < 0.05] <- "Downregulated"

# Check how many genes fall into each category
table(results$status)

# Build the Volcano Plot!
volcano_plot <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Downregulated" = "#2b6cb0",
                                "Not Significant" = "grey70",
                                "Upregulated" = "#c53030")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.4) +
  labs(
    title = "Colorectal Cancer vs. Normal Colon Tissue (GSE33126)",
    subtitle = "Volcano Plot of Differential Gene Expression (limma)",
    x = "Log2 Fold Change (Tumor vs. Normal)",
    y = "-Log10 Adjusted P-value (FDR)",
    color = "Expression"
  ) +
  theme_minimal()

# Display the plot in the Plots pane
print(volcano_plot)

# Save a high-resolution image for your GitHub README!
ggsave("crc_volcano_plot.png", plot = volcano_plot, width = 8, height = 6, dpi = 300)