#gene_counts.tsv and sample_metadata.tsv were uploaded in R Posit Cloud and read.
counts <- read.table("data/gene_counts.tsv", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
metadata <- read.table("data/sample_metadata.tsv", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

dim(counts)
head(counts)
metadata

#'metadata' was reordered to match the 'count' columns.
metadata <- metadata[colnames(counts), , drop = FALSE]

#Normal (wild-type) Gene X was set as the reference condition and the DESeq2 dataset created.
metadata$condition <- factor(metadata$condition, levels = c("normal", "mutant"))

dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design = ~ condition)

#<10 count genes were removed.
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

#DESeq2 was performed, and the results extracted to compare mutant against normal Gene X. They were then ordered by the adjusted p-value.
dds <- DESeq(dds)

results <- results(dds, contrast = c("condition", "mutant", "normal"), alpha = 0.01)
results <- results[order(results$padj), ]

#To make downstream analysis (i.e. generation of plots) easier, this was converted to a dataframe and a GeneID column was added.
results_df <- as.data.frame(results)
results_df$GeneID <- rownames(results_df)

#Significant genes (both up/downregulated) were explored at the BH adjusted p-value < 0.01. The links were helpful throughout.
#https://4va.github.io/biodatasci/r-rnaseq-airway.html
#https://stackoverflow.com/questions/53047906/rewrite-a-base-r-function-with-dplyr-utilizing-filter-instead-of
significant <- results_df[!is.na(results_df$padj) & results_df$padj < 0.01, ]

upregulated <- significant[significant$log2FoldChange > 0, ]

downregulated <- significant[significant$log2FoldChange < 0, ]

#PCA plot
#https://github.com/thelovelab/DESeq2/blob/devel/man/plotPCA.Rd
#https://hbctraining.github.io/DGE_workshop/lessons/03_DGE_QC_analysis.html
reverselog <- rlog(dds, blind = FALSE)
plotPCA(reverselog, intgroup = "condition")

#MA plot
#https://rdrr.io/bioc/DESeq2/man/plotMA.html
plotMA(res, main = "Mutant Gene X vs wild-type", ylim = c(-5, 5))

#Volcano plot
#https://notchbio.app/blog/how-to-make-volcano-plots-ma-plots-rna-seq-r
volcano_plot_df <- results_df[!is.na(results_df$padj) & !is.na(results_df$log2FoldChange), ]
volcano_plot_df$significant <- ifelse(volcano_df$padj < 0.01, "Significant", "Not significant")
ggplot(volcano_plot_df, aes(x = log2FoldChange, y = -log10(padj), colour = significant)) + geom_point(alpha = 0.7) + theme_minimal() + labs(title = "Mutant Gene X vs wild-type", x = "log2-fold change", y = "-log10 adjusted p-value", colour = "DE status")
