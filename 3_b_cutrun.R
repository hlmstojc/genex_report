expression <- read.table("candidate_targets_expression.tsv", header = FALSE, sep = "\t", check.names = FALSE)
colnames(expression) <- c("basemean", "log2FC", "lfcSE", "stat", "pvalue", "padj", "GeneID")
head(expression)
names(expression)

peaks <- read.table("candidate_targets_peaks.tsv", header = FALSE, sep = "\t", check.names = FALSE)
colnames(peaks) <- c("peak_chr", "peak_start", "peak_end", "peak_name", "gene_chr", "gene_start", "gene_end", "GeneID", "distance")

#A barplot was made to visualise the 40 candidate genes.
expression <- expression[order(expression$log2FoldChange), ]
expression$GeneID <- factor(expression$GeneID, levels = expression$GeneID)
#https://ggplot2.tidyverse.org/reference/coord_flip.html
ggplot(expression, aes(x = Geneid, y = log2FoldChange)) + geom_col() + coord_flip() + theme_minimal() + labs(title = "Candidate direct targets of Gene X", x = "Gene ID", y = "log2-fold change")

#Table(3).
candidate_table <- merge(expression[, c("GeneID", "basemean", "log2FC", "padj")], peaks[, c("GeneID", "distance")], by = "GeneID")
candidate_table <- candidate_table[order(candidate_table$padj), ]
