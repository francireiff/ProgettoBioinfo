suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
})

output_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data/derived/dea/task_3.2")
vsd <- readRDS(file.path(output_dir, "vsd.rds"))

cat("=== PCA INPUT ===\n")
stopifnot(
    identical(dim(vsd), c(18924L, 8L)),
    all(is.finite(assay(vsd)))
)

cat("\n=== GENE SELECTION ===\n")
gene_variances <- matrixStats::rowVars(assay(vsd))
selected <- order(gene_variances, decreasing = TRUE)[1:500]
stopifnot(length(selected) == 500L)

write.table(
    data.frame(gene_id = rownames(vsd)[selected],
               variance = gene_variances[selected]),
    file.path(output_dir, "pca_selected_genes.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
)
cat("Selected genes:", length(selected), "\n")

cat("\n=== PCA COMPUTATION ===\n")
pca_data <- plotPCA(vsd, intgroup = c("subject", "condition"),
                   ntop = 500, returnData = TRUE)
percent_var <- 100 * attr(pca_data, "percentVar")
cat("PC1 variance explained:", percent_var[1], "%\n")
cat("PC2 variance explained:", percent_var[2], "%\n")
cat("Combined variance explained:", sum(percent_var), "%\n")
print(pca_data)

cat("\n=== PAIRED SUBJECT CONNECTIONS ===\n")
pre <- subset(pca_data, condition == "pre")
post <- subset(pca_data, condition == "post")
pairs <- merge(pre, post, by = "subject", suffixes = c("_pre", "_post"))
stopifnot(nrow(pairs) == 4L)

cat("\n=== PCA VISUALIZATION ===\n")
p <- ggplot(pca_data, aes(PC1, PC2)) +
    geom_segment(
        data = pairs,
        aes(x = PC1_pre, y = PC2_pre, xend = PC1_post, yend = PC2_post),
        inherit.aes = FALSE,
        arrow = grid::arrow(length = grid::unit(2.5, "mm")),
        colour = "grey50", linewidth = 0.6
    ) +
    geom_point(aes(colour = condition, shape = condition), size = 4) +
    geom_text(aes(label = subject), vjust = -1, size = 3.5) +
    scale_colour_manual(values = c(pre = "#2563EB", post = "#D97706")) +
    labs(
        title = "Principal component analysis",
        subtitle = "500 most variable genes after VST",
        x = sprintf("PC1 (%.1f%%)", percent_var[1]),
        y = sprintf("PC2 (%.1f%%)", percent_var[2]),
        colour = "Condition", shape = "Condition"
    ) +
    coord_equal() +
    theme_bw(base_size = 12)

ggsave(file.path(output_dir, "pca.png"), p, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "pca.pdf"), p, width = 8, height = 6)
write.table(pca_data, file.path(output_dir, "pca_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: PCA computed using 500 genes\n")
cat("PASS: four paired subject connections\n")
cat("PASS: PCA plots and coordinates saved\n")
cat("No samples excluded\n")
