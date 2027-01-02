suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
})

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.4")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

cat("=== VOLCANO INPUT ===\n")

stopifnot(nrow(res) == 18924L)

df <- data.frame(
    gene_id = rownames(res),
    log2FC = res$log2FoldChange,
    pvalue = res$pvalue,
    padj = res$padj
)

# Select genes with coordinates available for visualization.
valid <- is.finite(df$log2FC) & is.finite(df$padj)

cat("Genes available:", nrow(df), "\n")
cat("Genes plotted:", sum(valid), "\n")
cat("Genes omitted from plot:", sum(!valid), "\n")

plot_data <- df[valid, ]

stopifnot(
    all(plot_data$padj >= 0),
    all(plot_data$padj <= 1)
)

cat("\n=== GENE CLASSIFICATION ===\n")

plot_data$status <- "Non-significant"

plot_data$status[
    plot_data$padj < 0.05 & plot_data$log2FC > 0
] <- "Upregulated"

plot_data$status[
    plot_data$padj < 0.05 & plot_data$log2FC < 0
] <- "Downregulated"

stopifnot(
    sum(plot_data$status == "Upregulated") == 136L,
    sum(plot_data$status == "Downregulated") == 357L,
    nrow(plot_data) == 17456L
)

print(table(plot_data$status))

cat("\n=== DISPLAY TRANSFORMATION ===\n")

display_padj <- plot_data$padj
zero <- display_padj == 0

if (any(zero)) {
    display_padj[zero] <- .Machine$double.xmin
}

plot_data$neg_log10_padj <- -log10(display_padj)

stopifnot(all(is.finite(plot_data$neg_log10_padj)))

cat("Numerical zeros adjusted for display:", sum(zero), "\n")

# Draw non-significant points first.
plot_data <- plot_data[
    order(plot_data$status != "Non-significant"),
]

cat("\n=== VOLCANO PLOT ===\n")

p <- ggplot(
    plot_data,
    aes(x = log2FC, y = neg_log10_padj, colour = status)
) +
    geom_point(size = 1.1, alpha = 0.65) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        colour = "grey35"
    ) +
    scale_colour_manual(
        values = c(
            "Downregulated" = "#2563EB",
            "Non-significant" = "#A0A0A0",
            "Upregulated" = "#D97706"
        )
    ) +
    labs(
        title = "Differential expression: post vs pre",
        subtitle = "493 differentially expressed genes",
        x = "Original log2 fold change",
        y = expression(-log[10](adjusted~p)),
        colour = "Classification",
        caption = "BH-adjusted p < 0.05; no additional LFC threshold"
    ) +
    theme_bw(base_size = 12)

ggsave(
    file.path(output_dir, "volcano.png"),
    p, width = 8, height = 6, dpi = 300
)

ggsave(
    file.path(output_dir, "volcano.pdf"),
    p, width = 8, height = 6
)

write.table(
    plot_data,
    file.path(output_dir, "volcano_data.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
)

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: original LFC and adjusted p-values used\n")
cat("PASS: all 493 DEG represented\n")
cat("PASS: volcano plot and plotting data saved\n")
