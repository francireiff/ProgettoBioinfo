suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.4")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

cat("=== DEG SELECTION ===\n")

deg <- is.finite(res$padj) & res$padj < 0.05

df <- data.frame(
    gene_id = rownames(res),
    baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj
)

deg_table <- df[deg, ]

stopifnot(
    nrow(deg_table) == 493L,
    !anyDuplicated(deg_table$gene_id)
)

cat("\n=== DETERMINISTIC SORTING ===\n")

ranking <- order(
    deg_table$padj,
    deg_table$pvalue,
    deg_table$gene_id,
    method = "radix"
)

sorted <- deg_table[ranking, ]

top20 <- head(sorted, 20)

top20$direction <- ifelse(
    top20$log2FoldChange > 0,
    "Upregulated",
    "Downregulated"
)

top20 <- cbind(rank = seq_len(nrow(top20)), top20)

cat("\n=== TOP 20 DEG ===\n")

print(
    top20[, c(
        "rank", "gene_id", "log2FoldChange",
        "pvalue", "padj", "direction"
    )],
    row.names = FALSE,
    digits = 6
)

cat("\n=== VALIDATION ===\n")

stopifnot(
    nrow(top20) == 20L,
    all(top20$padj < 0.05),
    all(top20$gene_id %in% deg_table$gene_id),
    !anyDuplicated(top20$gene_id)
)

write.table(
    top20,
    file.path(output_dir, "top20_deg.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("PASS: top 20 significant genes exported\n")
cat("PASS: prespecified ordering applied\n")
