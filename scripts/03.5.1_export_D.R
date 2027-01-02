suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.5")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

cat("=== INPUT VALIDATION ===\n")

stopifnot(
    nrow(res) == 18924L,
    !anyDuplicated(rownames(res)),
    all(grepl("^ENSG[0-9]{11}$", rownames(res)))
)

df <- data.frame(
    gene_id = rownames(res),
    baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj
)

cat("=== D SELECTION ===\n")

D <- df[is.finite(df$padj) & df$padj < 0.05, ]

D <- D[order(
    D$padj,
    D$pvalue,
    D$gene_id,
    method = "radix"
), ]

D$direction <- ifelse(
    D$log2FoldChange > 0,
    "Upregulated",
    "Downregulated"
)

cat("=== D VALIDATION ===\n")

stopifnot(
    nrow(D) == 493L,
    !anyDuplicated(D$gene_id),
    all(D$padj >= 0 & D$padj < 0.05),
    all(is.finite(D$pvalue)),
    all(is.finite(D$stat)),
    all(is.finite(D$log2FoldChange)),
    all(D$log2FoldChange != 0),
    sum(D$direction == "Upregulated") == 136L,
    sum(D$direction == "Downregulated") == 357L
)

cat("D genes:", nrow(D), "\n")
print(table(D$direction))

cat("=== EXPORT ===\n")

write.table(
    D,
    file.path(output_dir, "D.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

writeLines(
    D$gene_id,
    file.path(output_dir, "D_gene_ids.txt")
)

cat("PASS: D exported successfully\n")
