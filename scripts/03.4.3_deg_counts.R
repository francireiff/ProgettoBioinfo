suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.4")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

volcano <- read.delim(
    file.path(output_dir, "volcano_data.tsv")
)

top20 <- read.delim(
    file.path(output_dir, "top20_deg.tsv")
)

deg <- is.finite(res$padj) & res$padj < 0.05

up <- deg & res$log2FoldChange > 0
down <- deg & res$log2FoldChange < 0

stopifnot(
    sum(deg) == 493L,
    sum(up) == 136L,
    sum(down) == 357L,
    sum(up) + sum(down) == sum(deg),

    setequal(
        rownames(res)[up],
        volcano$gene_id[volcano$status == "Upregulated"]
    ),

    setequal(
        rownames(res)[down],
        volcano$gene_id[volcano$status == "Downregulated"]
    ),

    all(top20$gene_id %in% rownames(res)[deg])
)

summary_table <- data.frame(
    direction = c("Upregulated", "Downregulated"),
    genes = c(sum(up), sum(down)),
    percent_of_DEG = 100 * c(sum(up), sum(down)) / sum(deg)
)

cat("=== DEG COUNTS ===\n")
print(summary_table, row.names = FALSE)

cat("\n=== TOP 20 DIRECTIONS ===\n")
print(table(top20$direction))

write.table(
    summary_table,
    file.path(output_dir, "deg_counts.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\nPASS: DEG identities and counts reconciled\n")
