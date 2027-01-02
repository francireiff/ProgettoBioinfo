suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.5")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

cat("=== INPUT VALIDATION ===\n")

stopifnot(
    nrow(res) == 18924L,
    !anyDuplicated(rownames(res))
)

df <- data.frame(
    gene_id = rownames(res),
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    log2FoldChange = res$log2FoldChange
)

cat("=== R ELIGIBILITY ===\n")

valid_id <- !is.na(df$gene_id) &
    grepl("^ENSG[0-9]{11}$", df$gene_id)

valid_test <- is.finite(df$stat) &
    is.finite(df$pvalue) &
    df$pvalue >= 0 &
    df$pvalue <= 1

eligible <- valid_id & valid_test

cat("Input genes:", nrow(df), "\n")
cat("Invalid IDs:", sum(!valid_id), "\n")
cat("Invalid tests:", sum(!valid_test), "\n")
cat("Eligible genes:", sum(eligible), "\n")

R <- df[eligible, ]

cat("\n=== DIRECTIONAL RANKING ===\n")

R <- R[order(
    -R$stat,
    R$gene_id,
    method = "radix"
), ]

R <- cbind(rank = seq_len(nrow(R)), R)

cat("\n=== VALIDATION ===\n")

stopifnot(
    nrow(R) == 18924L,
    !anyDuplicated(R$gene_id),
    all(is.finite(R$stat)),
    all(is.finite(R$pvalue)),
    all(diff(R$stat) <= 0),
    sum(is.na(R$padj)) == 1468L,
    setequal(
        R$gene_id[is.na(R$padj)],
        df$gene_id[is.na(df$padj)]
    )
)

cat("Ranked genes:", nrow(R), "\n")
cat("Missing padj retained:", sum(is.na(R$padj)), "\n")
cat("Positive Wald:", sum(R$stat > 0), "\n")
cat("Negative Wald:", sum(R$stat < 0), "\n")
cat("Zero Wald:", sum(R$stat == 0), "\n")
cat("Repeated Wald scores:", sum(duplicated(R$stat)), "\n")
cat("Maximum Wald:", max(R$stat), "\n")
cat("Minimum Wald:", min(R$stat), "\n")

cat("\n=== TOP FIVE ===\n")
print(head(R, 5), row.names = FALSE)

cat("\n=== BOTTOM FIVE ===\n")
print(tail(R, 5), row.names = FALSE)

cat("\n=== EXPORT ===\n")

R_export <- R
R_export$stat <- sprintf("%.17g", R$stat)

stopifnot(identical(
    as.numeric(type.convert(R_export$stat, as.is = TRUE)),
    as.numeric(R$stat)
))

write.table(
    R_export,
    file.path(output_dir, "R.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    na = "NA"
)

write.table(
    R_export[, c("gene_id", "stat")],
    file.path(output_dir, "R_scores.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("PASS: directional ranking exported successfully\n")
