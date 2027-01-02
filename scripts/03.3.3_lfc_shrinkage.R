suppressPackageStartupMessages({
    library(DESeq2)
    library(apeglm)
})

output_dir <- file.path(
    Sys.getenv("HOME"),
    "bioinfo_data/derived/dea/task_3.3"
)

dds_fit <- readRDS(
    file.path(output_dir, "dds_fitted.rds")
)

res <- readRDS(
    file.path(output_dir, "wald_results.rds")
)

coefficient <- "condition_post_vs_pre"

cat("=== INPUT VALIDATION ===\n")

stopifnot(
    as.character(packageVersion("apeglm")) == "1.32.0",
    coefficient %in% resultsNames(dds_fit),
    identical(rownames(dds_fit), rownames(res)),
    nrow(res) == 18924L
)

deg <- is.finite(res$padj) & res$padj < 0.05

stopifnot(sum(deg) == 493L)

cat("\n=== APEGLM SHRINKAGE ===\n")

shrunk <- lfcShrink(
    dds_fit,
    coef = coefficient,
    res = res,
    type = "apeglm",
    apeMethod = "nbinomCR",
    lfcThreshold = 0,
    svalue = FALSE,
    parallel = FALSE
)

cat("\n=== STATISTICAL INTEGRITY ===\n")

stopifnot(
    identical(rownames(shrunk), rownames(res)),
    identical(shrunk$pvalue, res$pvalue),
    identical(shrunk$padj, res$padj)
)

cat("PASS: original p-values preserved\n")
cat("PASS: original adjusted p-values preserved\n")

cat("\n=== SHRINKAGE DIAGNOSTICS ===\n")

original <- res$log2FoldChange
stabilized <- shrunk$log2FoldChange

finite_lfc <- is.finite(original) & is.finite(stabilized)

valid_sd <- is.finite(shrunk$lfcSE) &
    shrunk$lfcSE >= 0

cat("Finite shrunken LFC:", sum(is.finite(stabilized)), "\n")
cat("Valid posterior SD:", sum(valid_sd), "\n")
cat("Unavailable shrunken LFC:", sum(!is.finite(stabilized)), "\n")

cat("\n=== EFFECT SIZE COMPARISON ===\n")

cat("Original absolute LFC:\n")
print(summary(abs(original)))

cat("Shrunken absolute LFC:\n")
print(summary(abs(stabilized)))

cat("Original absolute LFC among DEG:\n")
print(summary(abs(original[deg])))

cat("Shrunken absolute LFC among DEG:\n")
print(summary(abs(stabilized[deg])))

opposite <- finite_lfc & original * stabilized < 0

cat("Opposite signs:", sum(opposite), "\n")
cat("Opposite signs among DEG:", sum(opposite & deg), "\n")

cat("\n=== SAVE RESULTS ===\n")

comparison <- data.frame(
    gene_id = rownames(res),
    baseMean = res$baseMean,
    log2FC_original = original,
    lfcSE_original = res$lfcSE,
    log2FC_apeglm = stabilized,
    posterior_SD_apeglm = shrunk$lfcSE,
    wald_statistic_original = res$stat,
    pvalue_original = res$pvalue,
    padj_original = res$padj,
    significant_original = deg
)

saveRDS(
    shrunk,
    file.path(output_dir, "apeglm_results.rds")
)

write.table(
    comparison,
    file.path(output_dir, "lfc_comparison.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\n=== FINAL VALIDATION ===\n")
cat("Original DEG count:", sum(deg), "\n")
cat("PASS: original and shrunken estimates saved separately\n")
cat("PASS: original Wald statistics retained\n")
cat("PASS: original DEG selection preserved\n")

if (any(!finite_lfc) || any(!valid_sd)) {
    cat("REVIEW REQUIRED: unavailable shrinkage estimates\n")
} else {
    cat("PASS: shrinkage diagnostics\n")
}
