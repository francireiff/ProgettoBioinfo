suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.3")

dds_fit <- readRDS(
    file.path(output_dir, "dds_fitted.rds")
)

alpha <- 0.05

cat("=== WALD RESULTS ===\n")

res <- results(
    dds_fit,
    contrast = c("condition", "post", "pre"),
    alpha = alpha,
    independentFiltering = TRUE,
    pAdjustMethod = "BH"
)

stopifnot(
    identical(rownames(res), rownames(dds_fit)),
    nrow(res) == 18924L
)

print(mcols(res)$description)

cat("\n=== CONTRAST VALIDATION ===\n")

original_coef <- coef(dds_fit)[, "condition_post_vs_pre"]

stopifnot(isTRUE(all.equal(
    as.numeric(res$log2FoldChange),
    as.numeric(original_coef),
    tolerance = 1e-8
)))

cat("PASS: original post/pre coefficient verified\n")

cat("\n=== INDEPENDENT FILTERING ===\n")

threshold <- as.numeric(metadata(res)$filterThreshold)

stopifnot(
    length(threshold) == 1L,
    is.finite(threshold),
    metadata(res)$alpha == alpha
)

cat("Filter threshold:", threshold, "\n")
cat("Filter quantile:", metadata(res)$filterTheta, "\n")

valid_test <- is.finite(res$pvalue) & is.finite(res$stat)
valid_adjusted <- is.finite(res$padj)

cat("Valid tests:", sum(valid_test), "\n")
cat("Invalid tests:", sum(!valid_test), "\n")
cat("Valid adjusted p-values:", sum(valid_adjusted), "\n")

cat("\n=== BH VALIDATION ===\n")

pass_filter <- is.finite(res$baseMean) &
    res$baseMean >= threshold

expected_padj <- rep(NA_real_, nrow(res))

expected_padj[pass_filter] <- p.adjust(
    res$pvalue[pass_filter],
    method = "BH"
)

stopifnot(isTRUE(all.equal(
    expected_padj,
    as.numeric(res$padj),
    tolerance = 1e-12
)))

cat("PASS: BH adjustment independently reproduced\n")

cat("\n=== DEG CLASSIFICATION ===\n")

deg <- valid_adjusted & res$padj < alpha

stopifnot(
    all(valid_test[deg]),
    all(is.finite(res$log2FoldChange[deg]))
)

up <- deg & res$log2FoldChange > 0
down <- deg & res$log2FoldChange < 0
zero <- deg & res$log2FoldChange == 0

independent_filtered <- valid_test & !valid_adjusted
invalid <- !valid_test
non_significant <- valid_adjusted & !deg

stopifnot(
    all(!pass_filter[independent_filtered]),
    sum(up) + sum(down) + sum(zero) == sum(deg),
    sum(deg) + sum(non_significant) +
        sum(independent_filtered) + sum(invalid) == nrow(res)
)

status <- rep(NA_character_, nrow(res))

status[up] <- "significant_up"
status[down] <- "significant_down"
status[zero] <- "significant_zero"
status[non_significant] <- "non_significant"
status[independent_filtered] <- "independent_filtered"
status[invalid] <- "test_invalid"

stopifnot(!anyNA(status))

cat("Total DEG:", sum(deg), "\n")
cat("Upregulated:", sum(up), "\n")
cat("Downregulated:", sum(down), "\n")
cat("Significant with zero log2FC:", sum(zero), "\n")
cat("Non-significant:", sum(non_significant), "\n")
cat("Independent-filtered:", sum(independent_filtered), "\n")
cat("Invalid tests:", sum(invalid), "\n")

cat("\n=== DESEQ2 SUMMARY ===\n")
summary(res, alpha = alpha)

cat("\n=== COMPLETE GENE AUDIT ===\n")

audit <- read.delim(
    file.path(data_dir,
        "derived/dea/task_3.1/prefilter_audit.tsv"),
    stringsAsFactors = FALSE
)

stopifnot(
    nrow(audit) == 85308L,
    identical(audit$gene_id[audit$retained], rownames(res))
)

idx <- match(audit$gene_id, rownames(res))

complete <- cbind(
    audit,
    as.data.frame(res)[idx, , drop = FALSE]
)

rownames(complete) <- NULL

complete$status <- ifelse(
    complete$all_zero,
    "prefilter_all_zero",
    "prefilter_low_count"
)

complete$status[complete$retained] <- status

stopifnot(
    nrow(complete) == 85308L,
    !anyNA(complete$status)
)

print(table(complete$status))

saveRDS(
    res,
    file.path(output_dir, "wald_results.rds")
)

write.table(
    complete,
    file.path(output_dir, "wald_results_complete.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: BH correction verified\n")
cat("PASS: DEG counts reconciled\n")
cat("PASS: complete 85,308-gene audit saved\n")
cat("No LFC shrinkage performed\n")
