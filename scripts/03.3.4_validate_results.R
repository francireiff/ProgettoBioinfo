suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.3")

dds <- readRDS(file.path(output_dir, "dds_fitted.rds"))
res <- readRDS(file.path(output_dir, "wald_results.rds"))
shrunk <- readRDS(file.path(output_dir, "apeglm_results.rds"))

complete <- read.delim(
    file.path(output_dir, "wald_results_complete.tsv")
)

comparison <- read.delim(
    file.path(output_dir, "lfc_comparison.tsv")
)

prefilter <- read.delim(
    file.path(data_dir, "derived/dea/task_3.1/prefilter_audit.tsv")
)

# Compare numeric values while preserving missing-value patterns.
same_values <- function(x, y) {
    stopifnot(is.numeric(x), is.numeric(y))

    x <- as.numeric(x)
    y <- as.numeric(y)

    identical(is.na(x), is.na(y)) &&
        isTRUE(all.equal(x, y, tolerance = 1e-12))
}

cat("=== DATASET RECONCILIATION ===\n")

stopifnot(
    nrow(complete) == 85308L,
    nrow(res) == 18924L,
    identical(complete$gene_id, prefilter$gene_id),
    identical(complete$retained, prefilter$retained),
    identical(complete$gene_id[complete$retained], rownames(res)),
    identical(rownames(res), rownames(dds)),
    identical(rownames(res), rownames(shrunk)),
    identical(comparison$gene_id, rownames(res))
)

print(table(complete$status))

cat("\n=== MODEL DIAGNOSTICS ===\n")

stopifnot(
    all(mcols(dds)$betaConv),
    all(is.finite(dispersions(dds))),
    all(dispersions(dds) > 0),
    identical(attr(dispersionFunction(dds), "fitType"),
              "parametric")
)

cat("Genes with dispersion >= 10:",
    sum(dispersions(dds) >= 10), "\n")

cat("\n=== WALD AND BH VALIDATION ===\n")

expected_wald <- res$log2FoldChange / res$lfcSE
expected_p <- 2 * pnorm(-abs(res$stat))

stopifnot(
    isTRUE(all.equal(
        as.numeric(res$stat),
        as.numeric(expected_wald),
        tolerance = 1e-8
    )),
    same_values(res$pvalue, expected_p)
)

threshold <- as.numeric(metadata(res)$filterThreshold)
pass_filter <- res$baseMean >= threshold

expected_padj <- rep(NA_real_, nrow(res))
expected_padj[pass_filter] <- p.adjust(
    res$pvalue[pass_filter],
    method = "BH"
)

stopifnot(same_values(res$padj, expected_padj))

cat("PASS: Wald statistics and p-values verified\n")
cat("PASS: BH adjustment verified\n")

cat("\n=== EXPORTED TABLE VALIDATION ===\n")

columns <- c(
    "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj"
)

for (column in columns) {
    stopifnot(
        same_values(
            complete[complete$retained, column],
            res[[column]]
        )
    )
}

stopifnot(
    all(is.na(complete[!complete$retained, columns])),
    same_values(comparison$log2FC_original, res$log2FoldChange),
    same_values(comparison$lfcSE_original, res$lfcSE),
    same_values(comparison$log2FC_apeglm, shrunk$log2FoldChange),
    same_values(comparison$posterior_SD_apeglm, shrunk$lfcSE),
    same_values(comparison$wald_statistic_original, res$stat),
    same_values(comparison$pvalue_original, res$pvalue),
    same_values(comparison$padj_original, res$padj),
    identical(res$pvalue, shrunk$pvalue),
    identical(res$padj, shrunk$padj)
)

cat("PASS: exported tables consistent with R objects\n")

cat("\n=== FINAL DEG VALIDATION ===\n")

deg <- is.finite(res$padj) & res$padj < 0.05

up <- sum(deg & res$log2FoldChange > 0)
down <- sum(deg & res$log2FoldChange < 0)

stopifnot(
    sum(deg) == 493L,
    up == 136L,
    down == 357L,
    identical(comparison$significant_original, deg),
    sum(complete$status == "significant_up") == up,
    sum(complete$status == "significant_down") == down
)

cat("Total DEG:", sum(deg), "\n")
cat("Upregulated:", up, "\n")
cat("Downregulated:", down, "\n")
cat("Numerical zero p-values:", sum(res$pvalue == 0), "\n")
cat("Numerical zero padj:", sum(res$padj == 0, na.rm = TRUE), "\n")

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: complete gene universe reconciled\n")
cat("PASS: statistical results verified\n")
cat("PASS: original DEG classification preserved\n")
