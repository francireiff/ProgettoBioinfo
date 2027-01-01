suppressPackageStartupMessages(library(DESeq2))

cat("=== DESEQ2 MODEL DEFAULTS ===\n")
print(formals(DESeq2::DESeq)[c("test", "fitType", "minReplicatesForReplace")])

cat("\n=== DESEQ2 RESULTS DEFAULTS ===\n")
print(formals(DESeq2::results)[c(
  "alpha", "independentFiltering", "pAdjustMethod", "cooksCutoff"
)])
stopifnot(
  identical(formals(DESeq2::results)$pAdjustMethod, "BH"),
  identical(formals(DESeq2::results)$independentFiltering, TRUE)
)

cat("\n=== SYNTHETIC BH VALIDATION ===\n")
p <- c(0.001, 0.01, 0.04, 0.2, 0.9)
adjusted <- p.adjust(p, method = "BH")
expected <- c(0.005, 0.025, 0.0666666667, 0.25, 0.9)
stopifnot(isTRUE(all.equal(adjusted, expected)))
print(data.frame(pvalue = p, padj = adjusted))

cat("\n=== SYNTHETIC DEG AND RANKING VALIDATION ===\n")
padj <- c(0.001, 0.05, 0.2, NA, NA)
pvalue <- c(0.0001, 0.02, 0.1, 0.3, NA)
wald <- c(4, -2, 1.5, -1, NA)

deg <- is.finite(padj) & padj < 0.05
ranking <- is.finite(pvalue) & is.finite(wald)
stopifnot(
  identical(deg, c(TRUE, FALSE, FALSE, FALSE, FALSE)),
  identical(ranking, c(TRUE, TRUE, TRUE, TRUE, FALSE))
)
print(data.frame(pvalue, padj, wald, deg, ranking))

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: BH adjustment\n")
cat("PASS: strict significance threshold\n")
cat("PASS: DEG eligibility\n")
cat("PASS: ranking eligibility with missing padj\n")
cat("No fitting or normalization performed\n")
