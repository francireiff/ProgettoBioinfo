suppressPackageStartupMessages(library(DESeq2))
input_dir <- file.path(Sys.getenv("HOME"),
  "bioinfo_data/derived/gene_level/task_2.6/validated")
output_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data/derived/dea/task_3.1")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dds <- readRDS(file.path(input_dir, "dds_unfitted.rds"))
txi <- readRDS(file.path(input_dir, "tximport.rds"))
estimated <- txi$counts

cat("=== INPUT VALIDATION ===\n")
stopifnot(
  identical(dimnames(estimated), dimnames(counts(dds))),
  all(is.finite(estimated)), all(estimated >= 0),
  all(round(estimated) == counts(dds))
)
cat("PASS: estimated and rounded counts consistent\n")

cat("\n=== PREFILTER ===\n")
samples_above_threshold <- rowSums(estimated >= 10)
keep <- samples_above_threshold >= 4
all_zero <- rowSums(estimated) == 0
stopifnot(any(keep))

dds_filtered <- dds[keep, ]
cat("Original genes:", nrow(dds), "\n")
cat("Retained genes:", sum(keep), "\n")
cat("Excluded genes:", sum(!keep), "\n")
cat("All-zero genes:", sum(all_zero), "\n")
cat("Nonzero excluded genes:", sum(!keep & !all_zero), "\n")
cat("Retention percentage:", round(100 * mean(keep), 2), "%\n")

cat("\n=== THRESHOLD DISTRIBUTION ===\n")
print(table(factor(samples_above_threshold, levels = 0:8)))
audit <- data.frame(
  gene_id = rownames(dds),
  samples_count_ge_10 = samples_above_threshold,
  all_zero = all_zero,
  retained = keep
)

cat("\n=== OUTPUT VALIDATION ===\n")
stopifnot(
  nrow(dds_filtered) == sum(keep),
  ncol(dds_filtered) == 8L,
  identical(colnames(dds_filtered), colnames(dds)),
  identical(rownames(dds_filtered), rownames(dds)[keep]),
  identical(assays(dds_filtered)[["avgTxLength"]],
    assays(dds)[["avgTxLength"]][keep, , drop = FALSE]),
  is.null(sizeFactors(dds_filtered)),
  is.null(normalizationFactors(dds_filtered)),
  is.null(dispersions(dds_filtered))
)

saveRDS(dds_filtered, file.path(output_dir, "dds_filtered_unfitted.rds"))
write.table(audit, file.path(output_dir, "prefilter_audit.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE)

cat("PASS: gene and sample alignment preserved\n")
cat("PASS: effective lengths preserved\n")
cat("PASS: prefilter audit saved\n")
cat("PASS: filtered unfitted dataset saved\n")
cat("No fitting or normalization performed\n")
