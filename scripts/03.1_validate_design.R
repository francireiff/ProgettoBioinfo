suppressPackageStartupMessages(library(DESeq2))
dds <- readRDS(file.path(Sys.getenv("HOME"),
  "bioinfo_data/derived/gene_level/task_2.6/validated/dds_unfitted.rds"))
metadata <- as.data.frame(colData(dds))

cat("=== EXPERIMENTAL DESIGN ===\n")
print(design(dds))
cat("\n=== SAMPLE METADATA ===\n")
print(metadata)
cat("\n=== PAIRED DESIGN ===\n")
pairing <- table(metadata$subject, metadata$condition)
print(pairing)

stopifnot(
  identical(dim(pairing), c(4L, 2L)),
  all(pairing == 1L),
  identical(levels(metadata$condition), c("pre", "post")),
  identical(attr(terms(design(dds)), "term.labels"), c("subject", "condition"))
)

cat("\n=== DESIGN MATRIX ===\n")
X <- model.matrix(design(dds), data = metadata)
print(X)
rank <- qr(X)$rank
residual_df <- nrow(X) - rank
cat("\n=== MODEL IDENTIFIABILITY ===\n")
cat("Rows:", nrow(X), "\n")
cat("Columns:", ncol(X), "\n")
cat("Rank:", rank, "\n")
cat("Residual degrees of freedom:", residual_df, "\n")

stopifnot(
  nrow(X) == 8L, ncol(X) == 5L, rank == 5L, residual_df == 3L,
  "conditionpost" %in% colnames(X),
  all(X[, "conditionpost"] == as.integer(metadata$condition == "post"))
)
cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: complete paired design\n")
cat("PASS: full-rank model matrix\n")
cat("PASS: post versus pre contrast\n")
cat("PASS: 3 residual degrees of freedom\n")
cat("No fitting or normalization performed\n")
