suppressPackageStartupMessages(library(DESeq2))

input <- file.path(Sys.getenv("HOME"),
  "bioinfo_data/derived/dea/task_3.1/dds_filtered_unfitted.rds")
output_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data/derived/dea/task_3.2")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dds <- readRDS(input)
cat("=== INPUT VALIDATION ===\n")
stopifnot(
  identical(dim(dds), c(18924L, 8L)),
  is.null(sizeFactors(dds)),
  is.null(normalizationFactors(dds)),
  is.null(dispersions(dds))
)
print(dim(dds))
print(design(dds))

cat("\n=== EXPLORATORY NORMALIZATION ===\n")
dds_exploratory <- estimateSizeFactors(dds)
nf <- normalizationFactors(dds_exploratory)
stopifnot(
  !is.null(nf),
  identical(dim(nf), dim(dds)),
  all(is.finite(nf)),
  all(nf > 0)
)
cat("PASS: effective-length-aware normalization\n")
print(summary(as.vector(nf)))

cat("\n=== VST METHOD SELECTION ===\n")
normalized_means <- rowMeans(counts(dds_exploratory, normalized = TRUE))
eligible <- sum(normalized_means > 5)
cat("Genes eligible for VST trend subset:", eligible, "\n")

if (nrow(dds_exploratory) >= 1000 && eligible >= 1000) {
  method <- "vst"
  vsd <- vst(dds_exploratory, blind = FALSE, nsub = 1000,
    fitType = "parametric")
} else {
  method <- "varianceStabilizingTransformation"
  vsd <- varianceStabilizingTransformation(dds_exploratory,
    blind = FALSE, fitType = "parametric")
}
cat("Transformation method:", method, "\n")

cat("\n=== TRANSFORMED DATA VALIDATION ===\n")
transformed <- assay(vsd)
stopifnot(
  identical(dim(transformed), dim(dds)),
  identical(rownames(transformed), rownames(dds)),
  identical(colnames(transformed), colnames(dds)),
  all(is.finite(transformed)),
  is.null(sizeFactors(dds)),
  is.null(normalizationFactors(dds)),
  is.null(dispersions(dds))
)
print(dim(transformed))
print(summary(as.vector(transformed)))
saveRDS(vsd, file.path(output_dir, "vsd.rds"))

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: VST transformation completed\n")
cat("PASS: all genes and samples preserved\n")
cat("PASS: transformed values are finite\n")
cat("PASS: original dataset remains unfitted\n")
cat("No differential expression testing performed\n")
