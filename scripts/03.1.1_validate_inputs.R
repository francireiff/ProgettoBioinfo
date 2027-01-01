
suppressPackageStartupMessages(library(DESeq2))

cat("=== SOFTWARE VERSIONS ===\n")

expected <- c(
    DESeq2 = "1.50.2",
    tximport = "1.38.2",
    apeglm = "1.32.0"
)

for (pkg in names(expected)) {
    actual <- as.character(packageVersion(pkg))
    cat(pkg, actual, "\n")
    stopifnot(actual == expected[[pkg]])
}

stopifnot(as.character(getRversion()) == "4.5.3")

# Load validated checkpoint-2 inputs

base <- file.path(
    Sys.getenv("HOME"),
    "bioinfo_data/derived/gene_level/task_2.6/validated"
)

dds <- readRDS(file.path(base, "dds_unfitted.rds"))
txi <- readRDS(file.path(base, "tximport.rds"))

metadata <- read.delim(
    "config/02.6_sample_metadata.tsv",
    colClasses = "character"
)

cat("\n=== OBJECT STRUCTURE ===\n")

stopifnot(
    inherits(dds, "DESeqDataSet"),
    identical(dim(dds), c(85308L, 8L)),
    identical(dim(txi$counts), dim(dds)),
    identical(dim(txi$length), dim(dds)),
    identical(dim(txi$abundance), dim(dds)),
    identical(txi$countsFromAbundance, "no")
)

print(dim(dds))
print(assayNames(dds))

# Verify gene and sample alignment

stopifnot(
    identical(rownames(dds), rownames(txi$counts)),
    identical(colnames(dds), colnames(txi$counts)),
    identical(dimnames(txi$counts), dimnames(txi$length)),
    identical(dimnames(txi$counts), dimnames(txi$abundance)),
    identical(colnames(dds), metadata$geo_sample),
    !anyNA(rownames(dds)),
    !anyDuplicated(rownames(dds)),
    !anyDuplicated(colnames(dds))
)

cat("PASS: gene and sample alignment\n")

# Verify count representation and effective lengths

stopifnot(
    is.integer(counts(dds)),
    all(counts(dds) == round(txi$counts)),
    identical(assay(dds, "avgTxLength"), txi$length)
)

cat("PASS: original estimated and rounded counts consistent\n")
cat("PASS: effective-length matrix preserved\n")

# Confirm that the primary dataset is still unfitted

cat("\n=== UNFITTED DATASET CHECK ===\n")

stopifnot(
    is.null(sizeFactors(dds)),
    is.null(normalizationFactors(dds)),
    is.null(dispersions(dds)),
    setequal(assayNames(dds), c("counts", "avgTxLength"))
)

cat("PASS: size factors unset\n")
cat("PASS: normalization factors unset\n")
cat("PASS: dispersions unset\n")

cat("\n=== SAMPLE ORDER ===\n")
print(colnames(dds))

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: checkpoint-2 statistical inputs validated\n")
cat("No fitting, normalization or filtering performed\n")
