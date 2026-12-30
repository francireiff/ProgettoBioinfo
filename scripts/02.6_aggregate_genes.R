suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
})

options(digits = 16)

DATA <- file.path(path.expand("~"), "bioinfo_data")
ROOT <- file.path(DATA, "derived/gene_level/task_2.6")

MAP <- file.path(ROOT, "tx2gene", "tx2gene.tsv")
OUT <- file.path(ROOT, "pending_aggregation")

stopifnot(!dir.exists(OUT))
stopifnot(as.character(packageVersion("tximport")) == "1.38.2")
stopifnot(as.character(packageVersion("DESeq2")) == "1.50.2")

cat("=== SOFTWARE VERSIONS ===\n")
cat(R.version.string, "\n")
cat("tximport:", as.character(packageVersion("tximport")), "\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")), "\n")

cat("\n=== LOADING TRANSCRIPT-GENE MAPPING ===\n")

tx2gene <- read.delim(
    MAP,
    colClasses = "character",
    check.names = FALSE
)

stopifnot(
    nrow(tx2gene) == 669547,
    !anyDuplicated(tx2gene$transcript_id),
    length(unique(tx2gene$gene_id)) == 85308
)

cat("Transcripts:", nrow(tx2gene), "\n")
cat("Genes:", length(unique(tx2gene$gene_id)), "\n")

cat("\n=== SAMPLE METADATA ===\n")

inventory <- read.delim(
    "config/02.5_quantification_inventory.tsv",
    colClasses = "character",
    check.names = FALSE
)

samples <- data.frame(
    geo_sample = inventory$geo_sample,
    sra_run = inventory$sra_run,
    subject = factor(
        inventory$subject_id,
        levels = c("08", "09", "10", "11")
    ),
    condition = factor(
        inventory$condition,
        levels = c("pre", "post")
    ),
    row.names = inventory$geo_sample
)

stopifnot(
    nrow(samples) == 8,
    !anyNA(samples),
    !anyDuplicated(samples$sra_run),
    all(table(samples$subject, samples$condition) == 1)
)

print(samples)

files <- setNames(
    file.path(DATA, inventory$quant_sf_path),
    samples$geo_sample
)

stopifnot(
    all(file.exists(files)),
    identical(names(files), rownames(samples))
)

cat("\n=== DESIGN MATRIX ===\n")

design_matrix <- model.matrix(
    ~ subject + condition,
    data = samples
)

print(design_matrix)

stopifnot(
    identical(dim(design_matrix), c(8L, 5L)),
    qr(design_matrix)$rank == 5L,
    "conditionpost" %in% colnames(design_matrix)
)

dir.create(OUT, recursive = TRUE)

cat("\n=== TXIMPORT ===\n")

txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    txOut = FALSE,
    countsFromAbundance = "no",
    ignoreTxVersion = FALSE,
    ignoreAfterBar = FALSE
)

saveRDS(txi, file.path(OUT, "tximport.rds"))

cat("\n=== MATRIX VALIDATION ===\n")

expected_genes <- unique(tx2gene$gene_id)

for (name in c("counts", "abundance", "length")) {

    m <- txi[[name]]

    cat("\nMatrix:", name, "\n")
    cat("Dimensions:", dim(m), "\n")
    cat("Nonfinite values:", sum(!is.finite(m)), "\n")
    cat("Negative values:", sum(m < 0, na.rm = TRUE), "\n")

    stopifnot(
        identical(dim(m), c(85308L, 8L)),
        !anyDuplicated(rownames(m)),
        setequal(rownames(m), expected_genes),
        identical(colnames(m), rownames(samples)),
        identical(dimnames(m), dimnames(txi$counts))
    )
}

stopifnot(
    identical(txi$countsFromAbundance, "no"),
    all(is.finite(txi$counts)),
    all(txi$counts >= 0),
    all(is.finite(txi$abundance)),
    all(txi$abundance >= 0)
)

cat("\n=== EFFECTIVE LENGTH VALIDATION ===\n")

invalid <- which(
    !is.finite(txi$length) | txi$length <= 0,
    arr.ind = TRUE
)

cat("Invalid effective lengths:", nrow(invalid), "\n")

if (nrow(invalid) > 0) {

    diagnostic <- data.frame(
        gene_id = rownames(txi$length)[invalid[, 1]],
        sample = colnames(txi$length)[invalid[, 2]],
        effective_length = txi$length[invalid],
        estimated_count = txi$counts[invalid],
        abundance = txi$abundance[invalid]
    )

    write.table(
        diagnostic,
        file.path(OUT, "invalid_effective_lengths.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    print(head(diagnostic, 20))

    stop("Invalid effective lengths: review required")
}

cat("Minimum effective length:", min(txi$length), "\n")
cat("Maximum effective length:", max(txi$length), "\n")
cat("Effective lengths: PASS\n")

cat("\n=== CONSTRUCTING DESEQDATASET ===\n")

dds <- DESeqDataSetFromTximport(
    txi,
    colData = samples,
    design = ~ subject + condition
)

stopifnot(
    identical(dim(dds), c(85308L, 8L)),
    identical(rownames(dds), rownames(txi$counts)),
    identical(colnames(dds), rownames(samples)),
    all(counts(dds) == round(txi$counts)),
    "avgTxLength" %in% assayNames(dds),
    identical(
        assays(dds)[["avgTxLength"]],
        txi$length
    ),
    is.null(sizeFactors(dds)),
    is.null(normalizationFactors(dds))
)

print(dds)

cat("\n=== EXPORTING MATRICES ===\n")

write_matrix <- function(m, filename) {

    output <- data.frame(
        gene_id = rownames(m),
        m,
        check.names = FALSE
    )

    write.table(
        output,
        file.path(OUT, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write_matrix(txi$counts, "gene_estimated_counts.tsv")
write_matrix(txi$abundance, "gene_tpm.tsv")
write_matrix(txi$length, "gene_effective_lengths.tsv")
write_matrix(counts(dds), "gene_rounded_counts.tsv")

write.table(
    samples,
    file.path(OUT, "sample_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

saveRDS(dds, file.path(OUT, "dds_unfitted.rds"))

capture.output(
    sessionInfo(),
    file = file.path(OUT, "sessionInfo.txt")
)

capture.output(
    print(getFromNamespace("replaceMissingLength", "tximport")),
    file = file.path(OUT, "tximport_length_handling.txt")
)

cat("\n=== AGGREGATION SUMMARY ===\n")

print(data.frame(
    sample = colnames(txi$counts),
    estimated_counts = colSums(txi$counts),
    rounded_counts = colSums(counts(dds)),
    total_tpm = colSums(txi$abundance),
    min_effective_length = apply(txi$length, 2, min)
))

cat("All-zero genes:", sum(rowSums(txi$counts) == 0), "\n")
cat("Design:", deparse(design(dds)), "\n")
cat("Design rank:", qr(design_matrix)$rank, "\n")
cat("Output:", OUT, "\n")
cat("=== AGGREGATION COMPLETED: FINAL AUDIT PENDING ===\n")
