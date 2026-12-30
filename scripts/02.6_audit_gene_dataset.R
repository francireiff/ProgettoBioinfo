suppressPackageStartupMessages({
    library(DESeq2)
})

options(digits = 16)

DATA <- file.path(path.expand("~"), "bioinfo_data")
ROOT <- file.path(DATA, "derived/gene_level/task_2.6")
WORK <- file.path(ROOT, "pending_aggregation")

txi <- readRDS(file.path(WORK, "tximport.rds"))
dds <- readRDS(file.path(WORK, "dds_unfitted.rds"))

inventory <- read.delim(
    "config/02.5_quantification_inventory.tsv",
    colClasses = "character"
)

mapping <- read.delim(
    file.path(ROOT, "tx2gene", "tx2gene.tsv"),
    colClasses = "character"
)

provenance <- read.delim(
    file.path(
        ROOT, "tx2gene", "transcript_gene_provenance.tsv"
    ),
    colClasses = "character"
)

genes <- rownames(txi$counts)
samples <- colnames(txi$counts)

compare_numeric <- function(observed, expected, label) {

    stopifnot(
        identical(dim(observed), dim(expected)),
        all(is.finite(observed)),
        all(is.finite(expected))
    )

    difference <- abs(observed - expected)

    tolerance <- 1e-8 + 1e-10 * abs(expected)

    if (any(difference > tolerance)) {
        stop(paste("Numeric reconciliation failed:", label))
    }

    max(difference)
}

cat("=== DATASET IDENTITY ===\n")

stopifnot(
    length(genes) == 85308,
    length(samples) == 8,
    identical(samples, inventory$geo_sample),
    identical(samples, colnames(dds)),
    identical(genes, rownames(dds)),
    setequal(genes, mapping$gene_id),
    !anyDuplicated(mapping$transcript_id),
    !anyDuplicated(genes),
    identical(txi$countsFromAbundance, "no")
)

metadata <- as.data.frame(colData(dds))

stopifnot(
    identical(as.character(metadata$subject), inventory$subject_id),
    identical(as.character(metadata$condition), inventory$condition),
    identical(as.character(metadata$sra_run), inventory$sra_run),
    identical(levels(metadata$condition), c("pre", "post")),
    all(table(metadata$subject, metadata$condition) == 1)
)

cat("Sample identity and order: PASS\n")

cat("\n=== INDEPENDENT GENE-LEVEL RECONCILIATION ===\n")

weighted_lengths <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = length(samples),
    dimnames = list(genes, samples)
)

unweighted_length_sums <- weighted_lengths

gene_index <- match(mapping$gene_id, genes)

stopifnot(!anyNA(gene_index))

transcripts_per_gene <- tabulate(
    gene_index,
    nbins = length(genes)
)

stopifnot(all(transcripts_per_gene > 0))

audit <- vector("list", length(samples))

for (i in seq_along(samples)) {

    path <- file.path(DATA, inventory$quant_sf_path[i])

    q <- read.delim(
        path,
        check.names = FALSE,
        colClasses = c(
            "character", "numeric", "numeric",
            "numeric", "numeric"
        )
    )

    stopifnot(
        nrow(q) == nrow(mapping),
        !anyDuplicated(q$Name),
        setequal(q$Name, mapping$transcript_id),
        all(is.finite(q$EffectiveLength)),
        all(q$EffectiveLength >= 0),
        all(is.finite(q$NumReads)),
        all(q$NumReads >= 0),
        all(is.finite(q$TPM)),
        all(q$TPM >= 0)
    )

    idx <- match(q$Name, mapping$transcript_id)
    gene_id <- mapping$gene_id[idx]

    sums <- rowsum(
        cbind(
            counts = q$NumReads,
            abundance = q$TPM,
            weighted = q$TPM * q$EffectiveLength,
            unweighted = q$EffectiveLength
        ),
        group = gene_id
    )

    sums <- sums[genes, , drop = FALSE]

    count_error <- compare_numeric(
        txi$counts[, i],
        sums[, "counts"],
        paste(samples[i], "counts")
    )

    tpm_error <- compare_numeric(
        txi$abundance[, i],
        sums[, "abundance"],
        paste(samples[i], "TPM")
    )

    weighted_lengths[, i] <-
        sums[, "weighted"] / sums[, "abundance"]

    unweighted_length_sums[, i] <- sums[, "unweighted"]

    count_sum <- sum(q$NumReads)
    tpm_sum <- sum(q$TPM)

    stopifnot(
        abs(count_sum - sum(txi$counts[, i])) < 1e-6,
        abs(tpm_sum - sum(txi$abundance[, i])) < 1e-6,
        abs(count_sum - as.numeric(
            inventory$total_estimated_counts[i]
        )) < 1e-6
    )

    audit[[i]] <- data.frame(
        sample = samples[i],
        subject = inventory$subject_id[i],
        condition = inventory$condition[i],
        transcript_counts = count_sum,
        gene_counts = sum(txi$counts[, i]),
        rounded_counts = sum(counts(dds)[, i]),
        rounding_delta = sum(counts(dds)[, i]) - count_sum,
        transcript_tpm = tpm_sum,
        gene_tpm = sum(txi$abundance[, i]),
        max_gene_count_error = count_error,
        max_gene_tpm_error = tpm_error,
        zero_count_genes = sum(txi$counts[, i] == 0),
        status = "PASS"
    )

    cat(
        "PASS", samples[i],
        "count error:", count_error,
        "TPM error:", tpm_error, "\n"
    )
}

audit <- do.call(rbind, audit)

cat("\n=== EFFECTIVE LENGTH RECONCILIATION ===\n")

missing <- is.nan(weighted_lengths)

stopifnot(
    identical(missing, txi$abundance == 0)
)

all_missing <- rowSums(missing) == ncol(weighted_lengths)

partial_missing <-
    rowSums(missing) > 0 & !all_missing

expected_lengths <- weighted_lengths

# Independent reconstruction for comparison only.
# No modification of tximport or DESeqDataSet objects.

for (i in which(partial_missing)) {

    valid <- weighted_lengths[i, !missing[i, ]]

    expected_lengths[i, missing[i, ]] <-
        exp(mean(log(valid)))
}

simple_means <-
    rowMeans(unweighted_length_sums) / transcripts_per_gene

expected_lengths[all_missing, ] <- simple_means[all_missing]

length_error <- compare_numeric(
    txi$length,
    expected_lengths,
    "effective lengths"
)

stopifnot(
    all(is.finite(txi$length)),
    all(txi$length > 0)
)

cat("Genes with partially zero TPM:", sum(partial_missing), "\n")
cat("Genes with entirely zero TPM:", sum(all_missing), "\n")
cat("Zero-TPM gene/sample combinations:", sum(missing), "\n")
cat("Maximum effective length discrepancy:", length_error, "\n")
cat("Effective length reconciliation: PASS\n")

cat("\n=== SUB-K TRANSCRIPT TRACEABILITY ===\n")

sub_k <- provenance$sub_k == "1"

sub_k_genes <- unique(
    provenance$gene_id_stable[sub_k]
)

sub_k_only <- setdiff(
    sub_k_genes,
    provenance$gene_id_stable[!sub_k]
)

stopifnot(
    sum(sub_k) == 65,
    all(txi$counts[sub_k_only, , drop = FALSE] == 0),
    all(txi$abundance[sub_k_only, , drop = FALSE] == 0)
)

cat("Sub-k transcripts:", sum(sub_k), "\n")
cat("Genes containing sub-k transcripts:", length(sub_k_genes), "\n")
cat("Genes containing exclusively sub-k transcripts:",
    length(sub_k_only), "\n")

cat("\n=== DESEQDATASET VALIDATION ===\n")

stopifnot(
    identical(dim(dds), c(85308L, 8L)),
    identical(
        assays(dds)[["avgTxLength"]],
        txi$length
    ),
    all(counts(dds) == round(txi$counts)),
    is.integer(counts(dds)),
    is.null(sizeFactors(dds)),
    is.null(normalizationFactors(dds)),
    is.null(dispersions(dds)),
    identical(
        all.vars(design(dds)),
        c("subject", "condition")
    )
)

design_matrix <- model.matrix(
    design(dds),
    data = metadata
)

stopifnot(
    qr(design_matrix)$rank == 5,
    "conditionpost" %in% colnames(design_matrix)
)

cat("DESeqDataSet: PASS\n")
cat("Statistical model not fitted: PASS\n")

cat("\n=== EXPORTED MATRIX VALIDATION ===\n")

expected_exports <- list(
    "gene_estimated_counts.tsv" = txi$counts,
    "gene_tpm.tsv" = txi$abundance,
    "gene_effective_lengths.tsv" = txi$length,
    "gene_rounded_counts.tsv" = counts(dds)
)

for (filename in names(expected_exports)) {

    x <- read.delim(
        file.path(WORK, filename),
        check.names = FALSE,
        row.names = 1
    )

    x <- as.matrix(x)

    expected <- expected_exports[[filename]]

    stopifnot(identical(dimnames(x), dimnames(expected)))

    error <- compare_numeric(x, expected, filename)

    cat("PASS", filename, "maximum error:", error, "\n")
}

exported_samples <- read.delim(
    file.path(WORK, "sample_metadata.tsv"),
    colClasses = "character"
)

stopifnot(
    identical(exported_samples$geo_sample, samples),
    identical(exported_samples$sra_run, inventory$sra_run),
    identical(exported_samples$subject, inventory$subject_id),
    identical(exported_samples$condition, inventory$condition)
)

cat("\n=== FINAL AUDIT SUMMARY ===\n")

print(audit)

summary <- data.frame(
    metric = c(
        "samples",
        "biological_pairs",
        "transcripts",
        "genes",
        "all_zero_count_genes",
        "all_zero_tpm_genes",
        "partial_zero_tpm_genes",
        "zero_tpm_gene_sample_cells",
        "sub_k_transcripts",
        "genes_with_sub_k_transcripts",
        "sub_k_only_genes",
        "invalid_effective_lengths",
        "maximum_length_reconciliation_error",
        "design_rank",
        "residual_degrees_of_freedom",
        "status"
    ),
    value = c(
        length(samples),
        4,
        nrow(mapping),
        length(genes),
        sum(rowSums(txi$counts) == 0),
        sum(all_missing),
        sum(partial_missing),
        sum(missing),
        sum(sub_k),
        length(sub_k_genes),
        length(sub_k_only),
        0,
        length_error,
        qr(design_matrix)$rank,
        nrow(design_matrix) - qr(design_matrix)$rank,
        "PASS"
    )
)

print(summary, row.names = FALSE)

write.table(
    audit,
    file.path(WORK, "aggregation_audit.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    summary,
    file.path(WORK, "aggregation_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("=== GENE DATASET AUDIT PASSED ===\n")
