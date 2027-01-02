suppressPackageStartupMessages(library(DESeq2))

data_dir <- file.path(Sys.getenv("HOME"), "bioinfo_data")
output_dir <- file.path(data_dir, "derived/dea/task_3.5")

res <- readRDS(
    file.path(data_dir, "derived/dea/task_3.3/wald_results.rds")
)

D <- read.delim(file.path(output_dir, "D.tsv"))
R <- read.delim(file.path(output_dir, "R.tsv"))

D_ids <- readLines(file.path(output_dir, "D_gene_ids.txt"))
R_scores <- read.delim(file.path(output_dir, "R_scores.tsv"))

top20 <- read.delim(
    file.path(data_dir, "derived/dea/task_3.4/top20_deg.tsv")
)

source <- data.frame(
    gene_id = rownames(res),
    baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj
)

# Compare numeric values while allowing TSV rounding.
same_numeric <- function(x, y, tolerance = 1e-12) {
    x <- as.numeric(x)
    y <- as.numeric(y)

    if (length(x) != length(y)) return(FALSE)
    if (!identical(is.na(x), is.na(y))) return(FALSE)

    keep <- !is.na(x)
    x <- x[keep]
    y <- y[keep]

    if (!all(is.finite(x)) || !all(is.finite(y))) {
        return(FALSE)
    }

    all(abs(x - y) <= tolerance * pmax(abs(x), abs(y)))
}

cat("=== SOURCE VALIDATION ===\n")

stopifnot(
    nrow(source) == 18924L,
    !anyNA(source$gene_id),
    !anyDuplicated(source$gene_id)
)

cat("\n=== INDEPENDENT D VALIDATION ===\n")

expected_D <- source[
    is.finite(source$padj) & source$padj < 0.05, ]

expected_D <- expected_D[order(
    expected_D$padj,
    expected_D$pvalue,
    expected_D$gene_id,
    method = "radix"
), ]

stopifnot(
    nrow(D) == 493L,
    !anyDuplicated(D$gene_id),
    identical(D$gene_id, expected_D$gene_id),
    identical(D_ids, D$gene_id),
    all(D$log2FoldChange != 0),
    all(D$direction == ifelse(
        expected_D$log2FoldChange > 0,
        "Upregulated", "Downregulated"
    ))
)

for (column in c(
    "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj"
)) {
    stopifnot(same_numeric(D[[column]], expected_D[[column]]))
}

cat("PASS: D identities, ordering and statistics\n")

cat("\n=== INDEPENDENT R VALIDATION ===\n")

eligible <- is.finite(source$stat) &
    is.finite(source$pvalue) &
    source$pvalue >= 0 &
    source$pvalue <= 1 &
    grepl("^ENSG[0-9]{11}$", source$gene_id)

expected_R <- source[eligible, ]

expected_R <- expected_R[order(
    -expected_R$stat,
    expected_R$gene_id,
    method = "radix"
), ]

stopifnot(
    nrow(R) == 18924L,
    !anyDuplicated(R$gene_id),
    identical(R$gene_id, expected_R$gene_id),
    all(R$rank == seq_len(nrow(R))),
    all(diff(R$stat) <= 0),
    identical(R_scores$gene_id, R$gene_id),
    identical(as.numeric(R_scores$stat), as.numeric(R$stat)),
    identical(as.numeric(R$stat), as.numeric(expected_R$stat))
)

for (column in c(
    "stat", "pvalue", "padj", "log2FoldChange"
)) {
    stopifnot(same_numeric(R[[column]], expected_R[[column]]))
}

cat("PASS: R identities, ranking and statistics\n")

cat("\n=== CROSS-DATASET RECONCILIATION ===\n")

stopifnot(
    all(D$gene_id %in% R$gene_id),
    setequal(
        D$gene_id,
        R$gene_id[is.finite(R$padj) & R$padj < 0.05]
    ),
    sum(is.na(R$padj)) == 1468L,
    setequal(
        R$gene_id[is.na(R$padj)],
        source$gene_id[is.na(source$padj)]
    ),
    identical(head(D$gene_id, 20L), top20$gene_id),
    same_numeric(head(D$padj, 20L), top20$padj),
    same_numeric(
        head(D$log2FoldChange, 20L),
        top20$log2FoldChange
    )
)

cat("PASS: D is a subset of R\n")
cat("PASS: all independent-filtered genes retained\n")
cat("PASS: top 20 reconciled with task 3.4\n")

cat("\n=== TIE AUDIT ===\n")

runs <- rle(expected_R$stat)

cat("Distinct original Wald scores:",
    length(runs$values), "\n")
cat("Tie groups:", sum(runs$lengths > 1), "\n")
cat("Genes involved in ties:",
    sum(runs$lengths[runs$lengths > 1]), "\n")
cat("Repeated scores beyond first occurrence:",
    sum(duplicated(expected_R$stat)), "\n")
cat("Repeated scores after TSV export:",
    sum(duplicated(R$stat)), "\n")
cat("Largest tie group:", max(runs$lengths), "\n")

cat("\n=== FINAL SUMMARY ===\n")

cat("D:", nrow(D), "\n")
cat("R:", nrow(R), "\n")
cat("R outside D:", sum(!R$gene_id %in% D$gene_id), "\n")
cat("Missing padj retained:", sum(is.na(R$padj)), "\n")

cat("\nPASS: independent D and R validation completed\n")
