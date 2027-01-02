suppressPackageStartupMessages(library(DESeq2))

input <- file.path(
    Sys.getenv("HOME"),
    "bioinfo_data/derived/dea/task_3.1/dds_filtered_unfitted.rds"
)

output_dir <- file.path(
    Sys.getenv("HOME"),
    "bioinfo_data/derived/dea/task_3.3"
)

cat("=== SOFTWARE VALIDATION ===\n")

stopifnot(
    as.character(packageVersion("DESeq2")) == "1.50.2",
    as.character(getRversion()) == "4.5.3"
)

dds <- readRDS(input)

cat("\n=== INPUT VALIDATION ===\n")

stopifnot(
    identical(dim(dds), c(18924L, 8L)),
    identical(levels(dds$condition), c("pre", "post")),
    all(table(dds$subject, dds$condition) == 1L),
    identical(
        attr(terms(design(dds)), "term.labels"),
        c("subject", "condition")
    ),
    is.null(sizeFactors(dds)),
    is.null(normalizationFactors(dds)),
    is.null(dispersions(dds))
)

print(dim(dds))
print(design(dds))

cat("\n=== DESEQ2 MODEL FITTING ===\n")

dds_fit <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    betaPrior = FALSE,
    parallel = FALSE,
    quiet = FALSE
)

cat("\n=== FIT VALIDATION ===\n")

stopifnot(
    identical(dim(dds_fit), dim(dds)),
    identical(dimnames(dds_fit), dimnames(dds)),
    identical(counts(dds_fit), counts(dds)),
    identical(
        assays(dds_fit)[["avgTxLength"]],
        assays(dds)[["avgTxLength"]]
    )
)

cat("\n=== NORMALIZATION FACTORS ===\n")

nf <- normalizationFactors(dds_fit)

stopifnot(
    !is.null(nf),
    identical(dim(nf), dim(dds)),
    all(is.finite(nf)),
    all(nf > 0)
)

print(summary(as.vector(nf)))

cat("\n=== DISPERSION ESTIMATION ===\n")

actual_fit <- attr(
    dispersionFunction(dds_fit),
    "fitType"
)

cat("Requested fit: parametric\n")
cat("Actual fit:", actual_fit, "\n")

disp <- dispersions(dds_fit)
print(summary(disp))

invalid_disp <- sum(!is.finite(disp) | disp <= 0)

cat("Invalid dispersions:", invalid_disp, "\n")

cat("\n=== MODEL COEFFICIENTS ===\n")

coefficients <- resultsNames(dds_fit)
print(coefficients)

stopifnot(
    "condition_post_vs_pre" %in% coefficients
)

cat("\n=== MODEL CONVERGENCE ===\n")

beta_conv <- mcols(dds_fit)$betaConv

stopifnot(
    !is.null(beta_conv),
    length(beta_conv) == nrow(dds_fit)
)

print(table(beta_conv, useNA = "always"))

nonconverged <- sum(is.na(beta_conv) | !beta_conv)

cat("Non-converged or unknown:", nonconverged, "\n")

cat("\n=== ORIGINAL DATASET VALIDATION ===\n")

stopifnot(
    is.null(sizeFactors(dds)),
    is.null(normalizationFactors(dds)),
    is.null(dispersions(dds))
)

cat("PASS: original dataset remains unfitted\n")

saveRDS(
    dds_fit,
    file.path(output_dir, "dds_fitted.rds")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "sessionInfo.txt")
)

cat("\n=== FINAL VALIDATION ===\n")
cat("PASS: fitted dataset saved\n")
cat("PASS: paired design preserved\n")
cat("PASS: post/pre coefficient verified\n")
cat("PASS: counts and effective lengths preserved\n")

if (!identical(actual_fit, "parametric") ||
    invalid_disp > 0 || nonconverged > 0) {
    cat("REVIEW REQUIRED: model diagnostics or fit fallback\n")
} else {
    cat("PASS: model diagnostics\n")
}

cat("No results extraction or LFC shrinkage performed\n")
