# Checkpoint 1 metadata and synthetic tie-preprocessing ONLY.
# No study ranking, annotation export, enrichment test, or gene module.
options(width = 120)
cat("Task 1.4 — installed R / GO / GSEA metadata\n")
cat("UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("R:", R.version.string, "\n")
packages <- c("clusterProfiler","org.Hs.eg.db","GO.db","AnnotationDbi","DOSE","fgsea","BiocParallel")
available <- setNames(vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)), packages)
for (p in packages) {
  cat(p, if (available[[p]]) as.character(packageVersion(p)) else "MISSING", "\n")
}
if (!all(available)) quit(status = 2L)
cat("\n=== org.Hs.eg.db metadata ===\n")
print(AnnotationDbi::metadata(org.Hs.eg.db::org.Hs.eg.db))
cat("\n=== GO.db metadata ===\n")
print(AnnotationDbi::metadata(GO.db::GO.db))
want <- c("ENSEMBL","GOALL","ONTOLOGYALL","ENTREZID")
cols <- AnnotationDbi::columns(org.Hs.eg.db::org.Hs.eg.db)
keys <- AnnotationDbi::keytypes(org.Hs.eg.db::org.Hs.eg.db)
cat("Columns available:", paste(intersect(want, cols), collapse = ", "), "\n")
cat("Columns missing:", paste(setdiff(want, cols), collapse = ", "), "\n")
cat("ENSEMBL keytype available:", "ENSEMBL" %in% keys, "\n")
cat("ENTREZID keytype available:", "ENTREZID" %in% keys, "\n")
cat("\n=== clusterProfiler::GSEA formals ===\n")
print(formals(clusterProfiler::GSEA))
cat("\n=== fgsea::fgseaMultilevel formals ===\n")
print(formals(fgsea::fgseaMultilevel))
cat("\n=== BiocParallel serial backend ===\n")
print(BiocParallel::SerialParam())
cat("\n=== Relevant installed engine code ===\n")
inspect <- function(pkg, fname) {
  ns <- asNamespace(pkg)
  if (!exists(fname, envir = ns, inherits = FALSE)) {
    cat(pkg, fname, ": not found in namespace\n")
    return(invisible(NULL))
  }
  f <- get(fname, envir = ns, inherits = FALSE)
  if (!is.function(f)) return(invisible(NULL))
  code <- deparse(body(f), width.cutoff = 100L)
  idx <- grep("seed|RNG|fgsea|sort[(]|pAdjust|p.adjust|eps|nPermSimple|BPPARAM|scoreType|nproc|GSEA_internal|by[[:space:]]*==", code, ignore.case = TRUE)
  cat("\n", pkg, "::", fname, "\n", sep = "")
  if (!length(idx)) cat("No matching engine lines\n")
  for (i in idx) cat(sprintf("%03d %s\n", i, code[i]))
  invisible(NULL)
}
inspect("clusterProfiler", "GSEA")
inspect("DOSE", "GSEA_internal")
inspect("DOSE", "GSEA_fgsea")
inspect("fgsea", "fgseaMultilevel")
inspect("fgsea", "preparePathwaysAndStats")
cat("\n=== Synthetic tie preprocessing only ===\n")
ns <- asNamespace("fgsea")
prepare <- get("preparePathwaysAndStats", envir = ns)
cases <- list(
  alphabetical = c(A = 2, B = 2, C = -1, D = -2),
  reverse_ties = c(B = 2, A = 2, D = -1, C = -1),
  zero_ties = c(A = 2, C = 0, B = 0, D = -2)
)
all_orders_ok <- TRUE
for (case in names(cases)) {
  toy <- cases[[case]]
  expected <- names(toy)
  result <- prepare(
    pathways = list(toy_set = c("A", "C")),
    stats = toy, minSize = 1L, maxSize = 4L,
    gseaParam = 1, scoreType = "std"
  )
  actual <- names(result$stats)
  cat("\nCASE:", case, "\n")
  cat("Expected: "); dput(expected)
  cat("Actual:   "); dput(actual)
  cat("Identical:", identical(expected, actual), "\n")
  same_order <- length(expected) == length(actual) &&
      isTRUE(all(expected == actual))
  cat("Same order:", same_order, "\n")
  all_orders_ok <- all_orders_ok && same_order
}
cat("\n=== Backend configuration ===\n")
print(body(get("setUpBPPARAM", envir = ns)))
cat("\nNo enrichment analysis performed.\n")
if (!all_orders_ok) quit(status = 4L)
cat("\n=== Session info ===\n")
print(sessionInfo())
cat("\nMetadata and preprocessing only. No scientific GSEA executed.\n")
if (!all(want %in% cols) || !"ENSEMBL" %in% keys || !"ENTREZID" %in% keys) quit(status = 3L)
