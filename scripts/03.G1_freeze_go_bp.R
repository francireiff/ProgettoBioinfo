suppressPackageStartupMessages(library(AnnotationDbi))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)

out <- args[1]
stopifnot(dir.exists(out))

write_tsv <- function(x, filename) {
    path <- file.path(out, filename)

    if (endsWith(path, ".gz")) {
        con <- gzfile(path, "wt")
        on.exit(close(con))
    } else {
        con <- path
    }

    write.table(
        x, con,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

# 1. Verify the approved annotation environment

expected <- c(
    "org.Hs.eg.db" = "3.22.0",
    "GO.db" = "3.22.0",
    "AnnotationDbi" = "1.72.0"
)

actual <- vapply(
    names(expected),
    function(x) as.character(packageVersion(x)),
    character(1)
)

stopifnot(
    identical(expected, actual),
    as.character(getRversion()) == "4.5.3"
)

orgdb <- org.Hs.eg.db::org.Hs.eg.db
godb <- GO.db::GO.db

org_meta <- AnnotationDbi::metadata(orgdb)
go_meta <- AnnotationDbi::metadata(godb)

meta_value <- function(metadata, name) {
    metadata$value[metadata$name == name]
}

stopifnot(
    meta_value(org_meta, "TAXID") == "9606",
    meta_value(org_meta, "GOSOURCEDATE") == "2025-07-22",
    meta_value(go_meta, "GOSOURCEDATE") == "2025-07-22",
    meta_value(org_meta, "ENSOURCEDATE") == "2025-Sep03",
    meta_value(org_meta, "GOEGSOURCEDATE") == "2025-Sep24"
)

write_tsv(org_meta, "orgdb_metadata.tsv")
write_tsv(go_meta, "godb_metadata.tsv")

write_tsv(
    data.frame(package = names(actual), version = unname(actual)),
    "package_versions.tsv"
)

# Record exact SQLite annotation database identities

db_paths <- c(
    orgdb = AnnotationDbi::dbfile(orgdb),
    godb = AnnotationDbi::dbfile(godb)
)

db_hashes <- vapply(db_paths, function(path) {
    result <- system2(
        "sha256sum",
        shQuote(path),
        stdout = TRUE
    )

    hash <- substr(result[1], 1, 64)
    stopifnot(grepl("^[0-9a-f]{64}$", hash))
    hash
}, character(1))

write_tsv(
    data.frame(
        database = names(db_paths),
        path = unname(db_paths),
        sha256 = unname(db_hashes)
    ),
    "annotation_database_checksums.tsv"
)

# 2. Load the complete, unfiltered reference gene universe

txi <- readRDS(file.path(
    Sys.getenv("HOME"),
    "bioinfo_data/derived/gene_level/task_2.6/validated",
    "tximport.rds"
))

genes <- sort(rownames(txi$counts), method = "radix")

stopifnot(
    length(genes) == 85308L,
    !anyNA(genes),
    !anyDuplicated(genes),
    all(grepl("^ENSG[0-9]{11}$", genes))
)

rm(txi)

# 3. Audit all Ensembl-Entrez candidate associations

present <- intersect(
    genes,
    keys(orgdb, keytype = "ENSEMBL")
)

mapping <- AnnotationDbi::select(
    orgdb,
    keys = present,
    keytype = "ENSEMBL",
    columns = "ENTREZID"
)

pairs <- unique(mapping[
    !is.na(mapping$ENTREZID) & nzchar(mapping$ENTREZID),
    c("ENSEMBL", "ENTREZID")
])

pairs <- pairs[
    order(pairs$ENSEMBL, pairs$ENTREZID, method = "radix"),
]

forward_counts <- table(pairs$ENSEMBL)

# Reverse uniqueness is evaluated over ALL candidate pairs,
# before excluding forward-ambiguous genes.

reverse_counts <- table(pairs$ENTREZID)

forward_unique <- names(
    forward_counts[forward_counts == 1L]
)

forward_ambiguous <- names(
    forward_counts[forward_counts > 1L]
)

shared_entrez <- names(
    reverse_counts[reverse_counts > 1L]
)

shared_genes <- unique(
    pairs$ENSEMBL[pairs$ENTREZID %in% shared_entrez]
)

ambiguous_and_shared <- intersect(
    forward_ambiguous, shared_genes
)

unique_and_shared <- intersect(
    forward_unique, shared_genes
)

strict_unique <- setdiff(
    forward_unique, shared_genes
)

stopifnot(
    length(present) == 42299L,
    nrow(pairs) == 47754L,
    length(forward_unique) == 41412L,
    length(forward_ambiguous) == 887L,
    length(shared_entrez) == 2546L,
    length(shared_genes) == 6042L,
    length(ambiguous_and_shared) == 546L,
    length(unique_and_shared) == 5496L,
    length(strict_unique) == 35916L
)

strict_mapping <- pairs[
    pairs$ENSEMBL %in% strict_unique,
]

stopifnot(
    !anyDuplicated(strict_mapping$ENSEMBL),
    !anyDuplicated(strict_mapping$ENTREZID)
)

write_tsv(pairs, "ensembl_entrez_candidates.tsv")
write_tsv(strict_mapping, "ensembl_entrez_accepted.tsv")

# 4. Extract propagated GO associations

go <- AnnotationDbi::select(
    orgdb,
    keys = strict_unique,
    keytype = "ENSEMBL",
    columns = c("GOALL", "ONTOLOGYALL", "EVIDENCEALL")
)

bp <- unique(go[
    !is.na(go$GOALL) &
    !is.na(go$ONTOLOGYALL) &
    go$ONTOLOGYALL == "BP",
    c("ENSEMBL", "GOALL", "ONTOLOGYALL", "EVIDENCEALL")
])

bp$ENTREZID <- strict_mapping$ENTREZID[
    match(bp$ENSEMBL, strict_mapping$ENSEMBL)
]

stopifnot(!anyNA(bp$ENTREZID))

# 5. Validate GO terms against the frozen ontology

candidate_terms <- unique(bp$GOALL)

known_terms <- intersect(
    candidate_terms,
    keys(godb, keytype = "GOID")
)

obsolete_terms <- AnnotationDbi::mappedkeys(
    GO.db::GOOBSOLETE
)

terms <- AnnotationDbi::select(
    godb,
    keys = known_terms,
    keytype = "GOID",
    columns = c("TERM", "ONTOLOGY")
)

stopifnot(!anyDuplicated(terms$GOID))

valid_terms <- unique(terms$GOID[
    !is.na(terms$TERM) &
    nzchar(terms$TERM) &
    !is.na(terms$ONTOLOGY) &
    terms$ONTOLOGY == "BP" &
    !terms$GOID %in% obsolete_terms
])

term_audit <- data.frame(
    GOID = sort(candidate_terms, method = "radix")
)

term_audit$TERM <- terms$TERM[
    match(term_audit$GOID, terms$GOID)
]

term_audit$ONTOLOGY <- terms$ONTOLOGY[
    match(term_audit$GOID, terms$GOID)
]

term_audit$status <- ifelse(
    term_audit$GOID %in% obsolete_terms, "obsolete",
    ifelse(
        !term_audit$GOID %in% known_terms, "missing_from_go_db",
        ifelse(
            term_audit$GOID %in% valid_terms,
            "accepted", "invalid_term_or_ontology"
        )
    )
)

bp$term_status <- term_audit$status[
    match(bp$GOALL, term_audit$GOID)
]

bp <- bp[order(
    bp$GOALL, bp$ENSEMBL, bp$EVIDENCEALL,
    method = "radix"
), ]

write_tsv(term_audit, "go_term_audit.tsv")
write_tsv(bp, "bp_annotation_provenance.tsv.gz")

# 6. Construct TERM2GENE and TERM2NAME

accepted_bp <- bp[bp$term_status == "accepted", ]

t2g <- unique(data.frame(
    term = accepted_bp$GOALL,
    gene = accepted_bp$ENSEMBL
))

t2g <- t2g[
    order(t2g$term, t2g$gene, method = "radix"),
]

t2n <- unique(data.frame(
    term = terms$GOID,
    name = terms$TERM
))

t2n <- t2n[t2n$term %in% t2g$term, ]
t2n <- t2n[order(t2n$term, method = "radix"), ]

# No gene-set size filtering is applied here.

stopifnot(
    nrow(t2g) == 1184692L,
    nrow(t2n) == 14863L,
    length(unique(t2g$gene)) == 17102L,
    !anyDuplicated(t2g),
    !anyDuplicated(t2n$term),
    setequal(t2g$term, t2n$term),
    all(t2g$gene %in% strict_unique),
    all(grepl("^GO:[0-9]{7}$", t2g$term))
)

write_tsv(t2g, "TERM2GENE.tsv")
write_tsv(t2n, "TERM2NAME.tsv")

# 7. Record gene-level exclusions and coverage

n_candidates <- tabulate(
    match(pairs$ENSEMBL, genes),
    nbins = length(genes)
)

gene_audit <- data.frame(
    gene = genes,
    entrez_candidates = n_candidates,
    shared_entrez = genes %in% shared_genes,
    bidirectional_unique = genes %in% strict_unique,
    annotated_bp = genes %in% t2g$gene
)

gene_audit$status <- ifelse(
    !genes %in% present, "absent_from_orgdb",
    ifelse(
        n_candidates == 0L, "no_entrez_mapping",
        ifelse(
            n_candidates > 1L, "forward_ambiguous",
            ifelse(
                genes %in% shared_genes,
                "reverse_ambiguous",
                ifelse(
                    genes %in% t2g$gene,
                    "accepted_annotated_bp",
                    "accepted_without_valid_bp"
                )
            )
        )
    )
)

write_tsv(gene_audit, "gene_mapping_audit.tsv")

summary <- data.frame(
    metric = c(
        "reference_genes",
        "genes_present_in_orgdb",
        "candidate_mapping_pairs",
        "forward_unique_genes",
        "forward_ambiguous_genes",
        "shared_entrez_ids",
        "genes_with_shared_entrez",
        "forward_ambiguous_and_reverse_shared",
        "forward_unique_and_reverse_shared",
        "bidirectional_unique_genes",
        "annotated_bp_genes",
        "bp_terms",
        "gene_term_pairs",
        "reference_coverage_pct"
    ),
    value = c(
        length(genes),
        length(present),
        nrow(pairs),
        length(forward_unique),
        length(forward_ambiguous),
        length(shared_entrez),
        length(shared_genes),
        length(ambiguous_and_shared),
        length(unique_and_shared),
        length(strict_unique),
        length(unique(t2g$gene)),
        nrow(t2n),
        nrow(t2g),
        100 * length(unique(t2g$gene)) / length(genes)
    )
)

write_tsv(summary, "coverage_summary.tsv")

# 8. Validate serialized deliverables

check_gene <- read.delim(
    file.path(out, "TERM2GENE.tsv"),
    colClasses = "character",
    quote = "",
    comment.char = ""
)

check_name <- read.delim(
    file.path(out, "TERM2NAME.tsv"),
    colClasses = "character",
    quote = "",
    comment.char = ""
)

rownames(t2g) <- NULL
rownames(t2n) <- NULL

stopifnot(
    identical(check_gene, t2g),
    identical(check_name, t2n)
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "sessionInfo.txt")
)

cat("\n=== G1 COVERAGE SUMMARY ===\n")
print(summary, row.names = FALSE)

cat("\n=== GENE MAPPING STATUS ===\n")
print(table(gene_audit$status))

cat("\n=== GO TERM STATUS ===\n")
print(table(term_audit$status))

cat("\n=== G1 VALIDATION ===\n")
cat("PASS: bidirectional mapping reconciliation\n")
cat("PASS: GO membership and term validation\n")
cat("PASS: serialized tables match original tables\n")
cat("PASS: no gene-set size filtering\n")
cat("PASS: no DEA or enrichment executed\n")

