# GO Biological Process enrichment for the Fig2j gene groups
# Source archive: ../261130/code/Fig2j_enrichment.R
# Inputs: ../data/bulk_RNAseq/ (external expression matrix)
# Figures: ../results/bulk_RNAseq/Fig2/
# Generated tables: ../intermediate/bulk_RNAseq/Fig2/
# Analysis and plotting parameters are unchanged from the source archive.

## ---- Locate this script (Rscript / R --file / source) ----
SCRIPT_DIR <- local({
  source_files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  cli_files <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_file <- if (length(source_files)) {
    tail(source_files, 1L)
  } else if (length(cli_files)) {
    sub("^--file=", "", cli_files[1L])
  } else {
    ""
  }
  # For interactive evaluation, use this script's directory as the working directory.
  if (nzchar(script_file)) dirname(normalizePath(script_file, mustWork = TRUE)) else getwd()
})

## ---- Paths (relative to this script; see ../data/261130_organization.md) ----
DATA_DIR         <- "../data"           # raw / external input files
INTERMEDIATE_DIR <- "../intermediate"   # objects produced by upstream notebooks / scripts
# Anchor relative paths to SCRIPT_DIR so Rscript / source also work from other directories.
INPUT_DIR        <- file.path(SCRIPT_DIR, DATA_DIR, "bulk_RNAseq")
PLOT_DATA_DIR    <- file.path(SCRIPT_DIR, INTERMEDIATE_DIR, "bulk_RNAseq", "Fig2")
RESULTS_DIR      <- file.path(SCRIPT_DIR, "../results", "bulk_RNAseq", "Fig2")
dir.create(PLOT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis code ----
suppressPackageStartupMessages({
  library(dplyr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
  library(DOSE)
})


input_file <- file.path(
  INPUT_DIR,
  "Fig2j_fig2.compare_w_other_studies.bulk_batch_removed_and_vst_transformed.csv"
)

a <- read.csv(input_file, row.names = 1, check.names = FALSE)
stopifnot(ncol(a) == 28)

ratio <- rowSums(a[, 3:11, drop = FALSE]) /
  rowSums(a[, -(3:11), drop = FALSE])

df <- a
df$ratio <- ratio
df$Category <- "Middle"
df$Category[df$ratio >= quantile(df$ratio, 0.70, na.rm = TRUE)] <- "Top_10%"
df$Category[df$ratio <= quantile(df$ratio, 0.30, na.rm = TRUE)] <- "Bottom_10%"
df$Category <- factor(df$Category,
                      levels = c("Top_10%", "Bottom_10%", "Middle"))
df <- df %>% arrange(Category, desc(ratio))

gene_sets <- list(
  top_GOBP = df %>% filter(Category == "Top_10%") %>% head(1500),
  Middle_GOBP = df %>% filter(Category == "Middle") %>% head(1500),
  Bottom_GOBP = df %>% filter(Category == "Bottom_10%") %>% tail(1500)
)

anno <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, keytype = "ENTREZID"),
  keytype = "ENTREZID",
  columns = c("GOALL", "ONTOLOGYALL")
)
anno <- anno[anno$ONTOLOGYALL == "BP" & !is.na(anno$GOALL),
             c("GOALL", "ENTREZID")]
anno <- unique(anno)

go_names <- AnnotationDbi::select(
  GO.db,
  keys = unique(anno$GOALL),
  columns = c("TERM", "ONTOLOGY")
)
go_names <- go_names[!is.na(go_names$TERM), c("GOID", "TERM")]

user_data <- new.env(parent = emptyenv())
assign(
  "PATHID2EXTID",
  split(as.character(anno$ENTREZID), as.character(anno$GOALL)),
  envir = user_data
)
assign(
  "EXTID2PATHID",
  split(as.character(anno$GOALL), as.character(anno$ENTREZID)),
  envir = user_data
)
assign(
  "PATHID2NAME",
  setNames(as.character(go_names$TERM), as.character(go_names$GOID)),
  envir = user_data
)

run_go_bp <- function(gene_df, output_file) {
  mapped <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = rownames(gene_df),
    keytype = "SYMBOL",
    columns = "ENTREZID"
  )
  genes <- unique(na.omit(mapped$ENTREZID))

  ego <- DOSE:::enricher_internal(
    gene = genes,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    minGSSize = 10,
    maxGSSize = 500,
    qvalueCutoff = 0.05,
    USER_DATA = user_data
  )
  ego <- setReadable(ego, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

  write.csv(ego@result, file = output_file, row.names = TRUE)
  invisible(ego)
}

for (name in names(gene_sets)) {
  run_go_bp(gene_sets[[name]],
            file.path(PLOT_DATA_DIR, paste0("Fig2j_", name, ".csv")))
}
