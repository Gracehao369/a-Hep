# Expression heatmap comparing this study with published HLCs
# Source archive: ../261130/code/Fig2j_plot.R
# Inputs: ../data/bulk_RNAseq/ (external expression matrix)
# Figures: ../results/bulk_RNAseq/Fig2/
# Generated tables: ../intermediate/bulk_RNAseq/Fig2/
# Analysis and plotting parameters are unchanged from the source archive.

# Sample labels correspond to those in Fig. 2j as follows:
# iHp21-2, iHepD21-4 and iHp21-3 = fHep-pop
# mHep-H6, mHep-3 and mHep-H3 = midHep-pop
# stage30-4, stage31-4 and stage32-4 = aHep-pop
# H9-231129 and H9-231208 = aHep-agg
# asgr1_Clust0 = aHep
# PH-3 and PHH-5 = PHH-1 and PHH-2, respectively
# PHH (PY61 and PY51) = PHH_3 and PHH_4, respectively
# CS167_Hepatocytes and CS170_Hepatocytes = PHHpb-1 and PHHpb-2, respectively
# NFIA_clust3 = NFIA-3, NFIX_clust1 = NFIX-1
# Takebe_HCLO_PeriCentral_Hepatocytes = HCLO-PC
# Takebe_HCLO_PeriPortal_Hepatocytes = HCLO-PP
# 3D_S5_1 and 3D_S5_2 = 3D-S5-1 and 3D-S5-2, respectively
# dHHO (PY61 and PY51) = dHHO-1 and dHHO-2, respectively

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
  library(pheatmap)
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

df <- df %>%
  arrange(Category, desc(ratio))

top_1500 <- df %>%
  filter(Category == "Top_10%") %>%
  head(1500)

bottom_1500 <- df %>%
  filter(Category == "Bottom_10%") %>%
  tail(1500)

middle_1500 <- df %>%
  filter(Category == "Middle") %>%
  head(1500)

selected <- bind_rows(top_1500, bottom_1500, middle_1500)
plot_data <- selected %>%
  select(-ratio, -Category)

stopifnot(nrow(plot_data) == 4500, ncol(plot_data) == 28)

old_heatmap_column_order <- c(
  "PH-3",
  "PHH-5",
  "PHH_SMC",
  "CS167_Hepatocytes",
  "CS170_Hepatocytes",
  "asgr1_Clust0",
  "PHH_AQL",
  "PHH,PY61,Female,61 yr. [R1040]",
  "PHH,PY51,Male,51 yr. [R1161]",
  "NFIA_clust3",
  "NFIX_clust1",
  "Takebe_HCLO_PeriCentral_Hepatocytes",
  "Takebe_HCLO_PeriPortal_Hepatocytes",
  "iHp21-2",
  "iHepD21-4",
  "iHp21-3",
  "mHep-H6",
  "mHep-3",
  "mHep-H3",
  "stage30-4",
  "stage31-4",
  "stage32-4",
  "3D_S5_1",
  "3D_S5_2",
  "H9-231129",
  "H9-231208",
  "dHHO,PY61,Female,61 yr. [R1162]",
  "dHHO,PY51,Male,51 yr. [R1192]"
)

stopifnot(setequal(colnames(plot_data), old_heatmap_column_order))
plot_data <- plot_data[, old_heatmap_column_order, drop = FALSE]

write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig2j_heatmap_gene_matrix.csv"))
write.csv(
  data.frame(
    gene = rownames(selected),
    ratio = selected$ratio,
    Category = as.character(selected$Category)
  ),
  file.path(PLOT_DATA_DIR, "Fig2j_gene_selection.csv"),
  row.names = FALSE
)

heatmap_colors <- colorRampPalette(c("#070091", "white", "#d31a41"))(100)
heatmap_breaks <- seq(-2, 2, length.out = 100)

make_heatmap <- function(cluster_columns) {
  pheatmap(
    plot_data,
    show_colnames = TRUE,
    show_rownames = FALSE,
    scale = "row",
    cluster_rows = FALSE,
    cluster_cols = cluster_columns,
    clustering_distance_cols = "euclidean",
    clustering_method = "complete",
    fontsize_row = 12,
    fontsize_col = 7,
    color = heatmap_colors,
    breaks = heatmap_breaks,
    silent = TRUE
  )
}

save_heatmap <- function(p, stem) {
  pdf(file.path(RESULTS_DIR, paste0(stem, ".pdf")), width = 5.5, height = 6.5)
  grid::grid.newpage()
  grid::grid.draw(p$gtable)
  dev.off()

  png(
    file.path(RESULTS_DIR, paste0(stem, ".png")),
    width = 5.5,
    height = 6.5,
    units = "in",
    res = 150
  )
  grid::grid.newpage()
  grid::grid.draw(p$gtable)
  dev.off()
}

save_heatmap(make_heatmap(FALSE), "Fig2j")
save_heatmap(make_heatmap(TRUE), "Fig2j_column_cluster")
