# GO Biological Process dot plot for nuclear receptor inhibitors
# Source archive: ../261130/code/Fig4h_plot.R
# Inputs: ../data/bulk_RNAseq/ (external / supplied input tables)
# Figures: ../results/bulk_RNAseq/Fig4/
# Generated tables: ../intermediate/bulk_RNAseq/Fig4/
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
PLOT_DATA_DIR    <- file.path(SCRIPT_DIR, INTERMEDIATE_DIR, "bulk_RNAseq", "Fig4")
RESULTS_DIR      <- file.path(SCRIPT_DIR, "../results", "bulk_RNAseq", "Fig4")
dir.create(PLOT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis code ----
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


save_plot <- function(p, name, width = 7, height = 7, dpi = 150) {
  pdf(file.path(RESULTS_DIR, paste0(name, ".pdf")), width = width, height = height)
  print(p); dev.off()
  png(file.path(RESULTS_DIR, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(p); dev.off()
}

read_group <- function(term_file, enrich_file, cluster) {
  terms <- read.csv(term_file)
  if ("GOBP_term" %in% names(terms)) terms$ID <- terms$GOBP_term
  if (!"ID" %in% names(terms)) names(terms)[1] <- "ID"
  enrich <- read.csv(enrich_file)
  if (!"ID" %in% names(enrich)) names(enrich)[1] <- "ID"
  terms %>%
    left_join(enrich %>% select(ID, generatio = GeneRatio, count = Count,
                               Gene = geneID, pvalue), by = "ID") %>%
    select(pathway = Description, generatio, pvalue, count, Gene) %>%
    separate(generatio, into = c("numerator", "denominator"), sep = "/",
             convert = TRUE) %>%
    mutate(generatio = numerator / denominator, cluster = cluster,
           log10_padj = -log10(pvalue)) %>%
    select(-numerator, -denominator) %>%
    filter(!is.na(count), !is.na(generatio))
}

plot_data <- bind_rows(
  read_group(file.path(INPUT_DIR, "Fig4h_p2_up_2.csv"),
             file.path(INPUT_DIR, "Fig4h_1_RNA_6C_up_Pathways.csv"), "mHep-P"),
  read_group(file.path(INPUT_DIR, "Fig4h_p2_up_2.csv"),
             file.path(INPUT_DIR, "Fig4h_3_ERRi_vs_mHep_down_genes_GOBP.csv"), "Erri"),
  read_group(file.path(INPUT_DIR, "Fig4h_p2_up_2.csv"),
             file.path(INPUT_DIR, "Fig4h_3_G6471_PPARa_inhibitor_vs_mHep_down_genes_GOBP.csv"),
             "PPARai"),
  read_group(file.path(INPUT_DIR, "Fig4h_p2_up_2.csv"),
             file.path(INPUT_DIR, "Fig4h_3_G9662_PPARr_inhibitor_vs_mHep_down_genes_GOBP.csv"),
             "PPARri")
)
write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig4h_plot_data.csv"), row.names = FALSE)

plot_data$cluster <- factor(plot_data$cluster,
                            levels = c("mHep-P", "PPARai", "PPARri", "Erri"))
p <- ggplot(plot_data, aes(cluster, pathway, size = count, fill = log10_padj)) +
  geom_point(shape = 21, color = "black") +
  scale_fill_gradient(low = "#b4d9ec", high = "#8eaad1") +
  scale_size_continuous(range = c(3, 12),
                        breaks = c(min(plot_data$count), median(plot_data$count),
                                   max(plot_data$count)), name = "Gene Count") +
  labs(title = "Dotplot of GO Terms", x = "Group", y = "Description",
       fill = "-logP", size = "Count") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black"))

save_plot(p, "Fig4h", width = 7, height = 7)
