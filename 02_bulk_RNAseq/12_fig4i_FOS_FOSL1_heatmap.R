# Gene log2FC heatmap for FOS/FOSL1 overexpression
# Source archive: ../261130/code/Fig4i_plot.R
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

data <- read.csv(file.path(INPUT_DIR, "Fig4i_0613Fig4_heatmap_fos_validation.csv"))
gene <- data[[1]]
data <- data[, 2:4]
data$Gene <- gene

long_data <- data %>%
  pivot_longer(cols = -Gene, names_to = "Comparison", values_to = "log2FC")
comparison_order <- c("mHep.P_vs_mHep.log2FC", "Fos_Dox_vs_Fos.log2FC",
                      "FosL_Dox_vs_FosL.log2FC")
genes <- c("BMP2", "CXCL12", "EGF", "ENG", "EPHA2", "FGFR1", "FOS",
           "FOSL1", "FURIN", "HEY2", "ITGA3", "PDGFA", "PDGFB", "SHH",
           "SNAI1", "TGFB3")
long_data <- long_data %>%
  mutate(Gene = factor(Gene, levels = rev(sort(genes))),
         Comparison = factor(Comparison, levels = comparison_order))
write.csv(long_data, file.path(PLOT_DATA_DIR, "Fig4i_plot_data.csv"), row.names = FALSE)

p <- ggplot(long_data, aes(Comparison, Gene)) +
  geom_point(aes(size = 5, color = log2FC), shape = 15) +
  scale_size_continuous(range = c(3, 12)) +
  scale_color_gradientn(colors = c("#5288bd", "#F8EBEB", "red"),
                        values = scales::rescale(c(-3, 0, 5.5)),
                        limits = c(-3, 5.5), name = "log2FC") +
  labs(x = "Comparison", y = "Gene") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_line(color = "grey80", linetype = "dashed"),
        axis.line = element_line(color = "black"))

save_plot(p, "Fig4i", width = 5, height = 7)
