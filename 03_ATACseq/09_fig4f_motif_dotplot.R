# Transcription factor motif enrichment dot plot
# Source archive: ../261130/code/Fig4f_motif_plot.R
# Inputs: ../data/ATACseq/ (external / supplied input tables)
# Figures: ../results/ATACseq/Fig4/
# Generated tables: ../intermediate/ATACseq/Fig4/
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
INPUT_DIR        <- file.path(SCRIPT_DIR, DATA_DIR, "ATACseq")
PLOT_DATA_DIR    <- file.path(SCRIPT_DIR, INTERMEDIATE_DIR, "ATACseq", "Fig4")
RESULTS_DIR      <- file.path(SCRIPT_DIR, "../results", "ATACseq", "Fig4")
dir.create(PLOT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis code ----
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})


save_plot <- function(p, name, width = 7, height = 7, dpi = 150) {
  pdf(file.path(RESULTS_DIR, paste0(name, ".pdf")), width = width, height = height)
  print(p); dev.off()
  png(file.path(RESULTS_DIR, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(p); dev.off()
}

plot_data <- read.csv(file.path(INPUT_DIR, "Fig4f_motif_dotplot_data.csv"),
                      colClasses = c(p_value = "character")) %>%
  mutate(log_p_value = -log10(as.numeric(p_value))) %>%
  arrange(desc(row_number())) %>%
  mutate(Group = factor(Group, levels = c("up", "down")),
         Gene = factor(Gene, levels = c(Gene[Group == "down"],
                                        Gene[Group == "up"])))

write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig4f_motif_plot_data.csv"), row.names = FALSE)

p <- ggplot(plot_data, aes(Group, Gene, size = count, color = log_p_value)) +
  geom_point() +
  scale_color_gradient(low = "yellow", high = "red") +
  scale_size(range = c(10, 15)) +
  scale_x_discrete(labels = c("up", "down")) +
  geom_vline(xintercept = 1.5, linetype = "solid", color = "black", linewidth = 0.5) +
  labs(x = "", y = "Gene", color = "-Log P-Value",
       size = "Percent of Targets Sequences with Motif") +
  theme_minimal() +
  theme(axis.text.y = element_text(angle = 0, hjust = 1),
        panel.grid = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
        panel.background = element_blank(),
        plot.background = element_rect(color = "black", linewidth = 1, fill = NA))

save_plot(p, "Fig4f_motif_dotplot", width = 6.2, height = 8)
