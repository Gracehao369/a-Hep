# GO Biological Process bar plot for 6C ATAC changes
# Source archive: ../261130/code/Fig4f_6C_ATAC_plot.R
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


save_plot <- function(p, name, width = 7, height = 13, dpi = 120) {
  pdf(file.path(RESULTS_DIR, paste0(name, ".pdf")), width = width, height = height)
  print(p); dev.off()
  png(file.path(RESULTS_DIR, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(p); dev.off()
}

plot_data <- bind_rows(
  read.csv(file.path(INPUT_DIR, "Fig4f_6C_ATAC_ATAC_up.csv")) %>%
    mutate(up_down = "up"),
  read.csv(file.path(INPUT_DIR, "Fig4f_6C_ATAC_ATAC_down.csv")) %>%
    mutate(up_down = "down")
) %>%
  mutate(negLog10P = -LogP,
         Top5Symbols = sapply(strsplit(Symbols, ","),
                              function(x) paste(head(x, 5), collapse = ", ")),
         up_down = factor(up_down, levels = c("down", "up"))) %>%
  arrange(up_down, negLog10P)

write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig4f_6C_ATAC_plot_data.csv"), row.names = FALSE)
plot_data$Description <- factor(plot_data$Description,
                                levels = unique(plot_data$Description))

p <- ggplot(plot_data, aes(Description, negLog10P, fill = up_down)) +
  geom_bar(stat = "identity", position = position_dodge(width = 3), width = 0.55) +
  scale_fill_manual(values = c(up = "#991F22", down = "#00CED1")) +
  coord_flip() +
  geom_text(aes(label = Description), hjust = 1.1, size = 3, color = "white") +
  geom_text(aes(label = Top5Symbols), hjust = 0, size = 2.5, color = "black",
            y = 0, position = position_nudge(x = -0.5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "", y = "-log10(P-value)", title = "GO Biological Processes") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "bottom",
        panel.grid = element_blank(),
        axis.line = element_line(color = "black"))

save_plot(p, "Fig4f_6C_ATAC", width = 7, height = 13)
