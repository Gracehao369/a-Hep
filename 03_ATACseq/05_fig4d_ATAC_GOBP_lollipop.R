# GO Biological Process enrichment of ATAC up/down genes
# Source archive: ../../261130/code/Fig4d_plot.R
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
  library(tidyr)
  library(ggplot2)
  library(ggnewscale)
})


save_plot <- function(p, name, width = 7, height = 7, dpi = 150) {
  pdf(file.path(RESULTS_DIR, paste0(name, ".pdf")), width = width, height = height)
  print(p); dev.off()
  png(file.path(RESULTS_DIR, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(p); dev.off()
}

atac_up <- read.csv(file.path(INPUT_DIR, "Fig4d_ATAC_up.csv"))
names(atac_up)[1] <- "ID"
atac_up <- atac_up %>%
  left_join(read.csv(file.path(INPUT_DIR, "Fig4d_1_ATAC_6C_up_Pathways.csv")) %>%
              select(ID, generatio = GeneRatio, count = Count, Gene = geneID),
            by = "ID") %>%
  select(pathway = Description, generatio, pvalue = p1_atac_6C_up.pvalue,
         count, Gene) %>%
  separate(generatio, into = c("numerator", "denominator"), sep = "/",
           convert = TRUE) %>%
  mutate(generatio = numerator / denominator,
         cluster = "Upregulated", log10_padj = -log10(pvalue)) %>%
  select(-numerator, -denominator)

atac_down <- read.csv(file.path(INPUT_DIR, "Fig4d_ATAC_down.csv"))
names(atac_down)[2] <- "ID"
atac_down <- atac_down %>%
  left_join(read.csv(file.path(INPUT_DIR, "Fig4d_1_ATAC_6C_dn_Pathways.csv")) %>%
              select(ID, generatio = GeneRatio, count = Count, Gene = geneID),
            by = "ID") %>%
  select(pathway = Description, generatio, pvalue = p1_atac_6C_dn.pvalue,
         count, Gene) %>%
  separate(generatio, into = c("numerator", "denominator"), sep = "/",
           convert = TRUE) %>%
  mutate(generatio = numerator / denominator,
         cluster = "Downregulated", log10_padj = -log10(pvalue)) %>%
  select(-numerator, -denominator)

plot_data <- bind_rows(atac_up, atac_down)
write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig4d_plot_data.csv"), row.names = FALSE)

plot_data <- plot_data %>%
  mutate(cluster = factor(cluster, levels = c("Downregulated", "Upregulated"))) %>%
  arrange(cluster, generatio) %>%
  mutate(pathway = factor(pathway, levels = unique(pathway))) %>%
  na.omit()

p <- ggplot(plot_data, aes(generatio, pathway)) +
  geom_segment(aes(x = 0, xend = generatio, y = pathway, yend = pathway),
               color = "grey", linewidth = 0.5) +
  geom_point(data = subset(plot_data, cluster == "Upregulated"),
             aes(size = count, fill = log10_padj), shape = 21,
             color = "#FF0000", alpha = 0.8) +
  scale_fill_gradientn(colours = c("#FFCCCC", "#FF0000"),
                       name = "-Log10(p-value)",
                       limits = range(plot_data$log10_padj)) +
  new_scale_fill() +
  geom_point(data = subset(plot_data, cluster == "Downregulated"),
             aes(size = count, fill = log10_padj), shape = 21,
             color = "#8eaad1", alpha = 0.8) +
  scale_fill_gradientn(colours = c("#b4d9ec", "#8eaad1"),
                       name = "-Log10(p-value)",
                       limits = range(plot_data$log10_padj)) +
  scale_x_continuous(limits = c(0, 0.06), expand = c(0, 0)) +
  scale_size_continuous(range = c(3, 10), name = "Gene Count") +
  labs(x = "Generatio", y = "") +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black"),
        panel.grid = element_blank(),
        legend.position = "right")

save_plot(p, "Fig4d", width = 7, height = 7)
