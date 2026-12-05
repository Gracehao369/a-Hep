# Joint RNA/ATAC log2FC scatter plot with highlighted genes
# Source archive: ../261130/code/Fig4e_plot.R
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
  library(ggrepel)
})


save_plot <- function(p, name, width = 7, height = 7, dpi = 150) {
  pdf(file.path(RESULTS_DIR, paste0(name, ".pdf")), width = width, height = height)
  print(p); dev.off()
  png(file.path(RESULTS_DIR, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(p); dev.off()
}

p_annot <- read.csv(file.path(INPUT_DIR, "Fig4e_6C-vs-5C_atac_DEG.202310.csv"))
p_annot <- p_annot[complete.cases(p_annot$symbol), ]
p_annot$sig <- "NotSig"
p_annot$sig[p_annot$atac_padj <= 0.05 & p_annot$atac_log2FoldChange > 0.5 &
            p_annot$rnaseq_padj <= 0.05 & p_annot$rnaseq_log2FoldChange > 0.5] <- "ATAC_up_RNA_up"
p_annot$sig[p_annot$atac_padj <= 0.05 & p_annot$atac_log2FoldChange > 0.5 &
            p_annot$rnaseq_padj <= 0.05 & p_annot$rnaseq_log2FoldChange < -0.5] <- "ATAC_up_RNA_down"
p_annot$sig[p_annot$atac_padj <= 0.05 & p_annot$atac_log2FoldChange < -0.5 &
            p_annot$rnaseq_padj <= 0.05 & p_annot$rnaseq_log2FoldChange > 0.5] <- "ATAC_down_RNA_up"
p_annot$sig[p_annot$atac_padj <= 0.05 & p_annot$atac_log2FoldChange < -0.5 &
            p_annot$rnaseq_padj <= 0.05 & p_annot$rnaseq_log2FoldChange < -0.5] <- "ATAC_down_RNA_down"
p_annot$sig <- factor(p_annot$sig,
  levels = c("ATAC_up_RNA_up", "ATAC_up_RNA_down",
             "ATAC_down_RNA_up", "ATAC_down_RNA_down", "NotSig"))

genes <- c("ABCB11", "ACE2", "BAAT", "CXCL12", "CYP3A4", "CYP7A1",
           "DUSP4", "DUSP6", "ENG", "EPHA2", "FRZB", "FZD7", "HES1",
           "MT2A", "NKD1", "SHH", "SLIT2")
p_annot$highlight <- p_annot$sig %in% c("ATAC_up_RNA_up", "ATAC_down_RNA_down") &
  p_annot$symbol %in% genes
p_annot <- p_annot %>%
  filter(!is.na(rnaseq_log2FoldChange), !is.na(atac_log2FoldChange))

plot_data <- p_annot %>%
  select(symbol, rnaseq_log2FoldChange, atac_log2FoldChange, sig, highlight)
label_data <- plot_data %>%
  filter(highlight) %>%
  group_by(symbol) %>%
  summarise(rnaseq_log2FoldChange = median(rnaseq_log2FoldChange),
            atac_log2FoldChange = median(atac_log2FoldChange), .groups = "drop")

write.csv(plot_data, file.path(PLOT_DATA_DIR, "Fig4e_plot_data.csv"), row.names = FALSE)
write.csv(label_data, file.path(PLOT_DATA_DIR, "Fig4e_label_data.csv"), row.names = FALSE)

p <- ggplot(plot_data, aes(rnaseq_log2FoldChange, atac_log2FoldChange)) +
  geom_point(data = subset(plot_data, !highlight), aes(color = sig),
             size = 0.6, alpha = 0.6) +
  geom_point(data = subset(plot_data, highlight), color = "yellow",
             size = 0.6, alpha = 0.6) +
  geom_text_repel(data = label_data, aes(label = symbol), color = "black",
                  size = 3.5, fontface = "bold", max.overlaps = 100,
                  box.padding = 0.4, segment.color = "gray50",
                  min.segment.length = 0) +
  scale_color_manual(values = c("#E11010", "lightgrey", "lightgrey",
                                "#084CB8", "lightgrey")) +
  geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  labs(x = "log2FC_RNA", y = "log2FC_ATAC") +
  theme_bw() + theme(panel.grid = element_blank())

save_plot(p, "Fig4e", width = 7, height = 7)
