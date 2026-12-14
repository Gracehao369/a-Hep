# Analysis code — Hao, Li *et al.*, *Small molecule-induced adult-like human hepatocytes from pluripotent stem cells*

This folder contains the Jupyter notebooks (R kernels) that generate the sequencing-based panels of the
main and Extended Data figures. Each notebook covers one analysis and is named `NN_figXX_<analysis>.ipynb`. Its first cell states the aim, the inputs and
the figure panels it produces; section headings inside the notebook name the panel drawn by the code below them.

## Data availability

| Data | Accession |
|---|---|
| Bulk RNA-seq (this study) | GEO **GSE221769** |
| ATAC-seq (this study) | GEO **GSE221768** |
| scRNA-seq of aHep-agg (this study) | GEO **GSE305738** |
| GeoMx DSP of repopulated nodules (this study) | GEO **GSE305598** |
| Mouse postnatal liver RNA-seq | GEO GSE58827 |
| Human hepatocyte ATAC-seq | GEO GSE165659 |
| Human liver scRNA-seq (MacParland *et al.*) | GEO GSE115469 |
| Human liver CD45⁻ cells (Guilliams *et al.*, Cell 2022) | GEO GSE192742 |
| Takebe HLO / HCLO (Reza *et al.*, Nature 2025) | GEO GSE141183 / GSE222648 |
| Ma *et al.*, Cell Stem Cell 2022 | GEO GSE185357 |
| Roy *et al.*, Nature 2025 | GEO GSE228249 |
| NFIX-/NFIA-Heps (Wesley *et al.*, Nat. Cell Biol. 2022) | see original publication |

`data/README.md` lists every input file the notebooks expect and where it comes from.

## Folder structure

```
organized_code/
├── 01_scRNAseq/        scRNA-seq of aHep-agg and integration with public datasets
├── 02_bulk_RNAseq/     bulk RNA-seq analyses
├── 03_ATACseq/         ATAC-seq analyses
├── 04_DSP/             GeoMx digital spatial profiling of repopulated liver nodules
├── 05_RT-qPCR/         RT–qPCR heatmap
├── data/               input files (see data/README.md)
├── intermediate/       objects written by upstream notebooks and read by downstream ones (created at run time)
└── results/            figure PDFs and source-data tables (created at run time)
```

All paths are relative to the notebook. They are set in the first code cell of each notebook (`DATA_DIR`,
`INTERMEDIATE_DIR`, `RESULTS_DIR`).

## Figure → notebook

| Figure panel | Notebook |
|---|---|
| Fig. 2c (transcriptome PCA) | `02_bulk_RNAseq/01_fig2c_bulkRNAseq_PCA.ipynb` |
| Fig. 2c (chromatin accessibility PCA) | `03_ATACseq/02_fig2c_ATAC_PCA.ipynb` (after `03_ATACseq/01_fig2c_ATAC_peak_count_matrix.ipynb`) |
| Fig. 2d, 2e | `01_scRNAseq/01_fig2d-e_aHep-agg_clustering.ipynb` |
| Fig. 2g | `01_scRNAseq/02_fig2g_edfig10_integration_with_human_liver.ipynb` |
| Fig. 2h, 2i, 2j | `02_bulk_RNAseq/02_fig2h-j_comparison_with_published_HLCs.ipynb` |
| Fig. 3j, 3k, 3l | `04_DSP/01_fig3j-l_edfig11j_DSP_nodules.ipynb` |
| Fig. 4a, 4c | `02_bulk_RNAseq/04_fig4a_fig4c_6C_component_withdrawal.ipynb` |
| Fig. 4d | `03_ATACseq/05_fig4d_ATAC_GOBP_lollipop.R` |
| Fig. 4e | `03_ATACseq/04_fig4e_RNA_vs_ATAC.ipynb` |
| Fig. 4f | `03_ATACseq/07_fig4f_RNA_ATAC_GOBP_barplot.R` |
| Fig. 4f | `03_ATACseq/08_fig4f_6C_ATAC_GOBP_barplot.R` |
| Fig. 4f | `03_ATACseq/09_fig4f_motif_dotplot.R` |
| Fig. 4g, 4h | `02_bulk_RNAseq/05_fig4g-h_nuclear_receptor_inhibitors.ipynb` |
| Fig. 4i, 4j | `02_bulk_RNAseq/06_fig4i-j_FOS_FOSL1_overexpression.ipynb` |
| Extended Data Fig. 5e | `05_RT-qPCR/01_edfig5e_RT-qPCR_heatmap.ipynb` |
| Extended Data Fig. 6c | `02_bulk_RNAseq/03_edfig6c_edfig7a-c_stepwise_induction_RNAseq.ipynb` |
| Extended Data Fig. 6d | `02_bulk_RNAseq/07_edfig6d_timecourse_heatmap.ipynb` |
| Extended Data Fig. 7a, 7b, 7c | `02_bulk_RNAseq/03_edfig6c_edfig7a-c_stepwise_induction_RNAseq.ipynb` |
| Extended Data Fig. 7d, 7e | `03_ATACseq/03_edfig7d-e_stepwise_differential_peaks.ipynb` |
| Extended Data Fig. 8e | `03_ATACseq/05_edfig8e_ATAC_heatmap_PHH_vs_fHep_lost_peaks.ipynb` |
| Extended Data Fig. 10a–d | `01_scRNAseq/02_fig2g_edfig10_integration_with_human_liver.ipynb` |
| Extended Data Fig. 11j | `04_DSP/01_fig3j-l_edfig11j_DSP_nodules.ipynb` |

Panels not listed here were made from imaging, flow cytometry, ELISA or RT–qPCR measurements, or were assembled in
GraphPad Prism / IGV.

## Order of execution

Notebooks are numbered in the order they should be run. Cross-folder dependencies:

1. `01_scRNAseq/01_*` → writes `intermediate/scRNAseq/aHep-agg_seurat.rds` and `aHep-agg_pseudobulks.csv`
2. `01_scRNAseq/02_*` → writes the human-liver, HCLO and NFIX/NFIA reference objects and pseudo-bulk tables
3. `02_bulk_RNAseq/01_*` and `02_*` read the pseudo-bulk tables from steps 1–2. `02_bulk_RNAseq/03_*` to `06_*` are independent of each other
4. `03_ATACseq/01_*` → `03_ATACseq/02_*`. `03_ATACseq/03_*` and `04_*` are independent
5. `04_DSP/01_*` and `05_RT-qPCR/01_*` are independent

## Upstream processing

Read processing was done on the command line before these notebooks. Details and parameters are in the Methods section:

- Bulk RNA-seq: alignment with HISAT2, then gene-level count matrices (`gene_count_matrix.csv`).
- ATAC-seq: adapter trimming with cutadapt, alignment to hg19 with BWA-MEM, then peak calling (MACS2; Genrich for aHep-agg) and sequencing-depth-normalised bigWig tracks.
- scRNA-seq: Cell Ranger v8.0.1 against the GRCh38-2020-A reference.
- DSP: GeoMx NGS Pipeline (DCC files).

## Software environment

The analyses were run in Jupyter with the IRkernel on a Linux server, using three R installations:

| Kernel | R version | Used by | Key packages (version where recorded) |
|---|---|---|---|
| `ir` | 4.2.0 | most notebooks | Seurat 4.3.0, SingleCellExperiment 1.20.1, fgsea 1.25.1, presto, harmony, DESeq2 1.38.3, sva 3.46.0, limma, edgeR, pheatmap, dendextend, ggplot2, ggrepel, corrplot, clusterProfiler, org.Hs.eg.db, GenomicRanges, SummarizedExperiment, BSgenome.Hsapiens.UCSC.hg19, Matrix.utils |
| `ir` | 4.0.5 | `02_bulk_RNAseq/03_*`, `04_*`, `05_*`; `03_ATACseq/03_*` | DESeq2, sva, limma, pheatmap, clusterProfiler, ChIPseeker, TxDb.Hsapiens.UCSC.hg19.knownGene, EnrichedHeatmap, rtracklayer, circlize, openxlsx |
| `r_env_v43` | 4.3.1 | `04_DSP/01_*` | NanoStringNCTools, GeomxTools, GeoMxWorkflows (Bioconductor 3.18), ggplot2, pheatmap, corrplot, ggrepel |

**Hardware requirements.** The Fig. 2j demo runs on a standard CPU and does not require a GPU or other specialized hardware.

Additional R packages used by the standalone scripts include `dplyr`, `tidyr`, `ggnewscale`, `AnnotationDbi`, `DOSE` and `GO.db`.

Each notebook ends with `sessionInfo()`, which records exact package versions when the notebook is run.

## Installation guide

The software and packages used in this study are third-party tools. Users should install the required software and packages listed under Software environment before running the analyses. No additional installation time is required for the analysis scripts or notebooks once all dependencies are installed.

## Demo

To generate the gene expression heatmap shown in Fig. 2j using the provided data, run the following command from the repository root:

```bash
Rscript 02_bulk_RNAseq/07_fig2j_expression_heatmap.R
```

**Expected output:** Gene expression heatmaps in PDF and PNG formats.

**Expected run time:** Approximately 2 seconds in the tested environment (Debian 13, R 4.5.0), excluding package installation.

## Notes

- Figure outputs have been cleared from the notebooks. Remaining tables and messages come from the original analysis run.
  During curation, the code was reduced to the cells needed for the published panels and server-specific paths were replaced.
  The curated notebooks have not been re-executed as a whole since then.
- Random sampling steps (pseudo-bulk generation, down-sampling) set a seed where noted.

## Contact

Correspondence: Sheng Ding and Tianhua Ma (School of Pharmaceutical Sciences, Tsinghua University).
