# Milestone 4 - Parte D: esporta i 5 grafici in inglese per portfolio_paper_en.qmd
# Output: results/figures/en/*.png

library(DESeq2)
library(airway)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# Crea la sottocartella dedicata ai grafici inglesi (se non esiste gia)
out_dir <- "results/figures/en"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Carica il dataset airway, imposta 'untrt' come riferimento e filtra
data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")

# --- Figure 1: Sequencing depth (library sizes) ---
qc_df <- data.frame(
  cell = colData(airway)$cell,
  dex = colData(airway)$dex,
  total_counts_M = round(colSums(assay(airway, "counts")) / 1e6, 2)
)

p_depth <- ggplot(qc_df, aes(x = cell, y = total_counts_M, fill = dex)) +
  geom_col(position = "dodge") +
  scale_fill_manual(
    values = c(untrt = "#7F7F7F", trt = "#009E73"),
    labels = c(untrt = "Untreated (untrt)", trt = "Dexamethasone (trt)")
  ) +
  labs(
    title = "Sequencing depth per sample (GSE52778)",
    x = "Donor (cell line)",
    y = "Total assigned counts (millions)",
    fill = "Treatment"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

ggsave(
  filename = file.path(out_dir, "01_library_sizes.png"),
  plot = p_depth,
  width = 7.4,
  height = 4.6,
  dpi = 300,
  bg = "white"
)

# --- Figure 2: PCA QC (VST, blind = TRUE, top 500 most variable genes) ---
dds <- DESeqDataSet(airway, design = ~ cell + dex)
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]

vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = dex, shape = cell)) +
  geom_point(size = 4) +
  scale_color_manual(
    values = c(untrt = "#6E6E6E", trt = "#009E73"),
    labels = c(untrt = "Untreated (untrt)", trt = "Dexamethasone (trt)")
  ) +
  labs(
    title = "Sample PCA - GSE52778 (VST, top 500 most variable genes)",
    x = paste0("PC1: ", percent_var[1], "% variance"),
    y = paste0("PC2: ", percent_var[2], "% variance"),
    color = "Treatment",
    shape = "Donor"
  ) +
  theme_minimal(base_size = 11)

ggsave(
  filename = file.path(out_dir, "02_pca_qc.png"),
  plot = p_pca,
  width = 7.4,
  height = 5,
  dpi = 300,
  bg = "white"
)

# --- Figure 3: MA plot before vs after apeglm shrinkage ---
res_df <- read.csv("results/tables/deseq2_results_dex.csv", stringsAsFactors = FALSE)

n_out_raw <- sum(abs(res_df$lfc_raw) > 6)
n_out_shr <- sum(abs(res_df$lfc_shrunk) > 6)

status <- ifelse(
  !is.na(res_df$padj) & res_df$padj < 0.05,
  "padj < 0.05",
  "Non-sig. / NA"
)
status <- factor(status, levels = c("Non-sig. / NA", "padj < 0.05"))

ma_raw <- data.frame(
  baseMean = res_df$baseMean,
  lfc = res_df$lfc_raw,
  status = status,
  version = "1. Before shrinkage (lfc_raw)"
)
ma_shrunk <- data.frame(
  baseMean = res_df$baseMean,
  lfc = res_df$lfc_shrunk,
  status = status,
  version = "2. After apeglm (lfc_shrunk)"
)
ma_df <- rbind(ma_raw, ma_shrunk)
ma_df <- ma_df[order(ma_df$status), ]

p_ma <- ggplot(ma_df, aes(x = baseMean, y = lfc, color = status)) +
  geom_point(size = 0.6, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.4) +
  scale_x_log10(
    breaks = c(10, 100, 1000, 10000, 100000),
    labels = c("10", "100", "1k", "10k", "100k")
  ) +
  scale_color_manual(
    values = c("Non-sig. / NA" = "#BDBDBD", "padj < 0.05" = "#0072B2")
  ) +
  coord_cartesian(ylim = c(-6, 6)) +
  facet_wrap(~ version) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(
    title = "MA plot: effect of apeglm shrinkage (GSE52778, trt vs untrt)",
    subtitle = "Raw vs regularized log2 fold changes across 16,139 filtered genes",
    x = "Mean normalized counts (baseMean, log10 scale)",
    y = "log2 Fold Change (trt / untrt)",
    color = NULL,
    caption = paste0(
      "Note: y-axis zoomed to [-6, 6] (default plot padding); ",
      n_out_raw, " raw and ", n_out_shr, " shrunk genes have |LFC| > 6."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

ggsave(
  filename = file.path(out_dir, "03_ma_plot_shrinkage.png"),
  plot = p_ma,
  width = 9.5,
  height = 4.8,
  dpi = 300,
  bg = "white"
)

# --- Figure 4: Volcano plot (apeglm shrunk LFC) ---
volc_df <- res_df[!is.na(res_df$padj), ]
n_na <- sum(is.na(res_df$padj))
volc_df$neg_log10_padj <- -log10(volc_df$padj)

volc_df$category <- "Non-sig."
volc_df$category[volc_df$padj < 0.05 & abs(volc_df$lfc_shrunk) < 1] <- "padj < 0.05 (|LFC| < 1)"
volc_df$category[volc_df$padj < 0.05 & volc_df$lfc_shrunk >= 1] <- "UP (padj < 0.05, LFC >= 1)"
volc_df$category[volc_df$padj < 0.05 & volc_df$lfc_shrunk <= -1] <- "DOWN (padj < 0.05, LFC <= -1)"

n_up <- sum(volc_df$category == "UP (padj < 0.05, LFC >= 1)")
n_down <- sum(volc_df$category == "DOWN (padj < 0.05, LFC <= -1)")

volc_df$category <- factor(
  volc_df$category,
  levels = c(
    "Non-sig.",
    "padj < 0.05 (|LFC| < 1)",
    "DOWN (padj < 0.05, LFC <= -1)",
    "UP (padj < 0.05, LFC >= 1)"
  )
)
volc_df <- volc_df[order(volc_df$category), ]

up_df <- volc_df[volc_df$category == "UP (padj < 0.05, LFC >= 1)", ]
down_df <- volc_df[volc_df$category == "DOWN (padj < 0.05, LFC <= -1)", ]

label_df <- unique(rbind(
  head(up_df[order(up_df$padj), ], 5),
  head(down_df[order(down_df$padj), ], 5),
  head(up_df[order(-up_df$lfc_shrunk), ], 2)
))

p_volc <- ggplot(volc_df, aes(x = lfc_shrunk, y = neg_log10_padj, color = category)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_text_repel(
    data = label_df,
    aes(label = gene_symbol),
    color = "grey15",
    size = 3,
    fontface = "italic",
    box.padding = 0.4,
    point.padding = 0.25,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 42
  ) +
  scale_color_manual(
    values = c(
      "Non-sig." = "#CCCCCC",
      "padj < 0.05 (|LFC| < 1)" = "#999999",
      "DOWN (padj < 0.05, LFC <= -1)" = "#0072B2",
      "UP (padj < 0.05, LFC >= 1)" = "#D55E00"
    )
  ) +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 3, alpha = 1))) +
  labs(
    title = "Volcano plot: dexamethasone vs control (GSE52778)",
    subtitle = sprintf("%d UP and %d DOWN genes (padj < 0.05, |lfc_shrunk| >= 1; apeglm)", n_up, n_down),
    x = "Shrunk log2 Fold Change (trt / untrt)",
    y = expression(-log[10]("padj")),
    color = NULL,
    caption = paste0("Dashed lines: |LFC| = 1 (>= 2-fold change) and padj = 0.05. ", n_na, " genes with padj = NA excluded.")
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

ggsave(
  filename = file.path(out_dir, "04_volcano_plot.png"),
  plot = p_volc,
  width = 8.2,
  height = 5.6,
  dpi = 300,
  bg = "white"
)

# --- Figure 5: Top 30 DEGs heatmap (15 UP + 15 DOWN, row Z-score on VST) ---
sig_df <- read.csv("results/tables/deseq2_sig_lfc1.csv", stringsAsFactors = FALSE)
up_sig <- sig_df[sig_df$lfc_shrunk >= 1, ]
down_sig <- sig_df[sig_df$lfc_shrunk <= -1, ]

top30 <- rbind(
  head(up_sig[order(up_sig$padj), ], 15),
  head(down_sig[order(down_sig$padj), ], 15)
)

mat <- assay(vsd)[top30$ensembl_id, ]
rownames(mat) <- top30$gene_symbol

ann_col <- data.frame(
  Treatment = colData(vsd)$dex,
  Donor = colData(vsd)$cell,
  row.names = colnames(vsd)
)

ann_colors <- list(
  Treatment = c(untrt = "#D9D9D9", trt = "#009E73"),
  Donor = c(
    N052611 = "#E69F00",
    N061011 = "#56B4E9",
    N080611 = "#CC79A7",
    N61311  = "#7F7F7F"
  )
)

colors <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
breaks_sym <- seq(-2, 2, length.out = 101)

p_heat <- pheatmap(
  mat,
  scale = "row",
  color = colors,
  breaks = breaks_sym,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  fontsize_row = 8.5,
  fontsize_col = 9,
  angle_col = 45,
  main = "Top 30 DEGs (15 UP + 15 DOWN) - GSE52778 (VST Z-score)",
  silent = TRUE
)

png(
  filename = file.path(out_dir, "05_heatmap_top30.png"),
  width = 7.6,
  height = 8.5,
  units = "in",
  res = 300,
  bg = "white"
)
grid::grid.draw(p_heat$gtable)
dev.off()

# Verifica finale dei 5 file creati
cat("English figures created in results/figures/en/:\n")
print(list.files(out_dir, pattern = "\\.png$"))