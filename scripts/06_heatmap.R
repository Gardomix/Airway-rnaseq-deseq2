# Milestone 3 - Parte C: Heatmap dei top 30 geni DEG (15 UP + 15 DOWN)
# Input: dataset airway (per matrice VST) e results/tables/deseq2_sig_lfc1.csv

library(DESeq2)
library(airway)
library(pheatmap)

# 1. Ricarica i dati e calcola la matrice VST (coerente con scripts/02_pca_qc.R)
data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")
dds <- DESeqDataSet(airway, design = ~ cell + dex)

keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]

vsd <- vst(dds, blind = TRUE)

# 2. Carica i 760 geni significativi (padj < 0.05 e |lfc_shrunk| >= 1)
sig_df <- read.csv("results/tables/deseq2_sig_lfc1.csv", stringsAsFactors = FALSE)

# Seleziona in modo bilanciato i top 15 UP e top 15 DOWN per padj
top_up <- head(sig_df[sig_df$lfc_shrunk >= 1, ][order(sig_df$padj[sig_df$lfc_shrunk >= 1]), ], 15)
top_down <- head(sig_df[sig_df$lfc_shrunk <= -1, ][order(sig_df$padj[sig_df$lfc_shrunk <= -1]), ], 15)
top30 <- rbind(top_up, top_down)

# Controllo tecnico: nessun simbolo duplicato e tutti gli ensembl_id presenti in vsd
cat("Simboli duplicati nei top 30:", sum(duplicated(top30$gene_symbol)), "\n")
cat("Tutti gli Ensembl ID presenti in vsd:", all(top30$ensembl_id %in% rownames(vsd)), "\n")

# 3. Estrai la sottomatrice VST usando sempre ensembl_id, poi rinomina per lettura
mat <- assay(vsd)[top30$ensembl_id, ]
rownames(mat) <- top30$gene_symbol

# 4. Prepara le barre di annotazione per le colonne (campioni)
ann_col <- data.frame(
  Trattamento = colData(vsd)$dex,
  Donatore = colData(vsd)$cell,
  row.names = colnames(vsd)
)

ann_colori <- list(
  Trattamento = c(untrt = "#D9D9D9", trt = "#009E73"),
  Donatore = c(
    N052611 = "#E69F00",
    N061011 = "#56B4E9",
    N080611 = "#CC79A7",
    N61311  = "#7F7F7F"
  )
)

# 5. Palette divergente Blu-Bianco-Rosso e scala Z-score bloccata in [-2, 2]
colori <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
breaks_sim <- seq(-2, 2, length.out = 101)

# 6. Genera la heatmap (scale = "row" calcola lo Z-score per ciascun gene)
p_heat <- pheatmap(
  mat,
  scale = "row",
  color = colori,
  breaks = breaks_sim,
  annotation_col = ann_col,
  annotation_colors = ann_colori,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  fontsize_row = 8.5,
  fontsize_col = 9,
  angle_col = 45,
  main = "Top 30 geni DEG (15 UP + 15 DOWN) - GSE52778 (Z-score VST)",
  silent = TRUE
)

# Mostra il grafico nel pannello Plots di RStudio
grid::grid.newpage()
grid::grid.draw(p_heat$gtable)

# Salva il grafico in alta risoluzione (300 dpi)
png(
  filename = "results/figures/05_heatmap_top30.png",
  width = 7.6,
  height = 8.5,
  units = "in",
  res = 300,
  bg = "white"
)
grid::grid.draw(p_heat$gtable)
dev.off()

cat("Heatmap salvata in results/figures/05_heatmap_top30.png\n")