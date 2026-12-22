# Milestone 3 - Parte A: MA plot prima vs dopo LFC shrinkage (apeglm)
# Input: tabella esportata da scripts/03_deseq2_analysis.R

library(ggplot2)

# 1. Carica la tabella completa dei risultati DESeq2
res_df <- read.csv("results/tables/deseq2_results_dex.csv", stringsAsFactors = FALSE)

# 2. Controllo rapido: quanti geni cadono fuori dallo zoom verticale [-6, 6]?
cat("Geni fuori da [-6, 6] (lfc_raw):", sum(abs(res_df$lfc_raw) > 6), "\n")
cat("Geni fuori da [-6, 6] (lfc_shrunk):", sum(abs(res_df$lfc_shrunk) > 6), "\n")

# 3. Etichetta la significativita (i 313 geni con padj = NA finiscono in 'Non sig. / NA')
stato <- ifelse(
  !is.na(res_df$padj) & res_df$padj < 0.05,
  "padj < 0.05",
  "Non sig. / NA"
)
# Ordine fisso: livello 1 = grigio (sotto), livello 2 = blu (disegnato sopra)
stato <- factor(stato, levels = c("Non sig. / NA", "padj < 0.05"))

# 4. Prepara una tabella "lunga" con i due pannelli da confrontare
ma_raw <- data.frame(
  baseMean = res_df$baseMean,
  lfc = res_df$lfc_raw,
  stato = stato,
  versione = "1. Prima dello shrinkage (lfc_raw)"
)
ma_shrunk <- data.frame(
  baseMean = res_df$baseMean,
  lfc = res_df$lfc_shrunk,
  stato = stato,
  versione = "2. Dopo apeglm (lfc_shrunk)"
)
ma_df <- rbind(ma_raw, ma_shrunk)

# Ordina le righe in modo che i punti blu vengano disegnati sopra i grigi
ma_df <- ma_df[order(ma_df$stato), ]

# 5. Costruisci il grafico a due pannelli affiancati
p_ma <- ggplot(ma_df, aes(x = baseMean, y = lfc, color = stato)) +
  geom_point(size = 0.6, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.4) +
  scale_x_log10(
    breaks = c(10, 100, 1000, 10000, 100000),
    labels = c("10", "100", "1k", "10k", "100k")
  ) +
  scale_color_manual(
    values = c("Non sig. / NA" = "#BDBDBD", "padj < 0.05" = "#0072B2")
  ) +
  coord_cartesian(ylim = c(-6, 6)) +
  facet_wrap(~ versione) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(
    title = "MA plot: effetto dello shrinkage apeglm (GSE52778, trt vs untrt)",
    subtitle = "Confronto tra stime LFC grezze e regolarizzate su 16.139 geni",
    x = "Espressione media normalizzata (baseMean, scala log10)",
    y = "log2 Fold Change (trt / untrt)",
    color = NULL,
    caption = "Nota: asse y zoomato a [-6, 6]; 3 geni con LFC > 6 restano fuori dalla finestra di visualizzazione."
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

print(p_ma)

# 6. Salva la figura in alta risoluzione
ggsave(
  filename = "results/figures/03_ma_plot_shrinkage.png",
  plot = p_ma,
  width = 9.5,
  height = 4.8,
  dpi = 300,
  bg = "white"
)