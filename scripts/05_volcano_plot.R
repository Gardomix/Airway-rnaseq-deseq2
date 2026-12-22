# Milestone 3 - Parte B: Volcano plot con lfc_shrunk e label sui geni chiave
# Input: tabella esportata da scripts/03_deseq2_analysis.R

library(ggplot2)
library(ggrepel)

# 1. Carica la tabella completa dei risultati
res_df <- read.csv("results/tables/deseq2_results_dex.csv", stringsAsFactors = FALSE)

# 2. Tieni solo i geni con padj valido (esclude i 313 geni NA filtrati da DESeq2)
volc_df <- res_df[!is.na(res_df$padj), ]
cat("Geni rappresentati nel volcano plot (padj non NA):", nrow(volc_df), "\n")
cat("Geni esclusi per padj = NA:", sum(is.na(res_df$padj)), "\n")

# 3. Trasforma padj in -log10(padj): piu e alto, piu l'evidenza statistica e forte
volc_df$neg_log10_padj <- -log10(volc_df$padj)

# 4. Classifica ogni gene in 4 categorie (soglie: padj < 0.05 e |lfc_shrunk| >= 1)
volc_df$categoria <- "Non sig."
volc_df$categoria[volc_df$padj < 0.05 & abs(volc_df$lfc_shrunk) < 1] <- "padj < 0.05 (|LFC| < 1)"
volc_df$categoria[volc_df$padj < 0.05 & volc_df$lfc_shrunk >= 1] <- "UP (padj < 0.05, LFC >= 1)"
volc_df$categoria[volc_df$padj < 0.05 & volc_df$lfc_shrunk <= -1] <- "DOWN (padj < 0.05, LFC <= -1)"

# Ordine fisso: grigi sotto, colorati disegnati sopra
volc_df$categoria <- factor(
  volc_df$categoria,
  levels = c(
    "Non sig.",
    "padj < 0.05 (|LFC| < 1)",
    "DOWN (padj < 0.05, LFC <= -1)",
    "UP (padj < 0.05, LFC >= 1)"
  )
)
volc_df <- volc_df[order(volc_df$categoria), ]

cat("\nConteggio geni per categoria:\n")
print(table(volc_df$categoria))

# 5. Scegli pochi geni chiave da etichettare (top 5 UP/DOWN per padj + top 2 UP per LFC)
up_df <- volc_df[volc_df$categoria == "UP (padj < 0.05, LFC >= 1)", ]
down_df <- volc_df[volc_df$categoria == "DOWN (padj < 0.05, LFC <= -1)", ]

top_up_padj <- head(up_df[order(up_df$padj), ], 5)
top_down_padj <- head(down_df[order(down_df$padj), ], 5)
top_up_lfc <- head(up_df[order(-up_df$lfc_shrunk), ], 2)

# Unisci ed evita doppioni se un gene comparisse in piu liste
label_df <- unique(rbind(top_up_padj, top_down_padj, top_up_lfc))

# 6. Costruisci il Volcano plot (palette blu / arancio-vermiglio accessibile ai daltonici)
p_volc <- ggplot(volc_df, aes(x = lfc_shrunk, y = neg_log10_padj, color = categoria)) +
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
      "Non sig." = "#CCCCCC",
      "padj < 0.05 (|LFC| < 1)" = "#999999",
      "DOWN (padj < 0.05, LFC <= -1)" = "#0072B2",
      "UP (padj < 0.05, LFC >= 1)" = "#D55E00"
    )
  ) +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 3, alpha = 1))) +
  labs(
    title = "Volcano plot: desametasone vs controllo (GSE52778)",
    subtitle = "412 geni UP e 348 DOWN (padj < 0.05 e |lfc_shrunk| >= 1; metodo apeglm)",
    x = "log2 Fold Change regolarizzato (trt / untrt)",
    y = expression(-log[10]("padj")),
    color = NULL,
    caption = "Linee tratteggiate: |LFC| = 1 (variazione >= 2x) e padj = 0,05. Esclusi 313 geni con padj = NA."
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

print(p_volc)

# 7. Salva il grafico in alta risoluzione
ggsave(
  filename = "results/figures/04_volcano_plot.png",
  plot = p_volc,
  width = 8.2,
  height = 5.6,
  dpi = 300,
  bg = "white"
)