# Milestone 2 - Parte A: analisi di espressione differenziale con DESeq2
# Dataset pubblico: airway (GSE52778)

library(DESeq2)
library(airway)

# 1. Ricarica i dati, imposta il riferimento e applica lo stesso filtro della PCA
data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")
dds <- DESeqDataSet(airway, design = ~ cell + dex)

keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]

# 2. Esegui la pipeline statistica completa di DESeq2
dds <- DESeq(dds)

# 3. Controlla i fattori di normalizzazione (size factors) per gli 8 campioni
cat("\nFattori di normalizzazione (size factors):\n")
print(round(sizeFactors(dds), 3))

# 4. Controlla i nomi dei confronti stimati dal modello
cat("\nConfronti disponibili nel modello:\n")
print(resultsNames(dds))

# 5. Estrai i risultati per l'effetto del desametasone (trt vs untrt)
res <- results(dds, name = "dex_trt_vs_untrt", alpha = 0.05)

cat("\nRiepilogo statistico DESeq2 (soglia padj < 0.05):\n")
summary(res)

# 6. Conta i geni che superano sia la soglia statistica sia quella biologica
res_df <- as.data.frame(res)
n_sig_solo_padj <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
n_up_lfc1 <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange >= 1)
n_down_lfc1 <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange <= -1)

cat("\nGeni con padj < 0.05:", n_sig_solo_padj, "\n")
cat("Di cui con |log2FoldChange| >= 1 -> UP:", n_up_lfc1, "| DOWN:", n_down_lfc1, "\n")

# 7. Ordina per padj crescente e mostra i primi 10 geni
res_ord <- res_df[order(res_df$padj), ]
top_ids <- rownames(res_ord)[1:10]

# 8. LFC shrinkage con metodo apeglm (mantiene i padj di 'res' con alpha = 0.05)
library(apeglm)

res_shrunk <- lfcShrink(
  dds,
  coef = "dex_trt_vs_untrt",
  res = res,
  type = "apeglm"
)

# Controllo di allineamento righe prima di unire le colonne
cat("\nOrdine geni allineato (res / res_shrunk / dds):",
    all(rownames(res) == rownames(res_shrunk)) &&
      all(rownames(res) == rownames(dds)), "\n")

# 9. Costruisci la tabella finale completa con simbolo genico e LFC grezzo vs shrunk
simboli <- as.character(rowData(dds)$symbol)
cat("Geni senza simbolo (NA o vuoti):", sum(is.na(simboli) | simboli == ""), "\n")

tabella_finale <- data.frame(
  ensembl_id = rownames(res_shrunk),
  gene_symbol = simboli,
  baseMean = res_shrunk$baseMean,
  lfc_raw = res$log2FoldChange,
  lfc_shrunk = res_shrunk$log2FoldChange,
  lfcSE_shrunk = res_shrunk$lfcSE,
  pvalue = res_shrunk$pvalue,
  padj = res_shrunk$padj,
  stringsAsFactors = FALSE
)

# Ordina per padj crescente
tabella_finale <- tabella_finale[order(tabella_finale$padj), ]

# Confronta LFC grezzo vs shrunk su 5 geni ad alto segnale e su 5 geni a bassa espressione
cat("\nConfronto LFC grezzo vs shrunk - Top 5 (alto segnale):\n")
print(tabella_finale[1:5, c("gene_symbol", "baseMean", "lfc_raw", "lfc_shrunk")], digits = 3)

bassi <- tabella_finale[tabella_finale$baseMean < 20 & abs(tabella_finale$lfc_raw) > 1.5, ]
cat("\nConfronto LFC grezzo vs shrunk - Esempio 5 geni poco espressi (baseMean < 20):\n")
print(head(bassi[, c("gene_symbol", "baseMean", "lfc_raw", "lfc_shrunk")], 5), digits = 3)

# 10. Esporta le tabelle CSV leggere nella cartella results/tables/
write.csv(tabella_finale, "results/tables/deseq2_results_dex.csv", row.names = FALSE)

tabella_sig <- tabella_finale[
  !is.na(tabella_finale$padj) &
    tabella_finale$padj < 0.05 &
    abs(tabella_finale$lfc_shrunk) >= 1,
]
write.csv(tabella_sig, "results/tables/deseq2_sig_lfc1.csv", row.names = FALSE)

cat("\nGeni significativi (padj < 0.05 e |lfc_shrunk| >= 1):", nrow(tabella_sig), "\n")
cat("File salvati in results/tables/\n")

cat("\nTop 10 geni ordinati per padj:\n")
print(res_ord[top_ids, c("baseMean", "log2FoldChange", "pvalue", "padj")], digits = 3)

# Verifica se i simboli genici sono gia presenti nei metadati di airway
cat("\nAnnotazioni presenti in rowData per i top 10 geni:\n")
print(as.data.frame(rowData(dds)[top_ids, c("gene_name", "symbol")]))