# Milestone 1 - Parte C: filtraggio, VST e PCA di controllo qualita
# Dataset pubblico: airway (GSE52778)

library(DESeq2)
library(airway)
library(ggplot2)

# 1. Ricarica i dati e imposta 'untrt' come riferimento (controllo)
data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")

# 2. Crea l'oggetto DESeq2 specificando il disegno appaiato (donatore + farmaco)
dds <- DESeqDataSet(airway, design = ~ cell + dex)
cat("Livelli di dex (primo = riferimento):", levels(dds$dex), "\n")
cat("Geni prima del filtro:", nrow(dds), "\n")

# 3. Filtro bassa espressione: almeno 10 conteggi in almeno 4 campioni
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]
cat("Geni dopo il filtro:", nrow(dds), "\n")

# 4. Trasformazione VST (blind = TRUE per un QC imparziale)
vsd <- vst(dds, blind = TRUE)

# 5. Calcola la PCA (di default usa i 500 geni piu variabili) e salva i dati
pca_data <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

# 6. Disegna la PCA: colore = trattamento, forma = donatore
p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = dex, shape = cell)) +
  geom_point(size = 4) +
  labs(
    title = "PCA dei campioni - GSE52778 (VST, top 500 geni piu variabili)",
    x = paste0("PC1: ", percent_var[1], "% varianza"),
    y = paste0("PC2: ", percent_var[2], "% varianza"),
    color = "Trattamento",
    shape = "Donatore"
  ) +
  theme_minimal()

print(p_pca)

# 7. Salva la figura ad alta risoluzione
ggsave(
  filename = "results/figures/02_pca_qc.png",
  plot = p_pca,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)