# Milestone 1 - Parte A: caricamento dati e primi controlli di qualita (QC)
# Dataset pubblico: airway (GSE52778)

library(DESeq2)
library(airway)

# 1. Carica il dataset
data("airway")

# 2. Tabella dei metadati sperimentali (chi e chi tra gli 8 campioni)
metadati <- as.data.frame(colData(airway))[, c("cell", "dex", "albut", "Run")]
print(metadati)

# 3. Estrai la matrice dei conteggi grezzi (righe = geni, colonne = campioni)
conteggi <- assay(airway, "counts")

# Guarda solo le prime 5 righe e le prime 4 colonne per capire la forma dei dati
print(conteggi[1:5, 1:4])

# 4. Controllo tecnico: i nomi dei campioni coincidono e nello stesso ordine?
cat("\nOrdine campioni allineato:", all(rownames(metadati) == colnames(conteggi)), "\n")

# 5. Controllo valori mancanti (NA)
cat("Valori mancanti (NA) nella matrice:", sum(is.na(conteggi)), "\n")

# 6. Riepilogo QC per campione: milioni di conteggi totali e geni rilevati (> 0)
qc_campioni <- data.frame(
  cell = metadati$cell,
  dex = metadati$dex,
  tot_conteggi_M = round(colSums(conteggi) / 1e6, 2),
  geni_rilevati = colSums(conteggi > 0),
  row.names = colnames(conteggi)
)
print(qc_campioni)

# 7. Quanti geni hanno 0 conteggi in tutti gli 8 campioni?
cat("\nGeni con 0 conteggi in tutti gli 8 campioni:", sum(rowSums(conteggi) == 0), "\n")

# 8. Grafico QC: profondita di sequenziamento per donatore e trattamento
library(ggplot2)

p_depth <- ggplot(qc_campioni, aes(x = cell, y = tot_conteggi_M, fill = dex)) +
  geom_col(position = "dodge") +
  labs(
    title = "Profondita di sequenziamento per campione (GSE52778)",
    x = "Donatore (linea cellulare)",
    y = "Conteggi totali (milioni)",
    fill = "Trattamento"
  ) +
  theme_minimal()

print(p_depth)

# Salva il grafico in alta risoluzione (bg = "white" evita sfondi trasparenti)
ggsave(
  filename = "results/figures/01_library_sizes.png",
  plot = p_depth,
  width = 7,
  height = 4.5,
  dpi = 300,
  bg = "white"
)