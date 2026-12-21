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