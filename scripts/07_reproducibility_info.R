# Milestone 4 - Parte A: registra versioni dei pacchetti e citazioni ufficiali

library(DESeq2)
library(airway)
library(apeglm)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# 1. Salva le informazioni di sessione (R, sistema operativo e versioni pacchetti)
capture.output(sessionInfo(), file = "results/tables/session_info.txt")

# 2. Estrae le citazioni ufficiali in formato BibTeX senza scriverle a memoria
pkgs <- c("base", "DESeq2", "airway", "apeglm", "ggplot2", "ggrepel", "pheatmap")
cit_lines <- character()

for (p in pkgs) {
  cit <- if (p == "base") citation() else citation(p)
  cit_lines <- c(
    cit_lines,
    paste0("% === ", p, " ==="),
    as.character(toBibtex(cit)),
    ""
  )
}

writeLines(cit_lines, "results/tables/citations_raw.txt")

cat("File salvati: results/tables/session_info.txt e results/tables/citations_raw.txt\n\n")
cat(paste(cit_lines, collapse = "\n"))