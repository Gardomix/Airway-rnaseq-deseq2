# Bulk RNA-seq Differential Expression Analysis: Dexamethasone vs Control (GSE52778)

> **Project status & transparency:** *Reproducible Portfolio Paper / Exploratory Analysis* (**non peer-reviewed**). Created by **Domenico Gargiulo** for educational and portfolio demonstration purposes using exclusively open public data. Results have no clinical value and do not replace independent experimental validation.

An end-to-end, fully reproducible differential gene expression workflow executed on a standard Windows laptop (no HPC cluster required), re-analyzing the paired subset of the public **GSE52778** (`airway`) dataset in **R**, **DESeq2**, **apeglm**, and **Quarto**.

*(Sintesi in italiano più sotto · Mini-articolo disponibile sia in **Inglese** sia in **Italiano**.)*

---

## Read the Mini-Paper

| Language | Rendered Report (HTML, self-contained) | Quarto Source (`.qmd`) | Figures Folder |
|---|---|---|---|
| **English** | [paper/portfolio_paper_en.html](paper/portfolio_paper_en.html) | [paper/portfolio_paper_en.qmd](paper/portfolio_paper_en.qmd) | [results/figures/en/](results/figures/en/) |
| **Italiano** | [paper/portfolio_paper_it.html](paper/portfolio_paper_it.html) | [paper/portfolio_paper_it.qmd](paper/portfolio_paper_it.qmd) | [results/figures/](results/figures/) |

*(Note: GitHub displays raw HTML source when you click an `.html` file; download it locally and open it in a browser to view the formatted report with embedded figures and tables.)*

---

## Biological Question & Key Findings

**Question:** Which genes show robust differential expression in response to **dexamethasone** in human airway smooth muscle (ASM) cells after unbiased sample quality control, low-count filtering, and adjustment for baseline inter-donor variability?

**Dataset:** Bioconductor package `airway` (`1.34.0`), derived from **GSE52778** (Himes et al., 2014) — **8 paired samples** from **4 donors** (`N052611`, `N061011`, `N080611`, `N61311`; untreated `untrt` vs dexamethasone-treated `trt`, `albut = untrt`).

| Metric | Value |
|---|---|
| Initial genomic features (Ensembl IDs) | 63,677 (30,208 with 0 counts in all samples, 47.4%) |
| Sequencing depth range | 15.16 M (`SRR1039513`) – 30.82 M (`SRR1039517`), largest paired drop: `N052611` (-40.2%) |
| Retained genes after filter (`>= 10` counts in `>= 4` samples) | 16,139 (25.3% of initial catalog) |
| Post-VST PCA variance (`blind = TRUE`, top 500 genes) | PC1: 43% (treatment), PC2: 25% (donor variability) |
| Tested genes with valid `padj` (313 `NA`, independent filtering) | 15,826 |
| Significant genes (`padj < 0.05` only) | 4,081 (2,190 UP / 1,891 DOWN) |
| `padj < 0.05` & `|LFC| >= 1` (raw `lfc_raw`) | 951 (490 UP / 461 DOWN) |
| `padj < 0.05` & `|lfc_shrunk| >= 1` (after `apeglm`) | **760 (412 UP / 348 DOWN; 191 dropped by shrinkage, 20.1%)** |

* **Notable regulated genes:** *SPARCL1* (`lfc_shrunk = +4.56`, `padj = 5.64e-132`), *CACNB2* (`+3.28`, `5.64e-132`), canonical glucocorticoid target *DUSP1* (`+2.94`, `1.27e-124`), study focal gene *CRISPLD2* (rank 58, `+2.60`, `1.59e-45`), and repressed genes *VCAM1* (`-3.68`, `1.86e-81`) and *CXCL12* (`-1.90`, `7.14e-69`).
* **Main limitations:** small sample size (`n = 4` *in vitro* donors), pre-quantified count matrix without raw `.FASTQ` reprocessing or batch covariates, 40.2% depth imbalance in `N052611`, high uncertainty for extreme low-count estimates (e.g., *ALOX15B*, `lfc_shrunk = +10.97`, `SE = 2.93`), visual circularity of the DEG-selected heatmap, and no formal pathway enrichment (ORA/GSEA) yet.

### Visual Highlights (English Figures)

![Principal Component Analysis after unbiased VST](results/figures/en/02_pca_qc.png)

![Volcano plot of dexamethasone vs control using apeglm shrunk LFC](results/figures/en/04_volcano_plot.png)

![Row-standardized VST heatmap of the top 30 DEGs (15 UP + 15 DOWN)](results/figures/en/05_heatmap_top30.png)

---

## Repository Structure

```text
airway-rnaseq-deseq2/
├── README.md                          # Project overview, highlights, and reproduction guide
├── LICENSE                            # MIT License (code & scripts)
├── LICENSE-TEXT.md                    # CC BY 4.0 License (text, reports & original figures)
├── .gitignore                         # Excludes data/raw/, heavy binary/temp files, .RData
├── airway-rnaseq-deseq2.Rproj         # RStudio project file
├── data/
│   ├── README.md                      # Public source provenance, accession ID, and license notes
│   ├── raw/                           # Empty / gitignored (no raw sequencing files stored)
│   └── processed/                     # Reserved for light intermediate files
├── scripts/
│   ├── 01_load_and_qc.R               # Data loading, alignment/NA checks, library size plot
│   ├── 02_pca_qc.R                    # Reference relevel, low-count filter, VST, PCA QC plot
│   ├── 03_deseq2_analysis.R           # Paired DESeq2 model, apeglm shrinkage, CSV exports
│   ├── 04_ma_plot.R                   # MA plot: raw vs apeglm shrunk LFC (IT)
│   ├── 05_volcano_plot.R              # Volcano plot with ggrepel gene labels (IT)
│   ├── 06_heatmap.R                   # Top 30 DEG heatmap (15 UP + 15 DOWN, VST Z-score, IT)
│   ├── 07_reproducibility_info.R      # Exports session_info.txt and BibTeX citations
│   └── 08_figures_en.R                # Re-exports all 5 figures with English labels
├── results/
│   ├── figures/                       # Italian figures (PNG, 300 dpi)
│   │   └── en/                        # English figures (PNG, 300 dpi)
│   └── tables/
│       ├── deseq2_results_dex.csv     # Full results (16,139 genes, ~2.2 MB)
│       ├── deseq2_sig_lfc1.csv        # Filtered significant DEGs (760 genes, ~106 KB)
│       ├── session_info.txt           # Exact R & package versions
│       └── citations_raw.txt          # Raw BibTeX citations extracted from R
└── paper/
    ├── references.bib                 # Cleaned BibTeX bibliography (no copyrighted PDFs)
    ├── portfolio_paper_en.qmd         # English mini-paper source (Quarto)
    ├── portfolio_paper_en.html        # Rendered English mini-paper (self-contained HTML)
    ├── portfolio_paper_it.qmd         # Italian mini-paper source (Quarto)
    └── portfolio_paper_it.html        # Rendered Italian mini-paper (self-contained HTML)
```

---

## How to Reproduce Locally

### Verified Software Environment

* **R:** `4.6.2 (2026-10-29 ucrt)` on Windows 10 x64 (build 19045)
* **Bioconductor:** `3.24` (`BiocManager` `1.30.28`)
* **Core packages:** `DESeq2` `1.54.2`, `airway` `1.34.0`, `apeglm` `1.36.0`, `ggplot2` `4.0.5`, `ggrepel` `0.9.8`, `pheatmap` `1.0.13`
* **Quarto:** `1.11.9` (bundled with RStudio Desktop)

Full package versions are recorded in [results/tables/session_info.txt](results/tables/session_info.txt).

### Step-by-Step Execution

1. Clone this repository (replace `<your-username>` with your GitHub username) and open `airway-rnaseq-deseq2.Rproj` in RStudio:

```bash
git clone https://github.com/Gardomix/airway-rnaseq-deseq2.git
```

2. Install the required packages in the R Console:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "airway", "apeglm"), update = FALSE, ask = FALSE)
install.packages(c("ggplot2", "ggrepel", "pheatmap", "knitr", "rmarkdown"))
```

3. Run the numbered scripts in order (`01` through `08`) from the project root (`source()` in R Console, or open each script and run all lines).
4. Open `paper/portfolio_paper_en.qmd` and/or `paper/portfolio_paper_it.qmd` in RStudio and click **Render** to rebuild the self-contained HTML reports.

---

## Sintesi in Italiano

Progetto portfolio riproducibile ed esplorativo (**non peer-reviewed**) che riesamina il sottoinsieme appaiato del dataset pubblico **GSE52778** (`airway`: 4 donatori, 8 campioni bulk RNA-seq di cellule muscolari lisce delle vie aeree umane, controllo vs desametasone). Con **DESeq2** (`~ cell + dex`) e *shrinkage* **apeglm**, sui **16.139 geni** filtrati emergono **760 geni differenzialmente espressi** (**412 UP** e **348 DOWN**; `padj < 0,05` e `|lfc_shrunk| >= 1`), coerenti tra donatori e in linea con la biologia nota dei glucocorticoidi (*DUSP1*, *CRISPLD2*, *VCAM1*, *CXCL12*). Tutte le limitazioni metodologiche sono discusse esplicitamente nel mini-articolo.

---

## Licenses & Data Terms

* **Code & scripts (`scripts/`, `.qmd` code chunks):** [MIT License](LICENSE).
* **Original text, reports, and figures (`paper/`, `README.md`, `results/figures/`):** [CC BY 4.0](LICENSE-TEXT.md) (Creative Commons Attribution 4.0 International).
* **Public source data (`GSE52778` / `airway`):** not redistributed in raw form; see [data/README.md](data/README.md) for provenance and terms of use. No copyrighted PDFs are stored in this repository.

## Key References

* Himes BE et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells*. PLoS ONE 9(6): e99625. PubMed: http://www.ncbi.nlm.nih.gov/pubmed/24926665
* Love MI, Huber W, Anders S (2014). *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2*. Genome Biology 15(12): 550. https://doi.org/10.1186/s13059-014-0550-8
* Zhu A, Ibrahim JG, Love MI (2018). *Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences*. Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895
