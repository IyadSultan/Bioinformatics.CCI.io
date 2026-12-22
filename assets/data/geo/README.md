# GSE153385: processed files for Session 3

Ready-made outputs of the Session 3 analysis, so you can check your own results or run the later blocks without internet.

| File | What it holds |
|---|---|
| `GSE153385_normal_mucosa_counts.csv.gz` | Raw read counts, 21,722 genes × 45 human normal-mucosa samples (column `gene` + one column per sample). Integers, not normalised: give these to DESeq2. |
| `GSE153385_normal_mucosa_samples.csv` | One row per sample: `sample` (matches the count columns), GEO accession, title, `mmr` (WT = FAP, HET = Lynch syndrome), GEO batch, instrument, localisation, `used_in_main_analysis` (FALSE = the 10-sample ND batch). |
| `GSE153385_DESeq2_HET_vs_WT.csv` | DESeq2 results for the main analysis: 35 samples (ND batch excluded), design `~ mmr`, genes with ≥ 10 counts in ≥ 17 samples (15,471 genes), `results(alpha = 0.05)`. Sorted by adjusted p; 247 genes have padj < 0.05. Log2 fold changes are not shrunk. |

Source: GEO series [GSE153385](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153385) (series matrices + the supplementary raw-count file), processed with GEOquery 2.80 and DESeq2 1.52 (R 4.6.0, Bioconductor 3.23), December 2026. The steps are the ones in `r/session-3.Rmd`, Blocks 3 and 4.

Read them in R:

```r
base <- "https://iyadsultan.github.io/Bioinformatics.CCI.io/assets/data/geo/"
counts  <- read.csv(gzcon(url(paste0(base, "GSE153385_normal_mucosa_counts.csv.gz"))), row.names = 1)
samples <- read.csv(paste0(base, "GSE153385_normal_mucosa_samples.csv"))
deseq   <- read.csv(paste0(base, "GSE153385_DESeq2_HET_vs_WT.csv"))
```
