# data_s3.R — download and cache Session 3 data into data/s3/ (idempotent).
# Run from the repo root:  Rscript r/data_s3.R
# Total size: about 3 MB (GEO series matrices + raw counts + cached g:Profiler results).
# The methylation part uses minfiData, which is an installed package (no download).

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
  library(stringr)
  library(DESeq2)
})

dir.create("data/s3", recursive = TRUE, showWarnings = FALSE)

# 1. GEO series matrices for GSE153385 (sample information only; 3 platforms -> 3 files)
if (length(list.files("data/s3", "series_matrix")) < 3) {
  getGEO("GSE153385", destdir = "data/s3", getGPL = FALSE)
}

# 2. Raw read counts (supplementary file, 2.2 MB)
counts_file <- "data/s3/GSE153385_LS.FAP.patient.raw.read.counts.txt.gz"
if (!file.exists(counts_file)) {
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153385/suppl/",
                       basename(counts_file)), counts_file, mode = "wb")
}

# 3. Offline fallback for g:Profiler (needs internet). Re-creates the same gene lists
#    as session-3.Rmd (normal mucosa, ND batch excluded, design ~ mmr) and caches gost().
gost_cache <- "data/s3/gost_s3.rds"
if (!file.exists(gost_cache)) {
  library(gprofiler2)
  el <- lapply(list.files("data/s3", "series_matrix", full.names = TRUE),
               function(f) getGEO(filename = f, getGPL = FALSE))
  pdata <- bind_rows(lapply(el, Biobase::pData)) |>
    filter(organism_ch1 == "Homo sapiens", `tissue:ch1` == "NORMAL") |>
    mutate(sample = str_remove(title, "_(FAP|LS)-Patient_\\d+$"),
           mmr = factor(`mmr status:ch1`, levels = c("WT", "HET")))
  rownames(pdata) <- pdata$sample
  pdata <- pdata[!str_detect(pdata$sample, "^ND"), ]
  raw <- read.delim(counts_file)
  m <- as.matrix(raw[, pdata$sample]); rownames(m) <- raw$Gene
  dds <- DESeqDataSetFromMatrix(m, pdata, design = ~ mmr)
  dds <- dds[rowSums(counts(dds) >= 10) >= min(table(dds$mmr)), ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, name = "mmr_HET_vs_WT", alpha = 0.05)
  all_tested <- rownames(res)[!is.na(res$padj)]
  sig_genes  <- rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)]
  up_genes   <- rownames(res)[which(res$padj < 0.05 & res$log2FoldChange > 1)]
  down_genes <- rownames(res)[which(res$padj < 0.05 & res$log2FoldChange < -1)]
  run_gost <- function(genes, bg = NULL) {
    gost(genes, organism = "hsapiens", custom_bg = bg,
         sources = c("GO:BP", "KEGG", "REAC"), evcodes = TRUE)
  }
  saveRDS(list(query = sort(sig_genes),
               with_bg = run_gost(sig_genes, all_tested),
               no_bg   = run_gost(sig_genes),
               up      = run_gost(up_genes, all_tested),
               down    = run_gost(down_genes, all_tested),
               date    = Sys.Date()),
          gost_cache)
}

cat("Session 3 data ready in data/s3/:\n")
print(file.info(list.files("data/s3", full.names = TRUE))[, "size", drop = FALSE])
