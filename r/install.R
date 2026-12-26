# Bioinformatics.CCI.io — one-time package install (R >= 4.5; tested on R 4.6.0 / Bioconductor 3.23)
# Run in RStudio: source("install.R"). Takes 15-40 minutes on a fresh machine.
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
pkgs <- c(
  # Session 1: R, statistics, sequences
  "tidyverse", "survival", "survminer", "gtsummary", "finalfit", "biomaRt",
  "Biostrings", "pwalign", "msa", "ape", "stringr", "ggseqlogo",
  # Session 2: FASTQ, BAM, ranges, VCF, GWAS
  "ShortRead", "Rqc", "Rfastp", "Rbowtie", "Rsamtools", "GenomicAlignments", "pasillaBamSubset",
  "GenomicRanges", "rtracklayer", "VariantAnnotation", "snpStats", "qqman", "HardyWeinberg",
  # Session 3: RNA-seq, enrichment, methylation
  "GEOquery", "DESeq2", "limma", "apeglm", "EnhancedVolcano", "edgeR", "pheatmap",
  "FactoMineR", "factoextra", "gprofiler2", "minfi", "minfiData",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  # Session 4: cancer genomics, structure, AI
  "maftools", "bio3d", "NGLVieweR", "httr2", "jsonlite", "AlphaMissenseR",
  # notebooks
  "rmarkdown", "knitr")
BiocManager::install(pkgs, update = FALSE, ask = FALSE)
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) message("Still missing: ", paste(missing, collapse = ", ")) else message("All course packages installed.")
