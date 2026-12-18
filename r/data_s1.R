# Session 1 data: downloads and caches everything into data/s1/ (idempotent).
# Run from the course folder:  Rscript r/data_s1.R
# Total size: about 1 MB. Sources: NCBI E-utilities, UniProt REST, Ensembl BioMart.
dir.create("data/s1", recursive = TRUE, showWarnings = FALSE)
options(timeout = 300)

get <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 0) { message("present: ", dest); return(invisible(dest)) }
  message("downloading: ", dest)
  download.file(url, dest, quiet = TRUE, mode = "wb")
  Sys.sleep(0.4)                      # be polite to NCBI/UniProt (max 3 requests/s without a key)
  invisible(dest)
}

# 1. SARS-CoV-2 reference genome (RefSeq NC_045512.2, Wuhan-Hu-1, 29,903 bp)
get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=fasta&retmode=text",
    "data/s1/sarscov2_NC_045512.2.fasta")

# 2. TP53 protein sequences from UniProt (reviewed Swiss-Prot entries)
tp53 <- c(human = "P04637", mouse = "P02340", rat = "P10361", cow = "P67939",
          chicken = "P10360", frog = "P07193", zebrafish = "P79734")
for (sp in names(tp53))
  get(sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", tp53[[sp]]),
      sprintf("data/s1/tp53_%s_%s.fasta", sp, tp53[[sp]]))
orth <- "data/s1/tp53_orthologs.fasta"
if (!file.exists(orth)) {
  lines <- unlist(lapply(names(tp53), function(sp) {
    x <- readLines(sprintf("data/s1/tp53_%s_%s.fasta", sp, tp53[[sp]]))
    c(paste0(">", sp, "_", tp53[[sp]]), x[-1])          # short, readable names for the tree
  }))
  writeLines(lines, orth)
}

# 3. Cached BioMart answers (fallback for when Ensembl is slow or down during class)
mmr_rds  <- "data/s1/biomart_mmr.rds"
chr20_rds <- "data/s1/biomart_chr20.rds"
if (!file.exists(mmr_rds) || !file.exists(chr20_rds)) {
  ok <- tryCatch({
    suppressPackageStartupMessages(library(biomaRt))
    ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
    if (!file.exists(mmr_rds)) {
      mmr <- getBM(filters = "ensembl_gene_id",
                   attributes = c("ensembl_gene_id", "entrezgene_id", "hgnc_symbol", "description",
                                  "chromosome_name", "band", "start_position", "end_position",
                                  "transcript_count"),
                   values = c("ENSG00000122512", "ENSG00000076242", "ENSG00000119684", "ENSG00000064933"),
                   mart = ensembl)
      saveRDS(mmr, mmr_rds)
    }
    if (!file.exists(chr20_rds)) {
      chr20 <- getBM(filters = "chromosome_name",
                     attributes = c("ensembl_gene_id", "hgnc_symbol", "gene_biotype",
                                    "start_position", "end_position"),
                     values = "20", mart = ensembl)
      saveRDS(chr20, chr20_rds)
    }
    TRUE
  }, error = function(e) { message("BioMart failed (", conditionMessage(e), "); rerun later."); FALSE })
}

print(data.frame(file = list.files("data/s1"), kB = round(file.size(list.files("data/s1", full.names = TRUE)) / 1024, 1)))
