# data_s2.R — downloads and caches the data for Session 2 into data/s2/
# Run from the repo root:  Rscript r/data_s2.R
# Idempotent: every file is skipped if it already exists. Total size ~65 MB.
#
# 1. SRR15067740 (SARS-CoV-2, Illumina MiniSeq, paired-end 2x150) — the 2021 talk run.
#    The old sra-download.ncbi URL is dead; ENA serves the same run as FASTQ over https.
# 2. A 40,000-pair random subsample (same reads in R1 and R2) for alignment.
# 3. SARS-CoV-2 reference genome NC_045512.2 (Wuhan-Hu-1, 29,903 bp) from NCBI E-utilities.
# 4. PMS2 region (hg19 chr7:6,010,556-6,048,680) as BED files from the UCSC REST API:
#    RefSeq transcripts, ENCODE TF ChIP-seq clusters, ENCODE DNase clusters, common dbSNP 153.

suppressPackageStartupMessages({
  library(ShortRead)
  library(jsonlite)
})
options(timeout = 600)

dir_s2 <- file.path("data", "s2")
dir.create(dir_s2, recursive = TRUE, showWarnings = FALSE)
f <- function(x) file.path(dir_s2, x)

get <- function(url, dest) {
  if (file.exists(dest)) { message("skip  ", dest); return(invisible(dest)) }
  message("fetch ", dest)
  download.file(url, dest, mode = "wb", quiet = TRUE)
  invisible(dest)
}

# ---- 1. raw FASTQ (ENA mirror of SRA run SRR15067740) ----
ena <- "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR150/040/SRR15067740/"
get(paste0(ena, "SRR15067740_1.fastq.gz"), f("SRR15067740_1.fastq.gz"))
get(paste0(ena, "SRR15067740_2.fastq.gz"), f("SRR15067740_2.fastq.gz"))

# ---- 2. paired subsample: the same 40,000 read pairs from R1 and R2 ----
if (!all(file.exists(f(c("s2_R1.fastq.gz", "s2_R2.fastq.gz"))))) {
  message("subsample 40,000 pairs")
  r1 <- readFastq(f("SRR15067740_1.fastq.gz"))
  r2 <- readFastq(f("SRR15067740_2.fastq.gz"))
  stopifnot(length(r1) == length(r2))
  set.seed(2027)
  i <- sort(sample(length(r1), 40000))
  writeFastq(r1[i], f("s2_R1.fastq.gz"), compress = TRUE)
  writeFastq(r2[i], f("s2_R2.fastq.gz"), compress = TRUE)
  rm(r1, r2); invisible(gc())
} else message("skip  subsample")

# ---- 3. reference genome ----
get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=fasta&retmode=text",
    f("NC_045512.2.fasta"))

# ---- 4. PMS2 region BED files from the UCSC REST API (hg19) ----
# UCSC returns 0-based starts (chromStart / txStart), which is exactly what BED wants.
ucsc <- function(track) {
  url <- paste0("https://api.genome.ucsc.edu/getData/track?genome=hg19;track=", track,
                ";chrom=chr7;start=6010556;end=6048680")
  fromJSON(url)[[track]]
}
write_bed <- function(df, dest) {
  write.table(df, dest, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
if (!file.exists(f("PMS2.bed"))) {
  message("fetch ", f("PMS2.bed"))
  g <- ucsc("ncbiRefSeqCurated")
  g <- g[g$name2 == "PMS2", ]
  write_bed(data.frame(g$chrom, g$txStart, g$txEnd, g$name, 0, g$strand), f("PMS2.bed"))
}
if (!file.exists(f("PMS2_TF.bed"))) {
  message("fetch ", f("PMS2_TF.bed"))
  t <- ucsc("wgEncodeRegTfbsClusteredV3")
  write_bed(data.frame(t$chrom, t$chromStart, t$chromEnd, t$name, t$score), f("PMS2_TF.bed"))
}
if (!file.exists(f("PMS2_DNAse.bed"))) {
  message("fetch ", f("PMS2_DNAse.bed"))
  d <- ucsc("wgEncodeRegDnaseClusteredV3")
  write_bed(data.frame(d$chrom, d$chromStart, d$chromEnd, paste0("DHS_", seq_len(nrow(d))), d$score),
            f("PMS2_DNAse.bed"))
}
if (!file.exists(f("PMS2_SNP.bed"))) {
  message("fetch ", f("PMS2_SNP.bed"))
  s <- ucsc("dbSnp153Common")
  write_bed(data.frame(s$chrom, s$chromStart, s$chromEnd, s$name), f("PMS2_SNP.bed"))
}

# Offline copy of the ClinVar lookup in session-2.Rmd (D3), used if NCBI is unreachable in class
if (!file.exists(f("clinvar_s2.rds"))) {
  message("fetch ", f("clinvar_s2.rds"))
  library(httr2)
  eutils <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
  get_json <- function(fn, ...) request(paste0(eutils, fn)) |> req_url_query(..., retmode = "json") |>
    req_retry(max_tries = 5) |> req_timeout(30) |> req_perform() |> resp_body_json()
  tab <- do.call(rbind, lapply(c("rs3918290", "rs28934578", "rs116855232"), function(rs) {
    ids <- unlist(get_json("esearch.fcgi", db = "clinvar", term = rs)$esearchresult$idlist)
    Sys.sleep(0.4)
    sm <- get_json("esummary.fcgi", db = "clinvar", id = paste(ids, collapse = ","))
    Sys.sleep(0.4)
    do.call(rbind, lapply(sm$result$uids, function(u) {
      r <- sm$result[[u]]
      data.frame(rs = rs, clinvar_id = u, title = r$title,
                 classification = r$germline_classification$description,
                 review = r$germline_classification$review_status)
    }))
  }))
  attr(tab, "date") <- Sys.Date()
  saveRDS(tab, f("clinvar_s2.rds"))
}

print(data.frame(file = list.files(dir_s2),
                 MB = round(file.size(list.files(dir_s2, full.names = TRUE)) / 1e6, 2)))
