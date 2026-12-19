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

# 4. TP53 binding motif from JASPAR (MA0106.3) and 12 promoters from Ensembl (GRCh38):
#    3 kb upstream to 2 kb downstream of the TSS of each gene's canonical transcript.
get("https://jaspar.elixir.no/api/v1/matrix/MA0106.3/?format=jaspar", "data/s1/MA0106.3_TP53.jaspar")
prom_fa <- "data/s1/p53_promoters.fasta"
if (!file.exists(prom_fa)) {
  genes <- c(CDKN1A = "ENSG00000124762", MDM2 = "ENSG00000135679", BAX = "ENSG00000087088",
             GADD45A = "ENSG00000116717", BBC3 = "ENSG00000105327", RRM2B = "ENSG00000048392",
             ACTB = "ENSG00000075624", GAPDH = "ENSG00000111640", TBP = "ENSG00000112592",
             ALB = "ENSG00000163631", HBB = "ENSG00000244734", INS = "ENSG00000254647")
  out <- character()
  for (g in names(genes)) {
    gene <- jsonlite::fromJSON(paste0("https://rest.ensembl.org/lookup/id/", genes[[g]],
                                      "?expand=1;content-type=application/json"))
    tx <- gene$Transcript[gene$Transcript$is_canonical == 1, ]
    tss <- if (tx$strand == 1) tx$start else tx$end
    s <- if (tx$strand == 1) tss - 3000 else tss - 1999
    e <- if (tx$strand == 1) tss + 1999 else tss + 3000
    sq <- readLines(sprintf("https://rest.ensembl.org/sequence/region/human/%s:%d..%d:%d?content-type=text/plain",
                            gene$seq_region_name, s, e, tx$strand), warn = FALSE)
    out <- c(out, sprintf(">%s %s chr%s:%d-%d strand %d (canonical %s TSS-3000..TSS+1999, GRCh38)",
                          g, genes[[g]], gene$seq_region_name, s, e, tx$strand, tx$id), sq)
    Sys.sleep(0.4)
  }
  writeLines(out, prom_fa)
}

# 5. Saved NCBI BLAST result for the Block 9a mystery sequence (used only if NCBI is slow in class).
#    Produced 2026-12-19 by blastn megablast against refseq_rna, Homo sapiens.
if (!file.exists("data/s1/blast_mystery.tsv")) writeLines(c(
  "query\tsubject\tidentity\tlength\tmismatches\tgaps\tq_start\tq_end\ts_start\ts_end\tevalue\tbitscore",
  "Query_2346517\tNM_004327.4\t100\t61\t0\t0\t1\t61\t3175\t3235\t5.45e-24\t113",
  "Query_2346517\tNM_021574.3\t100\t61\t0\t0\t1\t61\t3175\t3235\t5.45e-24\t113",
  "Query_2346517\tNM_005157.6\t100\t60\t0\t0\t61\t120\t273\t332\t1.96e-23\t111",
  "Query_2346517\tXR_007090492.1\t100\t60\t0\t0\t1\t60\t175\t116\t1.96e-23\t111",
  "Query_2346517\tXR_001755448.2\t100\t60\t0\t0\t1\t60\t175\t116\t1.96e-23\t111",
  "Query_2346517\tNM_007313.3\t100\t60\t0\t0\t61\t120\t1414\t1473\t1.96e-23\t111"), "data/s1/blast_mystery.tsv")

print(data.frame(file = list.files("data/s1"), kB = round(file.size(list.files("data/s1", full.names = TRUE)) / 1024, 1)))
