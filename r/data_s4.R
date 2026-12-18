# data_s4.R — cache Session 4 data into data/s4/ (idempotent; ~3 MB total)
# Run from the repo root:  Rscript r/data_s4.R
#
# What it fetches
#   - AlphaFold DB API record for BRAF (P15056) and TP53 (P04637)       (JSON, small)
#   - BRAF AlphaFold model (.pdb) and PAE matrix (.json)                (~2 MB)
#   - TP53 AlphaMissense per-protein table from AlphaFold DB (.csv)     (~140 kB)
#   - AlphaMissenseR ClinVar table (cached by BiocFileCache, ~ few MB);
#     TP53 rows saved as data/s4/tp53_clinvar.csv
# maftools TCGA-LAML ships inside the maftools package (no download).
#
# Why not am_data("hg38")? It is a 643 MB download plus a DuckDB copy; the
# per-protein AlphaMissense CSV on AlphaFold DB has the same scores for TP53 at
# 140 kB. The full AlphaMissenseR route is shown (eval=FALSE) in session-4.Rmd.

suppressPackageStartupMessages({
  library(httr2)
  library(jsonlite)
})

dir.create("data/s4", recursive = TRUE, showWarnings = FALSE)
ua <- "CCI-bioinformatics-course"   # AFDB /files/ returns 403 to the default httr2 agent

get_file <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 1000) return(invisible(dest))
  message("Downloading ", basename(dest))
  request(url) |> req_user_agent(ua) |> req_retry(max_tries = 3) |>
    req_perform(path = dest)
  invisible(dest)
}

afdb_record <- function(acc) {
  dest <- file.path("data/s4", paste0("afdb_", acc, ".json"))
  if (!file.exists(dest)) {
    request(paste0("https://alphafold.ebi.ac.uk/api/prediction/", acc)) |>
      req_user_agent(ua) |> req_perform(path = dest)
  }
  fromJSON(dest, simplifyVector = FALSE)[[1]]
}

braf <- afdb_record("P15056")
tp53 <- afdb_record("P04637")

get_file(braf$pdbUrl,     "data/s4/braf_afdb.pdb")
get_file(braf$paeDocUrl,  "data/s4/braf_pae.json")
get_file(tp53$amAnnotationsUrl, "data/s4/tp53_alphamissense.csv")

# ClinVar labels used in the AlphaMissense paper (via AlphaMissenseR).
# duckdb 2.x: the very first call creates the table and can then fail to
# reconnect read-only; a second call works. Hence try() + retry.
if (!file.exists("data/s4/tp53_clinvar.csv")) {
  suppressPackageStartupMessages({ library(AlphaMissenseR); library(dplyr) })
  cv <- try(clinvar_data(), silent = TRUE)
  if (inherits(cv, "try-error")) { db_disconnect_all(); cv <- clinvar_data() }
  tp53_cv <- cv |> filter(protein_variant %like% "P04637:%") |> collect()
  write.csv(tp53_cv, "data/s4/tp53_clinvar.csv", row.names = FALSE)
  db_disconnect_all()
}

message("data/s4 ready: ", paste(list.files("data/s4"), collapse = ", "))
message("Total size (MB): ",
        round(sum(file.size(list.files("data/s4", full.names = TRUE))) / 1e6, 2))
