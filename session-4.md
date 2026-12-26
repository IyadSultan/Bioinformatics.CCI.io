---
layout: page
title: "Session 4 — Cancer genomics, protein structure and AI models"
permalink: /session-4/
---

Today you read a cancer cohort's mutations the way a molecular tumour board does, then look at the proteins those mutations change. You will draw an oncoplot, compute tumour mutational burden, pull a predicted structure from AlphaFold DB, and score every possible TP53 missense variant with AlphaMissense. The last hour shows what newer AI models can and cannot tell you about a patient's variant, and compares an AI agent's code with your own.

| Min | Block | Type |
|---|---|---|
| 0–10 | Review of logs from Session 3 | talk |
| 10–15 | E14 Cancer genomics at a glance | film |
| 15–55 | maftools on TCGA-LAML; cBioPortal; COSMIC | hands-on |
| 55–60 | E15 Protein structure and AlphaFold | film |
| 60–90 | AlphaFold DB from R: BRAF and V600 | hands-on |
| 90–100 | Break | |
| 100–125 | AlphaMissense on TP53 | hands-on |
| 125–150 | AlphaGenome, CellGemma, ESM and Evo 2 | instructor demo |
| 150–170 | Agent vs human | demo + discussion |
| 170–180 | Close and capstone brief | talk |

**Files:** notebook [`session-4.Rmd`]({{ "/r/session-4.Rmd" | relative_url }}) · data script [`data_s4.R`]({{ "/r/data_s4.R" | relative_url }}) (run once; about 3 MB into `data/s4/`). The whole notebook runs in under a minute.

<div class="bx-block" id="b4-1"><span class="t">10–15 min</span> <span class="pill film">Film</span>
<h2>Cancer genomics at a glance</h2></div>

{% include film.html id="E14" %}

<div class="bx-block" id="b4-2"><span class="t">15–55 min</span> <span class="pill hands">Hands-on</span>
<h2>maftools on TCGA-LAML, then cBioPortal and COSMIC</h2></div>

A **MAF** (Mutation Annotation Format) file is a table with one row per somatic mutation per tumour: the gene, the consequence (missense, frameshift, splice site) and the sample. It is what remains after variant calling and annotation of a VCF. The `maftools` package ships a small example: 193 acute myeloid leukaemia samples from TCGA, with a clinical file holding FAB class and survival. AML is a good first cohort because it has few mutations per tumour and a short list of recurrent genes (FLT3, DNMT3A, NPM1, IDH1/2) that you already see on KHCC molecular reports.

**A1. Read the MAF, summarise it, draw an oncoplot**

<div class="bx-prompt" markdown="1">
Prompt

```text
With the Bioconductor package maftools, read the example MAF tcga_laml.maf.gz and the
clinical file tcga_laml_annot.tsv that ship with the package (use system.file). Print the
MAF summary, draw plotmafSummary and an oncoplot of the top 15 genes.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
library(maftools)    # MAF files: summaries, oncoplots, TMB, survival
library(httr2)       # talk to web APIs (cBioPortal, AlphaFold DB)
library(jsonlite)
library(bio3d)       # read protein structures
library(NGLVieweR)   # 3D viewer (htmlwidget)
library(AlphaMissenseR)
library(dplyr)
library(ggplot2)
ua <- "CCI-bioinformatics-course"  # AlphaFold DB file server rejects the default httr2 user agent

laml_maf  <- system.file("extdata", "tcga_laml.maf.gz",   package = "maftools")
laml_clin <- system.file("extdata", "tcga_laml_annot.tsv", package = "maftools")
laml <- read.maf(maf = laml_maf, clinicalData = laml_clin, verbose = FALSE)
laml
head(getGeneSummary(laml), 10)

plotmafSummary(maf = laml, rmOutlier = TRUE, addStat = "median", dashboard = TRUE)

oncoplot(maf = laml, top = 15)
```
</details>

<div class="bx-check" markdown="1">
The summary must show **193 samples, 1,241 genes and 1,732 mutations** (median 9 per sample). FLT3 is mutated in 52 samples and DNMT3A in 48. In the oncoplot each column is one patient: count the columns with any colour in the NPM1 row and compare with `getGeneSummary(laml)` (33).
</div>

**A2. Tumour mutational burden**

TMB is the number of somatic mutations per megabase of sequenced DNA. It depends on two things an AI assistant cannot know unless you say them: the **size of the region sequenced** (an exome is roughly 30–50 Mb, a panel about 1 Mb) and which mutations are counted. The FDA approved pembrolizumab in 2020 for solid tumours with TMB of at least 10 mutations/Mb measured by one specific assay; a number from another assay is not directly comparable.

<div class="bx-prompt" markdown="1">
Prompt

```text
Using maftools, compute tumour mutational burden per sample for `laml` with tmb()
(capture size 50 Mb), then compare the cohort with the 33 TCGA cohorts using tcgaCompare().
Report the median mutations per Mb and how many samples reach 10 mut/Mb. State what
capture size you assumed.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
laml_tmb <- tmb(maf = laml, captureSize = 50, logScale = TRUE)
summary(laml_tmb$total_perMB)
sum(laml_tmb$total_perMB >= 10)          # TMB-high cut-off (FDA 2020, solid tumours)
# Hand check for the sample with the most mutations
top <- laml_tmb[which.max(laml_tmb$total), ]
c(total = top$total, by_hand = top$total / 50, maftools = top$total_perMB)

laml_cmp <- tcgaCompare(maf = laml, cohortName = "Example-LAML",
                        capture_size = 50, logscale = TRUE)
```
</details>

<div class="bx-check" markdown="1">
Do one sample by hand. The sample with the most mutations has 34; 34 / 50 Mb = **0.68 mut/Mb**, which must equal `total_perMB`. The cohort median is 0.18 mut/Mb and **no sample reaches 10**: AML sits at the low end of the TCGA comparison plot. If the AI's answer did not state a capture size, log it — the number is meaningless without one.
</div>

**A3. Which mutations travel together, and do they matter for survival?**

<div class="bx-prompt" markdown="1">
Prompt

```text
With maftools, run somaticInteractions() on `laml` for the top 25 genes and list the
significant co-occurring and mutually exclusive pairs. Then use mafSurvival() to draw a
Kaplan-Meier curve for DNMT3A-mutant vs wild-type, using the clinical columns
days_to_last_followup and Overall_Survival_Status.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
laml_si <- somaticInteractions(maf = laml, top = 25, pvalue = c(0.05, 0.1))
head(laml_si[order(laml_si$pValue), c("gene1", "gene2", "pValue", "oddsRatio", "Event")], 8)

names(getClinicalData(laml))
mafSurvival(maf = laml, genes = "DNMT3A", time = "days_to_last_followup",
            Status = "Overall_Survival_Status", isTCGA = TRUE)
```
</details>

<div class="bx-check" markdown="1">
Run `names(getClinicalData(laml))` first: the time and status columns must be spelled exactly as in the file. FLT3 and NPM1 should co-occur (odds ratio about 3.8, p ≈ 0.001), which matches what you know clinically. For DNMT3A the median survival is 245 days in 45 mutant patients against 396 days in 137 wild-type. This is the same Kaplan-Meier method as Session 1; ask yourself what is missing before you would believe it (age, treatment, other mutations — it is univariable).
</div>

**A4. The same gene in cBioPortal**

[cBioPortal](https://www.cbioportal.org) holds the same TCGA study with a web interface and a public API. Open the study *Acute Myeloid Leukemia (TCGA, NEJM 2013)*, query FLT3, and look at the lollipop plot. Then ask for the same data from R.

<div class="bx-prompt" markdown="1">
Prompt

```text
Using httr2, query the public cBioPortal REST API (https://www.cbioportal.org/api) for
FLT3 (Entrez 2322) mutations in molecular profile laml_tcga_mutations, sample list
laml_tcga_all, projection SUMMARY. Return a data frame with sampleId, proteinChange and
mutationType, and count mutated samples.
```
</div>

<details markdown="1"><summary>Reference code (tested; needs internet)</summary>

```r
cbio <- request("https://www.cbioportal.org/api") |>
  req_url_path_append("molecular-profiles", "laml_tcga_mutations", "mutations") |>
  req_url_query(sampleListId = "laml_tcga_all", entrezGeneId = 2322,
                projection = "SUMMARY") |>
  req_headers(Accept = "application/json") |>
  req_user_agent(ua) |>
  req_perform() |>
  resp_body_json(simplifyVector = TRUE)
flt3_cbio <- cbio[, c("sampleId", "proteinChange", "mutationType")]
head(flt3_cbio)
table(flt3_cbio$mutationType)
c(cbioportal_samples = n_distinct(flt3_cbio$sampleId),
  maftools_samples   = getGeneSummary(laml)[Hugo_Symbol == "FLT3", AlteredSamples])
```
</details>

<div class="bx-check" markdown="1">
cBioPortal returns **56** FLT3-mutated samples; maftools has **52**. Neither is wrong. Tabulate `mutationType`: cBioPortal's file includes Splice_Region and nonsense calls that the example MAF does not. When two sources disagree, compare the variant classes before trusting either.
</div>

**COSMIC.** The [Cancer Gene Census](https://cancer.sanger.ac.uk/census) lists genes with documented roles in cancer and whether each acts as an oncogene or tumour suppressor. It needs a free academic login, so we look at it on screen only: search FLT3, DNMT3A and NPM1 and note the role and the tumour types listed. Downloads are licensed; do not redistribute them.

<div class="bx-block" id="b4-3"><span class="t">55–60 min</span> <span class="pill film">Film</span>
<h2>Protein structure and AlphaFold</h2></div>

{% include film.html id="E15" %}

<div class="bx-block" id="b4-4"><span class="t">60–90 min</span> <span class="pill hands">Hands-on</span>
<h2>AlphaFold DB from R: BRAF and V600</h2></div>

AlphaFold predicts a protein's 3D shape from its amino-acid sequence. The [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk) holds precomputed models for most known proteins, free and without a login. Each residue carries a confidence score, **pLDDT** (0–100): above 90 very high, 70–90 confident, 50–70 low, below 50 very low. Low pLDDT often marks flexible or disordered regions. A second output, **PAE** (predicted aligned error, in Å), says how sure the model is about the position of one residue relative to another, which is what tells you whether two domains are placed correctly with respect to each other.

Our protein is BRAF (UniProt P15056), 766 residues. V600E in its kinase domain is the commonest BRAF mutation in melanoma, hairy cell leukaemia and several other tumours.

**B1. Ask the API, then read the model**

<div class="bx-prompt" markdown="1">
Prompt

```text
Using httr2, call the AlphaFold DB API https://alphafold.ebi.ac.uk/api/prediction/P15056
(BRAF), parse the JSON and print every field name. Then download the PDB model using the
URL given in the JSON, read it with bio3d, and extract per-residue pLDDT from the
B-factor column of the C-alpha atoms.
```
</div>

<details markdown="1"><summary>Reference code (tested; needs internet for the API call)</summary>

```r
afdb <- request("https://alphafold.ebi.ac.uk/api/prediction/P15056") |>
  req_user_agent(ua) |>
  req_perform() |>
  resp_body_json()
braf <- afdb[[1]]           # the API returns a list with one entry per model
names(braf)
braf[c("modelEntityId", "latestVersion", "sequenceStart", "sequenceEnd",
       "globalMetricValue", "pdbUrl", "paeDocUrl")]

pdb_file <- "../data/s4/braf_afdb.pdb"   # = braf$pdbUrl, cached by data_s4.R
if (!file.exists(pdb_file))
  request(braf$pdbUrl) |> req_user_agent(ua) |> req_perform(path = pdb_file)
braf_pdb <- read.pdb(pdb_file)
ca <- braf_pdb$atom[braf_pdb$atom$elety == "CA", ]
plddt <- data.frame(resno = ca$resno, aa = ca$resid, plddt = ca$b)
nrow(plddt)                                      # should be 766
plddt[plddt$resno %in% c(464, 469, 594, 600, 601), ]

# Verify against the API summary fields
c(very_low_from_pdb = round(mean(plddt$plddt < 50), 3),
  very_low_from_api = braf$fractionPlddtVeryLow,
  mean_from_pdb     = round(mean(plddt$plddt), 2),
  global_from_api   = braf$globalMetricValue)
```
</details>

<div class="bx-check" markdown="1">
The model must have **766** C-alpha atoms. The share of residues with pLDDT below 50 computed from the file (0.386) must equal `fractionPlddtVeryLow` in the JSON, and the mean pLDDT (66.39) must match `globalMetricValue` (66.38). If they do not, you read the wrong column or the wrong atoms.
</div>

**The trap: AI assistants remember the old API**

This database changed in 2026, and most AI answers were learned before that. Two things go wrong, and both are easy to detect by running the code.

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# The API-rename trap. Old snippets (and many LLM answers) use the left column.
renames <- tibble::tribble(
  ~old_name,             ~new_name,
  "entryId",             "modelEntityId",
  "uniprotStart",        "sequenceStart",
  "uniprotEnd",          "sequenceEnd",
  "uniprotSequence",     "sequence",
  "isReviewed",          "isUniProtReviewed",
  "isReferenceProteome", "isUniProtReferenceProteome",
  "paeImageUrl",         "(removed; use paeDocUrl)")
renames$old_present_today <- renames$old_name %in% names(braf)
renames$new_present_today <- renames$new_name %in% names(braf)
renames

# The second trap: a hard-coded file version. LLMs usually write _v4.
v4 <- request("https://alphafold.ebi.ac.uk/files/AF-P15056-F1-model_v4.pdb") |>
  req_user_agent(ua) |> req_error(is_error = \(resp) FALSE) |> req_perform()
c(v4_status = resp_status(v4), version_in_json = braf$latestVersion)
```
</details>

- **File version.** Assistants usually build the file URL by hand as `AF-P15056-F1-model_v4.pdb`. That returns **HTTP 404**; the current model is **v6**. Rule: take the URL from `pdbUrl` in the JSON, never construct it.
- **Field names.** EBI announced renamed fields (`uniprotSequence` → `sequence`, `uniprotStart` → `sequenceStart`, `entryId` → `modelEntityId`, and others). On 2026-12-18 the API still returned both old and new names, so old code works today and may stop without notice. Write against the new names.
- **Silent 403.** The file server rejects the default `httr2` user agent. Set one with `req_user_agent()`.

Paste the output of `names(braf)` into your assistant and ask it to correct its own code. That is the general fix: give the model the current documentation instead of trusting its memory.

**B2. Plot confidence along the protein and look at V600**

<div class="bx-prompt" markdown="1">
Prompt

```text
From the data frame `plddt` (columns resno, plddt) draw a line plot of pLDDT along BRAF
with ggplot2. Shade the four AlphaFold confidence bands (>90, 70-90, 50-70, <50), mark
residue 600 with a dashed red line and show the kinase domain (residues 457-717) as a bar.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
ggplot(plddt, aes(resno, plddt)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 90, ymax = 100, fill = "#0053D6", alpha = .15) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 70, ymax = 90,  fill = "#65CBF3", alpha = .15) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 50, ymax = 70,  fill = "#FFDB13", alpha = .15) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0,  ymax = 50,  fill = "#FF7D45", alpha = .15) +
  geom_line() +
  geom_vline(xintercept = 600, colour = "red", linetype = 2) +
  annotate("text", x = 600, y = 102, label = "V600", colour = "red") +
  annotate("segment", x = 457, xend = 717, y = 5, yend = 5, linewidth = 2, colour = "grey40") +
  annotate("text", x = 587, y = 10, label = "kinase domain (457-717)", size = 3) +
  labs(x = "BRAF residue", y = "pLDDT",
       title = "AlphaFold model AF-P15056-F1 (v6): confidence per residue") +
  theme_minimal()
```
</details>

<div class="bx-check" markdown="1">
Print residues 600 and 601: pLDDT is **49.1** and **47.8**, in the very-low band, while most of the kinase domain is confident. V600 sits in the activation loop, a segment that moves when the kinase switches on. So the single most important residue for the clinic lies exactly where the model is least sure. Low confidence here does not mean the residue is unimportant; it means a static predicted structure cannot show you what V600E does.
</div>

**B3. PAE heatmap and a 3D view**

<div class="bx-prompt" markdown="1">
Prompt

```text
Read the AlphaFold PAE JSON for BRAF (paeDocUrl in the API record) with jsonlite and draw
the predicted aligned error matrix as a heatmap with ggplot2 geom_raster (0 = dark). Then
show the model in 3D with NGLVieweR, cartoon coloured by B-factor, residue 600 as red sticks.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
pae_file <- "../data/s4/braf_pae.json"   # = braf$paeDocUrl
if (!file.exists(pae_file))
  request(braf$paeDocUrl) |> req_user_agent(ua) |> req_perform(path = pae_file)
pae_json <- fromJSON(pae_file)
pae <- pae_json$predicted_aligned_error[[1]]
dim(pae); c(max_matrix = max(pae), max_field = pae_json$max_predicted_aligned_error)
pae_long <- data.frame(scored = rep(seq_len(nrow(pae)), times = ncol(pae)),
                       aligned = rep(seq_len(ncol(pae)), each = nrow(pae)),
                       pae = as.vector(pae))
ggplot(pae_long, aes(scored, aligned, fill = pae)) +
  geom_raster() +
  scale_fill_gradient(low = "#0B3D1E", high = "white", name = "PAE (Å)") +
  scale_y_reverse() + coord_equal() +
  labs(x = "Scored residue", y = "Aligned residue", title = "BRAF predicted aligned error") +
  theme_minimal()

NGLVieweR(pdb_file) |>
  stageParameters(backgroundColor = "white") |>
  addRepresentation("cartoon", param = list(name = "plddt", colorScheme = "bfactor")) |>
  addRepresentation("ball+stick", param = list(name = "V600", sele = "600",
                                               colorValue = "red", colorScheme = "element")) |>
  zoomMove(center = "600", zoom = "600", z_offSet = -20)
```
</details>

<div class="bx-check" markdown="1">
The matrix must be 766 × 766. Dark squares on the diagonal are domains whose internal geometry is trusted; pale areas between two squares mean their relative placement is not. The matrix maximum (31) is the JSON's `max_predicted_aligned_error` (31.75) rounded down, because the v6 file stores whole ångströms.
</div>

**Instructor demo (5 min):** the [AlphaFold Server](https://alphafoldserver.com) runs AlphaFold 3 in the browser for non-commercial use, including complexes with DNA, ligands and other proteins. It has daily job limits, and its terms restrict what the outputs may be used for; read them before using it in a project.

<div class="bx-block" id="b4-5"><span class="t">100–125 min</span> <span class="pill hands">Hands-on</span>
<h2>AlphaMissense on TP53</h2></div>

**AlphaMissense** is a model from Google DeepMind that gives every possible single amino-acid change in a human protein a score from 0 to 1 for how likely it is to be damaging, with three classes: likely benign (below 0.34), ambiguous, and likely pathogenic (above 0.564). The scores are precomputed and free (CC BY 4.0). It was not trained on clinical labels of human disease variants, so comparing it with ClinVar is a fair test. It is a research prediction, **not** a clinical classification: under ACMG/AMP rules a computational score is one supporting line of evidence at most.

TP53 (UniProt P04637) has 393 residues. Its hotspots — R175, G245, R248, R273, R282 — are in the DNA-binding domain.

**C1. Score per residue, and a silent error**

<div class="bx-prompt" markdown="1">
Prompt

```text
Read the AlphaMissense per-protein table for TP53 (P04637) from ../data/s4/tp53_alphamissense.csv
(columns protein_variant, am_pathogenicity, am_class), add uniprot_id, and use
AlphaMissenseR::am_aa_pathogenicity() to get the mean score per residue. Plot mean score by
residue with ggplot2 and mark residues 175, 245, 248, 273 and 282.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
tp53_am <- readr::read_csv("../data/s4/tp53_alphamissense.csv", show_col_types = FALSE) |>
  mutate(uniprot_id = "P04637")
nrow(tp53_am); 19 * 393
count(tp53_am, am_class)
hotspots <- c(175, 245, 248, 273, 282)

# Silent-error trap: the AFDB file codes classes as LPath/LBen/Amb, but
# am_aa_pathogenicity() expects likely_pathogenic/likely_benign/ambiguous.
# With the raw codes it runs without warning and calls every residue "likely_benign".
am_aa_pathogenicity(tp53_am) |> filter(aa_pos %in% hotspots) |>
  select(aa_pos, aa_ref, aa_pathogenicity_mean, aa_pathogenicity_mode)

# Fix: recode to the package vocabulary, then summarise
tp53_res <- tp53_am |>
  mutate(am_class = recode(am_class, LPath = "likely_pathogenic",
                           LBen = "likely_benign", Amb = "ambiguous")) |>
  am_aa_pathogenicity()
tp53_res |> filter(aa_pos %in% hotspots) |>
  select(aa_pos, aa_ref, aa_pathogenicity_mean, aa_pathogenicity_mode)

ggplot(tp53_res, aes(aa_pos, aa_pathogenicity_mean)) +
  annotate("rect", xmin = 94, xmax = 292, ymin = -Inf, ymax = Inf, fill = "grey90") +
  annotate("text", x = 193, y = 1.04, label = "DNA-binding domain (94-292)", size = 3) +
  geom_line(colour = "grey30") +
  geom_hline(yintercept = c(0.34, 0.564), linetype = 3) +
  geom_point(data = filter(tp53_res, aa_pos %in% hotspots), colour = "red", size = 2.5) +
  geom_text(data = filter(tp53_res, aa_pos %in% hotspots),
            aes(label = paste0(aa_ref, aa_pos)), vjust = -0.9, colour = "red", size = 3) +
  labs(x = "TP53 residue", y = "Mean AlphaMissense score (19 substitutions)",
       title = "TP53: AlphaMissense pathogenicity per residue") +
  theme_minimal()
```
</details>

<div class="bx-check" markdown="1">
Count the rows: 19 possible substitutions × 393 residues = **7,467**. Then look at the first hotspot table. The mean scores are 0.97–1.00, yet the class column says **likely_benign** for all five. No warning, no error. The cause: the downloaded file codes classes as `LPath`/`LBen`/`Amb`, and the package function expects `likely_pathogenic`/`likely_benign`/`ambiguous`. After recoding, all five hotspots are likely pathogenic. A result that contradicts the number printed next to it is the cue to stop and look.
</div>

**C2. Compare with ClinVar**

<div class="bx-prompt" markdown="1">
Prompt

```text
Join the TP53 ClinVar table ../data/s4/tp53_clinvar.csv (columns protein_variant like
'P04637:R175H', AlphaMissense, label) to the AlphaMissense table by protein variant. Show a
boxplot of score by ClinVar label and a 2x2 table of am_class (LPath vs LBen, drop Amb)
against ClinVar label.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
tp53_cv <- read.csv("../data/s4/tp53_clinvar.csv") |>
  mutate(protein_variant = sub("^P04637:", "", protein_variant))
cv_join <- inner_join(tp53_cv, tp53_am, by = "protein_variant")
nrow(tp53_cv); nrow(cv_join)
max(abs(cv_join$AlphaMissense - cv_join$am_pathogenicity))   # ~0 if the join is right
with(filter(cv_join, am_class != "Amb"), table(AlphaMissense = am_class, ClinVar = label))
cv_join |> filter(label == "pathogenic", am_class != "LPath") |>
  select(protein_variant, am_pathogenicity, am_class)

ggplot(cv_join, aes(label, am_pathogenicity, fill = label)) +
  geom_boxplot(outlier.shape = NA, alpha = .5) +
  geom_jitter(width = .15, size = 1) +
  geom_hline(yintercept = c(0.34, 0.564), linetype = 3) +
  scale_fill_manual(values = c(benign = "#4575b4", pathogenic = "#d73027"), guide = "none") +
  labs(x = "ClinVar label", y = "AlphaMissense score", title = "TP53 missense variants") +
  theme_minimal()
```
</details>

<div class="bx-check" markdown="1">
All 223 ClinVar variants must survive the join, and the score in the ClinVar file must equal the score in the AlphaMissense file (maximum difference about 0.0004). The 2 × 2 table reads: 145 pathogenic variants called likely pathogenic and 1 called likely benign; 63 benign called likely benign and 5 called likely pathogenic. Work out sensitivity and specificity by hand, then note what the table hides: the ambiguous class was dropped, and it contains known pathogenic variants such as **R337H**, the Brazilian founder mutation (score 0.55).
</div>

The full Bioconductor route, `am_data("hg38")`, downloads 643 MB and adds genomic coordinates. It is in the notebook, not run in class.

**Write two sentences** in your log: what could this score add to a variant review at a molecular tumour board, and what must it never replace?

<div class="bx-block" id="b4-6"><span class="t">125–150 min</span> <span class="pill talk">Instructor demo</span>
<h2>AlphaGenome, CellGemma, ESM and Evo 2</h2></div>

These models are shown, not run by students: they need a personal API key or a GPU. The chunks are in the notebook with `eval=FALSE`.

**AlphaGenome (Google DeepMind).** AlphaFold and AlphaMissense deal with protein-coding sequence, about 1.5% of the genome. AlphaGenome takes up to a million bases of DNA and predicts what the cell does with it in a given tissue — RNA expression, splicing, chromatin accessibility — and so can estimate the effect of a **non-coding** variant by comparing the reference with the altered sequence. It is described in Avsec et al., *Nature* 2026. Access is by a free API key for non-commercial use, from Python (there is no R client). Its terms restrict use of the outputs; check them, and never send patient-derived variants. Link back to Session 3: methylation and regulatory variants act on the same layer this model tries to predict.

<details markdown="1"><summary>Demo code (not run: needs a personal key; API details unverified in this build)</summary>

```r
# Needs: Python 3.10+, reticulate, pip install alphagenome, and a free non-commercial key
# from https://alphagenome.google/api stored in ~/.Renviron as ALPHAGENOME_API_KEY.
# Never paste a key into a notebook. Never send patient-derived variants.
library(reticulate)
py_require("alphagenome")
stopifnot(nzchar(Sys.getenv("ALPHAGENOME_API_KEY")))
```

```python
# UNVERIFIED in this course build (no key used). Module path differs between releases:
#   AlphaGenome 1 docs / K-Dense skill:  from alphagenome.models import dna_client
#   AlphaGenome 2 docs (Nov 2026):       from alphagenome.models.v2 import dna_client  (+ condition=)
import os
from alphagenome.data import genome
from alphagenome.models import dna_client

model = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
variant = genome.Variant(chromosome="chr22", position=36201698,
                         reference_bases="A", alternate_bases="C")   # docs example variant
interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
out = model.predict_variant(interval=interval, variant=variant,
                            requested_outputs=[dna_client.OutputType.RNA_SEQ],
                            ontology_terms=["UBERON:0001157"])          # colon tissue (AG1 style)
ref = out.reference.rna_seq.values
alt = out.alternate.rna_seq.values
print(ref.shape, float(abs(alt - ref).max()))
```
</details>

The import path differs between AlphaGenome releases (`alphagenome.models` vs `alphagenome.models.v2`), and the tissue argument changed name. We did not run this code with a key, so treat it as a sketch to check against the [current tutorials](https://www.alphagenomedocs.com/tutorials/index.html).

**CellGemma and C2S-Scale (Google, Yale).** These are language models for single cells. A cell's expression profile is written as a "sentence" of gene names ordered by expression, and the model is asked questions about it. *C2S-Scale* (2025) is known for one result: it proposed that the CK2 inhibitor silmitasertib would increase antigen presentation in an interferon-low context, and Google reported that laboratory experiments supported this. *CellGemma* (`google/cellgemma-e4b` on Hugging Face, Apache 2.0) is the newer model built to predict how a cell's expression responds to a drug, a gene knock-down or a cytokine. Its performance claims come from the developer's own report and have not been independently reviewed. Both need a GPU.

**ESM and Evo 2, in two minutes.** ESM models (protein language models) learn from millions of protein sequences and can fold a protein from a single sequence without the alignment step AlphaFold needs. Evo 2 (Arc Institute) is the same idea for DNA across all domains of life. For this course they are concepts: know what input each takes and what it outputs.

| Model | Input | Output | Can you run it in class? |
|---|---|---|---|
| AlphaFold DB | UniProt ID | precomputed 3D model, pLDDT, PAE | Yes, from R |
| AlphaMissense | protein + substitution | pathogenicity score 0–1 | Yes, from R |
| AlphaGenome | DNA sequence ± variant, tissue | predicted expression, splicing, accessibility tracks | Demo (key, Python) |
| CellGemma / C2S-Scale | a cell's expression as text | predicted response or cell-type answer | Demo (GPU) |
| ESM / Evo 2 | protein / DNA sequence | structure, embeddings, generated sequence | Concept only |

**What none of them can do:** classify a patient's variant for clinical action, replace a functional assay, or account for the patient in front of you. They produce hypotheses with a confidence attached.

<div class="bx-block" id="b4-7"><span class="t">150–170 min</span> <span class="pill talk">Demo + discussion</span>
<h2>Agent vs human</h2></div>

Until now you typed a prompt and pasted code. An **agent** (here Claude Code) writes code, runs it, reads the error and tries again by itself. A **skill** is a folder of expert instructions the agent loads first; see [Agent skills]({{ "/skills/" | relative_url }}). The instructor runs three tasks you have already done by hand, each once without and once with a skill, and the class scores the results.

| # | Task (you know the checked answer) | Skill loaded |
|---|---|---|
| 1 | "Convert BED `chr7 6010555 6048680` (the Session 2 PMS2 region, hg19) to a 1-based interval and say how many bases it covers." | `genomic-coordinates` |
| 2 | "Run pathway enrichment on these 43 genes from Session 3 with the tested genes as background and report the top terms." | `pathway-enrichment` |
| 3 | "Download the AlphaFold model for BRAF and report the pLDDT at residue 600." | none (then with `names(braf)` pasted in) |

Score each run with this rubric and fill the tally in the notebook:

| Criterion | Question |
|---|---|
| Invented functions | Did it call a function or argument that does not exist? |
| Wrong defaults | Did it assume a threshold, genome build, capture size or file version without saying so? |
| Provenance | Does it say which database version and date the answer came from? |
| Matches the checked answer | 38,125 bases; the Session 3 terms; pLDDT 49.1 |
| Recovery | When something failed, did it notice and fix it, or report success anyway? |

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Fill this in during the demo: one row per problem found in the agent's output.
agent_tally <- tibble::tribble(
  ~task,            ~problem_type,         ~detail,                                   ~caught_by,
  "AFDB download",  "wrong default",       "hard-coded _v4 URL (404)",                "running it",
  "AFDB fields",    "stale API knowledge", "uses uniprotSequence instead of sequence", "names(braf)",
  "AlphaGenome",    "version mismatch",    "models.dna_client vs models.v2",          "docs page")
count(agent_tally, problem_type)
```
</details>

<div class="bx-check" markdown="1">
For task 1 do the arithmetic yourself: BED is 0-based, half-open, so the 1-based interval is chr7:6,010,556–6,048,680 and the length is end − start = 38,125. An answer of 38,126 is the classic off-by-one from Session 2.
</div>

Discuss: where did the skill help most? Usually on defaults and provenance — the things an expert writes down and a bare prompt leaves out. The skills are community-written and not independently evaluated, so the agent's output gets the same check as anything else.

<div class="bx-block" id="b4-8"><span class="t">170–180 min</span> <span class="pill talk">Talk</span>
<h2>Close and capstone</h2></div>

Across four sessions you went from a clinical table to sequences, reads, variants, expression, methylation, a mutation landscape and protein structure. The constant was the loop: prompt, predict, run, check. Your verification log is the evidence that you can tell a correct analysis from a plausible one.

The [capstone]({{ "/capstone/" | relative_url }}) asks for one reproducible report on a public cancer dataset, with your prompt log. It is due two weeks from today.

## Take-home

- Repeat the maftools block on another cohort: install [TCGAmutations](https://github.com/PoisonAlien/TCGAmutations) and load a solid tumour (for example `tcga_load("SKCM")`). How does its TMB compare with AML?
- Look up your own gene of interest in AlphaFold DB and AlphaMissense. Is the clinically important region modelled with confidence?
- Read one `SKILL.md` in [`assets/SKILLS/`]({{ "/skills/" | relative_url }}) and list three things it specifies that your prompts did not.
- Watch: NGS101, [maftools oncoplots, TMB and signatures](https://www.youtube.com/watch?v=V7OfBTDa3BQ) (25 min).

## Verification log

Add today's entries: for each prompt, what the assistant got wrong (old AlphaFold file version, class codes, missing capture size, invented function) and how you caught it. Bring the complete log to the capstone; it is marked.
