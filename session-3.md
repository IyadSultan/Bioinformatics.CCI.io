---
layout: page
title: "Session 3 — Expression and the epigenome"
permalink: /session-3/
---

By the end of this session you will be able to load a public RNA-seq study from GEO into R, find a batch effect with PCA, run a differential expression analysis with DESeq2 (cross-checked with edgeR), test the gene list for enriched pathways with g:Profiler, and read a 450K methylation array from raw IDAT files to the MGMT promoter. The expression data are normal colon mucosa from people with Lynch syndrome and familial adenomatous polyposis (GSE153385), the same study we used in 2021.

| Min | Block | Type |
|---|---|---|
| 0–10 | Review | talk |
| 10–15 | **E11 RNA-seq** (library → counts, normalisation, NB model, log2FC, BH-adjusted p, volcano) | film |
| 15–45 | GEOquery GSE153385 (Lynch/FAP colon): SummarizedExperiment, PCA, spot the batch | hands-on |
| 45–55 | Normalisation: library size, DESeq2 size factors, raw vs normalised counts, CPM/TPM and gene length | hands-on |
| 55–75 | DESeq2, apeglm shrinkage, EnhancedVolcano, heatmap of top genes; edgeR as cross-check | hands-on |
| 75–85 | Break | |
| 85–90 | **E12 Gene-set enrichment** (ORA vs GSEA, background set, GO/KEGG/Reactome) | film |
| 90–110 | `gprofiler2::gost()` on DE genes + `gostplot`; same list in g:Profiler web; rerun without background | hands-on |
| 110–115 | **E13 DNA methylation** (CpG, bisulfite C→T, 450K/EPIC, β vs M values, MGMT, CNS methylation classifier) | film |
| 115–150 | minfi on minfiData: IDAT → normalise → β density by group → `dmpFinder` top CpGs → MGMT promoter probes | hands-on |
| 150–172 | Challenge: from DE gene list → enrichment → one-paragraph biological story; peer check | hands-on |
| 172–180 | Verification log | |

**Files for today:** [session-3.Rmd]({{ "/r/session-3.Rmd" | relative_url }}) (the notebook with every prompt and the reference code) and [data_s3.R]({{ "/r/data_s3.R" | relative_url }}). Run `Rscript r/data_s3.R` once from the course folder before class. It caches the GEO files (about 2.3 MB) and an offline copy of the g:Profiler results in `data/s3/`. The methylation data come with the `minfiData` package, so there is nothing else to download. The whole notebook runs in under a minute on a laptop.

<div class="bx-block" id="b3-1"><span class="t">0–10 min</span> <span class="pill talk">Talk</span>
<h2>Review</h2></div>

Last session ended with a VCF: one row per variant. Today we move from DNA sequence to what the cell does with it. That means RNA (which genes are switched on, and how much) and DNA methylation (chemical marks that help switch genes off). Both are measured on thousands of features at once, so the statistics change: we will test 15,000 genes in one go and have to control false discoveries.

<div class="bx-block" id="b3-2"><span class="t">10–15 min</span> <span class="pill film">Film</span>
<h2>E11 · RNA-seq: from reads to differential expression</h2></div>

{% include film.html id="E11" %}

<div class="bx-block" id="b3-3"><span class="t">15–45 min</span> <span class="pill hands">Hands-on</span>
<h2>GEO, sample tables and the batch you cannot see in a spreadsheet</h2></div>

GEO (Gene Expression Omnibus) stores two things for each study: a **series matrix** with one row of clinical and technical information per sample, and **supplementary files** that the authors upload, often the raw count table. In GSE153385 the series matrix has no expression values at all (0 features). The counts are in a separate `.txt.gz` file. `getGEO()` returns a *list* with one element per sequencing platform, here three: two human, one mouse. This version of GEOquery (2.80) still returns `ExpressionSet` objects. We combine the sample tables ourselves and build a `SummarizedExperiment`, which is a count matrix and a sample table held together so that they cannot get out of order.

Lynch syndrome is caused by an inherited mutation in one copy of a mismatch-repair gene. In the normal mucosa of a carrier, every cell is heterozygous (**HET**). The FAP patients have an inherited *APC* mutation and normal mismatch repair (**WT**). The question the 2021 class asked is whether normal-looking colon from the two groups already differs in gene expression.

**Ready-made files.** If GEO is down, or you want to check your numbers, the processed outputs of this block and the DESeq2 block are on the site: the count matrix (45 normal-mucosa samples), the cleaned sample table and the DESeq2 results (247 genes at FDR 0.05). See the [README]({{ "/assets/data/geo/README.md" | relative_url }}) or download directly: [counts]({{ "/assets/data/geo/GSE153385_normal_mucosa_counts.csv.gz" | relative_url }}) · [samples]({{ "/assets/data/geo/GSE153385_normal_mucosa_samples.csv" | relative_url }}) · [DESeq2 results]({{ "/assets/data/geo/GSE153385_DESeq2_HET_vs_WT.csv" | relative_url }}).

<div class="bx-prompt" markdown="1">
Prompt
```text
Using GEOquery, download GSE153385 with getGEO(). Tell me the class and length of the result, then combine the phenotype data (pData) of all elements into one data frame with dplyr::bind_rows and show the columns that describe tissue, MMR status, batch and instrument.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using GEOquery, download GSE153385 with getGEO(). Tell me the class and
# length of the result, then combine the phenotype data (pData) of all elements into
# one data frame with dplyr::bind_rows and show the columns that describe tissue,
# MMR status, batch and instrument."
library(GEOquery)
library(dplyr)
library(stringr)

# Online in class. If GEO is unreachable, read the series matrices cached by data_s3.R.
el <- tryCatch(
  getGEO("GSE153385", destdir = "../data/s3", getGPL = FALSE),
  error = function(e) lapply(list.files("../data/s3", "series_matrix", full.names = TRUE),
                             function(f) getGEO(filename = f, getGPL = FALSE)))

class(el)          # a list, one element per sequencing platform
length(el)
sapply(el, class)  # GEOquery 2.80 still returns ExpressionSet objects
sapply(el, dim)    # 0 features: the counts are NOT in the series matrix

pdata_all <- bind_rows(lapply(el, pData))
table(pdata_all$organism_ch1, pdata_all$instrument_model)
```
</details>

**Name mismatch.** GEO sample titles look like `H_G110_FAP-Patient_1`, but the count-table columns are just `H_G110`. AI code usually assumes they match and silently drops samples, or fails later in DESeq2 with "rownames and colnames … must be identical". Fix the names with one `stringr` pattern and then check that nothing is missing.

<div class="bx-prompt" markdown="1">
Prompt
```text
The GEO titles look like 'H_G110_FAP-Patient_1' but the count-table columns look like 'H_G110'. Using stringr, make a column `sample` that matches the count table, keep human NORMAL mucosa only, and check that every sample is found in the counts.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "The GEO titles look like 'H_G110_FAP-Patient_1' but the count-table columns
# look like 'H_G110'. Using stringr, make a column `sample` that matches the count table,
# keep human NORMAL mucosa only, and check that every sample is found in the counts."
counts_file <- "../data/s3/GSE153385_LS.FAP.patient.raw.read.counts.txt.gz"
raw <- read.delim(counts_file)
dim(raw)
head(colnames(raw), 12)

pdata <- pdata_all |>
  filter(organism_ch1 == "Homo sapiens", `tissue:ch1` == "NORMAL") |>
  transmute(sample       = str_remove(title, "_(FAP|LS)-Patient_\\d+$"),
            title,
            mmr          = factor(`mmr status:ch1`, levels = c("WT", "HET")),
            batch_geo    = `batch:ch1`,
            instrument   = str_remove(instrument_model, "Illumina "),
            localization = `localization:ch1`)
rownames(pdata) <- pdata$sample   # DESeq2 needs rownames(colData) == colnames(counts)

setdiff(pdata$sample, colnames(raw))   # should be character(0)
table(pdata$mmr, pdata$instrument)

# Build one SummarizedExperiment: counts (genes x samples) + sample table (colData).
library(SummarizedExperiment)
counts <- as.matrix(raw[, pdata$sample])
rownames(counts) <- raw$Gene
se <- SummarizedExperiment(assays = list(counts = counts), colData = pdata)
se
# GEO's own ExpressionSet converts too, but it holds no counts here:
as(el[[1]], "SummarizedExperiment")
```
</details>

**PCA.** Principal component analysis compresses 15,000 genes into a few axes that capture most of the differences between samples. Run it before any test. If samples split by something technical (sequencing run, lab, date), that split will contaminate every gene. Here PC1 explains about 73% of the variance and separates 10 samples from the rest. All 10 have names starting with `ND`, all come from GEO batch `LS4` on a HiSeq 4000, and all are Lynch (HET). The 7 `EVL` samples were also run on a HiSeq 4000, but they sit with everyone else, so the instrument alone is not the problem: that one sequencing batch is. PC2 is biology rather than an artefact: it follows sex (43 of 45 samples match a Y-chromosome gene).

<div class="bx-prompt" markdown="1">
Prompt
```text
Using DESeq2::vst on the SummarizedExperiment `se`, run prcomp on the 500 most variable genes, report the % variance of PC1 and PC2, and plot PC1 vs PC2 with ggplot2 coloured by mmr and shaped by instrument. Then list the samples with PC1 > 0.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using DESeq2::vst on the SummarizedExperiment `se`, run prcomp on the 500 most
# variable genes, report the % variance of PC1 and PC2, and plot PC1 vs PC2 with ggplot2
# coloured by mmr and shaped by instrument. Then list the samples with PC1 > 0."
library(DESeq2)
library(ggplot2)
vsd <- vst(DESeqDataSet(se, design = ~ 1))
top500 <- head(order(apply(assay(vsd), 1, var), decreasing = TRUE), 500)
pca <- prcomp(t(assay(vsd)[top500, ]))
round(100 * summary(pca)$importance[2, 1:3], 1)

pc_df <- data.frame(pdata, PC1 = pca$x[, 1], PC2 = pca$x[, 2])
ggplot(pc_df, aes(PC1, PC2, colour = mmr, shape = instrument)) +
  geom_point(size = 3) +
  geom_text(data = subset(pc_df, PC1 > 0), aes(label = sample), vjust = -0.8, size = 3,
            show.legend = FALSE) +
  theme_minimal()

pc_df |> filter(PC1 > 0) |> select(sample, mmr, instrument, batch_geo)
table(pdata$batch_geo, pdata$instrument)
# And PC2? Compare with a Y-chromosome gene (RPS4Y1 is expressed only in males):
table(PC2_above_0 = pc_df$PC2 > 0, RPS4Y1_high = counts["RPS4Y1", ] > 1000)

# The 2021 route: FactoMineR + factoextra on log counts (same message).
library(FactoMineR)
library(factoextra)
pca2 <- PCA(t(log2(counts[top500, ] + 1)), graph = FALSE)
fviz_pca_ind(pca2, habillage = pdata$batch_geo, label = "none", addEllipses = FALSE)
```
</details>

<div class="bx-check" markdown="1">
**Check:** `setdiff(pdata$sample, colnames(raw))` must print `character(0)`, and `dim(se)` must be 21,722 genes × 45 samples (17 WT, 28 HET). Then open [GSE153385 on GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153385), click one ND sample (for example ND21) and confirm the instrument and batch fields match what R shows.
</div>

<div class="bx-block" id="b3-4a"><span class="t">45–55 min</span> <span class="pill hands">Hands-on</span>
<h2>Normalisation: why raw counts cannot be compared</h2></div>

A count is the number of reads that landed on a gene. It depends on how much the gene is expressed, but also on how deeply the sample was sequenced. In this study the smallest library has 9.3 million reads and the largest 37.6 million, a four-fold difference. If you compare raw counts, a gene can look "higher" in a sample only because that sample was sequenced more.

**Size factors.** DESeq2 estimates one number per sample, the *size factor*, and divides every count in that sample by it. It does not simply use total reads. It uses the **median of ratios**: for each gene it compares the sample with a reference built from all samples (the geometric mean across samples), then takes the median of those ratios. A few very highly expressed genes can inflate a sample's total read count, but they barely move the median. That is why size factors follow library size closely but not exactly.

**Gene length.** A gene that is ten times longer collects about ten times more reads at the same expression. This does not matter when you compare *the same gene* between patients, which is what differential expression does. It matters when you compare *different genes* in one sample. That is what TPM (transcripts per million) corrects: reads per kilobase of gene, rescaled so each sample sums to one million.

| You want to… | Use | Why |
|---|---|---|
| Test differential expression | **raw integer counts** → DESeq2 / edgeR | the model needs counts and applies size factors itself |
| Plot one gene across patients | `counts(dds, normalized = TRUE)` | corrected for depth, still on the count scale |
| PCA, clustering, heatmaps | `vst(dds)` or `rlog(dds)` | log-like scale with stable variance, so a few huge genes do not dominate |
| Compare genes within a sample | TPM | corrects for gene length and depth |

<div class="bx-prompt" markdown="1">
Prompt
```text
Using DESeq2, drop the ND samples from `se`, build a DESeqDataSet with design ~ mmr, and show the library size of each sample (total reads, in millions) as a barplot coloured by mmr. Then run estimateSizeFactors() and plot the size factors against library size divided by its median. Finally, for the gene SLC51A, show the raw and the normalised counts (counts(dds, normalized = TRUE)) side by side for the first 6 samples.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using DESeq2, drop the ND samples from `se`, build a DESeqDataSet with design
# ~ mmr, and show the library size of each sample (total reads, in millions) as a barplot
# coloured by mmr. Then run estimateSizeFactors() and plot the size factors against
# library size divided by its median. Finally, for the gene SLC51A, show the raw and the
# normalised counts (counts(dds, normalized = TRUE)) side by side for the first 6 samples."
library(DESeq2)
se_n  <- se[, !str_detect(se$sample, "^ND")]
dds_n <- DESeqDataSet(se_n, design = ~ mmr)

# 1. Library sizes differ: the same gene gets more reads in a deeper sample.
lib <- colSums(counts(dds_n))
round(range(lib) / 1e6, 1)                      # smallest and largest library, millions
round(max(lib) / min(lib), 1)                   # how many times deeper
barplot(sort(lib) / 1e6, col = ifelse(dds_n$mmr[order(lib)] == "HET", "#C2185B", "#0B6E69"),
        las = 2, cex.names = 0.6, ylab = "reads (millions)", main = "Library size per sample")

# 2. Size factors: DESeq2's median-of-ratios estimate of each sample's depth.
dds_n <- estimateSizeFactors(dds_n)
sf <- sizeFactors(dds_n)
plot(lib / median(lib), sf, xlab = "library size / median", ylab = "DESeq2 size factor",
     pch = 19, col = "#0B6E69"); abline(0, 1, lty = 2)
round(cor(lib / median(lib), sf), 3)

# 3. One gene, raw vs normalised: normalised = raw / size factor.
g <- "SLC51A"
cmp <- data.frame(sample = colnames(dds_n), mmr = dds_n$mmr, size_factor = round(sf, 2),
                  raw = counts(dds_n)[g, ],
                  normalised = round(counts(dds_n, normalized = TRUE)[g, ]))
head(cmp)
all.equal(cmp$normalised, round(cmp$raw / sf), check.attributes = FALSE)

# 4. Gene length matters only when comparing genes within a sample (toy example).
toy <- data.frame(gene = c("short", "long"), length_kb = c(1, 10), reads = c(500, 5000))
toy$rpk <- toy$reads / toy$length_kb            # reads per kilobase
toy$tpm <- formatC(toy$rpk / sum(toy$rpk) * 1e6, format = "d", big.mark = ",")  # each sample sums to one million
toy
```
</details>

<div class="bx-check" markdown="1">
**Check:** 35 samples (17 WT, 18 HET). Library sizes run from 9.3 to 37.6 million reads, and size factors from 0.40 to 1.65. Size factors and library size / median correlate at about 0.95, close but not identical. For SLC51A in H_G84 (size factor 1.31) the raw count 12 becomes 9 after normalisation: divide one by the other yourself. In the toy example the long gene has ten times more reads but the same TPM: same expression, longer gene.
</div>

<div class="bx-block" id="b3-4"><span class="t">55–75 min</span> <span class="pill hands">Hands-on</span>
<h2>Differential expression with DESeq2, cross-checked with edgeR</h2></div>

DESeq2 models each gene's raw counts with a negative binomial distribution. This is a count model that allows more spread between patients than pure sampling noise would give. It corrects for library size internally, tests each gene with a Wald test, and adjusts the p-values for multiple testing (Benjamini–Hochberg). The design formula says what to compare. The usual way to handle a batch is `~ batch + condition`, which only works if each batch contains both conditions.

**Trap 1: the batch column that is a copy of the condition.** GEO's `batch` field (FAP1–3, LS1–4) seems the obvious thing to put in the model. But every FAP batch is WT and every LS batch is HET, so the model cannot tell batch from condition, and DESeq2 stops with "the model matrix is not full rank". AI code often responds by dropping `mmr` from the design, which removes the question you were asking.

**Two honest options for the ND batch.** (1) Model it with `~ nd + mmr`. This is allowed because the ND samples are all HET and the other HET samples give a comparison, but the ND samples then add nothing to the HET-vs-WT estimate and widen the gene-level spread: only 13 genes are significant. (2) Exclude the ND samples, as in 2021, and fit `~ mmr` on 17 WT vs 18 HET: 247 genes at FDR 0.05. We use option 2 because the batch effect is huge (73% of variance) and the excluded samples carry no WT comparison. About half of the top 100 genes are shared between the two options. Report both in a paper.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using DESeq2, drop the ND samples from `se` (as in 2021), keep genes with a count >= 10 in at least as many samples as the smallest group, fit design ~ mmr with WT as reference, and give summary(results()) at alpha 0.05. Name the coefficient you used.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using DESeq2, fit design ~ batch_geo + mmr on `se` and explain any error."
# Expected: an error. batch_geo (FAP1-3 vs LS1-4) is a perfect copy of mmr.
table(se$batch_geo, se$mmr)
dds_bad <- DESeqDataSet(se, design = ~ batch_geo + mmr)

# Option 1: model the batch. nd = sequenced in the ND run (batch LS4).
se$nd <- factor(ifelse(str_detect(se$sample, "^ND"), "ND", "other"), levels = c("other", "ND"))
dds_model <- DESeqDataSet(se, design = ~ nd + mmr)
dds_model <- dds_model[rowSums(counts(dds_model) >= 10) >= min(table(dds_model$mmr)), ]
dds_model <- DESeq(dds_model, quiet = TRUE)
res_model <- results(dds_model, name = "mmr_HET_vs_WT", alpha = 0.05)
summary(res_model)

# PROMPT: "Using DESeq2, drop the ND samples from `se` (as in 2021), keep genes with a
# count >= 10 in at least as many samples as the smallest group, fit design ~ mmr with
# WT as reference, and give summary(results()) at alpha 0.05. Name the coefficient you used."
# Option 2 (our main analysis): exclude the ND batch, as in 2021.
se2 <- se[, se$nd == "other"]
table(se2$mmr, se2$instrument)
dds <- DESeqDataSet(se2, design = ~ mmr)
dds <- dds[rowSums(counts(dds) >= 10) >= min(table(dds$mmr)), ]
dds <- DESeq(dds, quiet = TRUE)
resultsNames(dds)
res <- results(dds, name = "mmr_HET_vs_WT", alpha = 0.05)
summary(res)
head(res[order(res$padj), ], 10)

# Do the two options agree? Overlap of the top 100 genes by adjusted p.
top_model   <- head(rownames(res_model)[order(res_model$padj)], 100)
top_exclude <- head(rownames(res)[order(res$padj)], 100)
length(intersect(top_model, top_exclude))
```
</details>

**Trap 2: alpha.** `results()` uses `alpha = 0.1` unless you say otherwise. `summary(results(dds))` therefore reports genes at FDR 10%: 1,043 here, against 247 at 5%. Always set `alpha` explicitly and say which one you used.

**Trap 3: TPM.** Many GEO studies upload TPM or FPKM, not counts, and students (and AI assistants) feed them to DESeq2. TPM and CPM rescale every sample to one million, so a gene with 3,000 reads becomes a number near 100. DESeq2 refuses non-integers. The usual AI "fix" is `round()`, which runs without a warning but tells the model each gene has far fewer reads than it really has. Here that loses a quarter of the significant genes (183 vs 247). In other datasets it can just as easily add false ones. If a GEO study has only TPM, use a method built for it (for example limma on log values), or find the raw counts.

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# The alpha default check: results() uses alpha = 0.1 unless you say otherwise.
res_default <- results(dds, name = "mmr_HET_vs_WT")
metadata(res_default)$alpha
sum(res_default$padj < 0.1, na.rm = TRUE)   # what summary(res_default) calls significant
sum(res$padj < 0.05, na.rm = TRUE)          # what we report

# The TPM trap: DESeq2 wants raw integer counts. TPM and CPM rescale every sample to
# one million, so a gene with 3,000 reads becomes about 100. Feeding them fails loudly...
cpm <- t(t(counts(dds)) / colSums(counts(dds))) * 1e6   # CPM = TPM without gene length
DESeqDataSetFromMatrix(cpm, colData(se2), design = ~ mmr)
# ...and the usual AI "fix" (round()) runs silently but gives a different answer:
dds_wrong <- DESeqDataSetFromMatrix(round(cpm), colData(se2), design = ~ mmr)
dds_wrong <- DESeq(dds_wrong, quiet = TRUE)
c(raw_counts = sum(res$padj < 0.05, na.rm = TRUE),
  rounded_cpm = sum(results(dds_wrong, alpha = 0.05)$padj < 0.05, na.rm = TRUE))
```
</details>

**Shrinkage and the volcano.** Genes with few reads or very variable counts produce unstable fold changes. `lfcShrink(type = "apeglm")` pulls those towards zero and leaves well-measured changes alone. Use the shrunken values for ranking and plotting. Here the top gene by p-value, *FOSB*, shrinks from a log2 fold change of 4.3 to about 0. Its counts show why: one WT patient has 25,295 reads against a WT median near 50. DESeq2 replaced that outlier when it computed the p-value, and apeglm's estimate behaves as if the outlier is still in. The group medians still differ (about 47 vs 374), so the change may be real, but its size depends on how you treat one patient. Report it with that caveat. *SLC51A* and *WWC1* keep their fold change after shrinkage, which is what a stable result looks like.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using DESeq2::lfcShrink with type = 'apeglm' on coef 'mmr_HET_vs_WT', shrink the log2 fold changes, then draw an EnhancedVolcano with x = log2FoldChange, y = padj, pCutoff 0.05, FCcutoff 1, title 'Lynch (HET) vs FAP (WT) normal mucosa'.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using DESeq2::lfcShrink with type = 'apeglm' on coef 'mmr_HET_vs_WT', shrink the
# log2 fold changes, then draw an EnhancedVolcano with x = log2FoldChange, y = padj,
# pCutoff 0.05, FCcutoff 1, title 'Lynch (HET) vs FAP (WT) normal mucosa'."
library(EnhancedVolcano)
res_shr <- lfcShrink(dds, coef = "mmr_HET_vs_WT", type = "apeglm", quiet = TRUE)
# Shrinkage pulls unstable, low-count fold changes towards 0:
cmp <- data.frame(gene = rownames(res), mle = res$log2FoldChange,
                  shrunk = res_shr$log2FoldChange, baseMean = res$baseMean)
head(cmp[order(-abs(cmp$mle)), ], 5)
# Why did FOSB, the top gene by p-value, shrink to about 0? Look at the counts:
plotCounts(dds, gene = "FOSB", intgroup = "mmr")
sort(counts(dds)["FOSB", dds$mmr == "WT"], decreasing = TRUE)[1:3]

EnhancedVolcano(res_shr, lab = rownames(res_shr), x = "log2FoldChange", y = "padj",
                pCutoff = 0.05, FCcutoff = 1,
                ylab = bquote(~-Log[10]~adjusted~italic(P)),
                title = "Lynch (HET) vs FAP (WT) normal mucosa",
                subtitle = "DESeq2, apeglm-shrunken log2 fold change", drawConnectors = TRUE)
```
</details>

<div class="bx-prompt" markdown="1">
Prompt
```text
Using pheatmap, plot the vst values of the 30 genes with the smallest padj in `res`, scaled by row, with a column annotation for mmr and instrument.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using pheatmap, plot the vst values of the 30 genes with the smallest padj in
# `res`, scaled by row, with a column annotation for mmr and instrument."
library(pheatmap)
vsd2 <- vst(dds)
top30 <- head(rownames(res)[order(res$padj)], 30)
ann <- as.data.frame(colData(dds)[, c("mmr", "instrument")])
pheatmap(assay(vsd2)[top30, ], scale = "row", annotation_col = ann,
         show_colnames = FALSE, fontsize_row = 7)
```
</details>

**edgeR as a second opinion.** edgeR uses the same negative binomial idea with different estimation steps. Its quasi-likelihood test is stricter: only 4 genes pass FDR 0.05, but 80 of its top 100 genes are also in DESeq2's top 100. Agreement on the *ranking* matters more than agreement on the cut-off. AI code often uses the older `calcNormFactors()` and `glmLRT()`. Both still run, but edgeR 4 renamed the first to `normLibSizes()` and recommends the QL test.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using edgeR (DGEList, filterByExpr, normLibSizes, glmQLFit, glmQLFTest) on the same counts and groups as `dds`, get the top 100 genes and count how many are also in DESeq2's top 100.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using edgeR (DGEList, filterByExpr, normLibSizes, glmQLFit, glmQLFTest) on the
# same counts and groups as `dds`, get the top 100 genes and count how many are also in
# DESeq2's top 100."
library(edgeR)
y <- DGEList(counts = counts(dds), group = dds$mmr)
y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
design <- model.matrix(~ dds$mmr)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
top_edger <- rownames(topTags(qlf, n = 100))
length(intersect(top_edger, top_exclude))
summary(decideTests(qlf))

# Before you tell a story: is anything else unbalanced between the groups?
table(dds$mmr, dds$localization, useNA = "ifany")
```
</details>

<div class="bx-check" markdown="1">
**Check by hand:** pick *SLC51A*. Run `plotCounts(dds, "SLC51A", intgroup = "mmr")` and compare the median normalised count in each group. Is HET higher, and is the ratio of medians close to the fold change, 2^1.7 ≈ 3.2? (You should get about 3.6: medians and model means differ a little.) Then do the same for *FOSB* and explain to your neighbour why its p-value is not enough.
</div>

<div class="bx-block" id="b3-5"><span class="t">75–85 min</span>
<h2>Break</h2></div>

<div class="bx-block" id="b3-6"><span class="t">85–90 min</span> <span class="pill film">Film</span>
<h2>E12 · Gene-set enrichment</h2></div>

{% include film.html id="E12" %}

<div class="bx-block" id="b3-7"><span class="t">90–110 min</span> <span class="pill hands">Hands-on</span>
<h2>Enrichment with g:Profiler, with and without a background</h2></div>

Over-representation analysis asks: among my 43 significant genes, are genes from pathway X more common than chance would predict? "Chance" depends on what you compare against, which is the **background**. The right background is every gene you *could* have called significant. Here that is the 15,471 genes DESeq2 tested in colon, not all 20,000 human genes. Without a custom background, any gene that is simply *expressed in colon* looks special, and broad tissue terms appear ("tissue development", "multicellular organismal process"). With the correct background, three specific terms remain. `gprofiler2` sends the list to the g:Profiler server, so it needs internet. The notebook falls back to the copy cached by `data_s3.R`.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using gprofiler2, run gost() on `sig_genes` (HGNC symbols, organism 'hsapiens') with custom_bg = all genes tested in DESeq2 (`all_tested`), sources GO:BP, KEGG and REAC; show the top 10 terms with adjusted p and a static gostplot (interactive = FALSE). Then rerun without custom_bg and list the terms that appear only without the background.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using gprofiler2, run gost() on `sig_genes` (HGNC symbols, organism 'hsapiens')
# with custom_bg = all genes tested in DESeq2 (`all_tested`), sources GO:BP, KEGG and
# REAC; show the top 10 terms with adjusted p and a static gostplot (interactive = FALSE)."
library(gprofiler2)
all_tested <- rownames(res)[!is.na(res$padj)]
sig_genes  <- rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)]
length(sig_genes); length(all_tested)

cache <- readRDS("../data/s3/gost_s3.rds")   # offline fallback made by data_s3.R
identical(sort(sig_genes), cache$query)   # TRUE = the cache matches this gene list
run_gost <- function(genes, bg = NULL) {
  gost(genes, organism = "hsapiens", custom_bg = bg,
       sources = c("GO:BP", "KEGG", "REAC"), evcodes = TRUE)
}
g_bg <- tryCatch(run_gost(sig_genes, all_tested), error = function(e) cache$with_bg)

top_terms <- function(g, n = 10) {
  g$result |> arrange(p_value) |>
    select(source, term_id, term_name, p_value, intersection_size, term_size) |> head(n)
}
top_terms(g_bg)
gostplot(g_bg, interactive = FALSE, capped = TRUE)

# Same list, no background: the whole genome becomes the comparison set.
g_nobg <- tryCatch(run_gost(sig_genes), error = function(e) cache$no_bg)
top_terms(g_nobg)
setdiff(top_terms(g_nobg, 20)$term_name, g_bg$result$term_name)   # terms that appear only without background
# Link to open the same query in the g:Profiler web tool (needs internet):
tryCatch(gost(sig_genes, organism = "hsapiens", custom_bg = all_tested, as_short_link = TRUE),
         error = function(e) "offline: paste sig_genes into https://biit.cs.ut.ee/gprofiler/gost")
```
</details>

<div class="bx-check" markdown="1">
**Check on the web:** open the [g:Profiler web tool](https://biit.cs.ut.ee/gprofiler/gost) (or the short link printed by the last line). Paste `sig_genes`, open *Advanced options*, choose *Statistical domain scope → Custom* and paste `all_tested`. Do the same three terms come back with the same adjusted p-values? Then clear the custom background and confirm the tissue-level terms appear.
</div>

<div class="bx-block" id="b3-8"><span class="t">110–115 min</span> <span class="pill film">Film</span>
<h2>E13 · DNA methylation</h2></div>

{% include film.html id="E13" %}

<div class="bx-block" id="b3-9"><span class="t">115–150 min</span> <span class="pill hands">Hands-on</span>
<h2>Methylation arrays with minfi: IDAT → β values → MGMT</h2></div>

A methylation array measures, at about 485,000 CpG sites (450K array; about 850,000 on EPIC), what fraction of DNA copies carry a methyl group. Bisulfite treatment turns unmethylated C into T and leaves methylated C alone, and the array reads that difference with two colours. The scanner writes two **IDAT** files per sample (green and red). **β** is the methylated fraction, between 0 and 1, and is easy to read. **M = log2(β / (1 − β))** is unbounded and behaves better in statistical tests. We use M for `dmpFinder` and β for plots.

Two clinical uses make this concrete. **MGMT** is a DNA-repair gene that removes the damage temozolomide causes. In glioblastoma, methylation of the *MGMT* promoter switches the gene off, and patients whose tumours carry this methylation tend to respond better to temozolomide, which is why neuropathology labs report it. The **CNS methylation classifier** compares a brain tumour's genome-wide array profile with reference profiles of known tumour types. It returns the closest class and a score, and is now used alongside histology to diagnose brain tumours. Both start from the same IDAT files we read below. The `minfiData` example has 3 normal and 3 cancer samples on the 450K array. It is not glioma, so use it to learn the steps, not to draw conclusions about MGMT.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using minfi, read the IDAT files shipped in minfiData (extdata folder, with its SampleSheet.csv) via read.metharray.sheet and read.metharray.exp; confirm there are 6 samples and show the Sample_Group / status column.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using minfi, read the IDAT files shipped in minfiData (extdata folder, with its
# SampleSheet.csv) via read.metharray.sheet and read.metharray.exp; confirm there are
# 6 samples and show the Sample_Group / status column."
library(minfi)
base <- system.file("extdata", package = "minfiData")
targets <- read.metharray.sheet(base)
targets[, c("Sample_Name", "Sample_Group", "status")]
RGset <- read.metharray.exp(targets = targets)
RGset          # 6 samples expected
annotation(RGset)
```
</details>

<div class="bx-prompt" markdown="1">
Prompt
```text
Using minfi and minfiData, normalise RGset with preprocessNoob, map to the genome and get beta and M values with getBeta / getM; check the beta range; draw densityPlot by status. Then run dmpFinder on the M values with phenotype = status (type 'categorical') and list the top 20 CpGs with their gene names from getAnnotation(); flag any in the MGMT promoter.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Normalise RGset with preprocessNoob, map to the genome and get beta and M
# values with getBeta / getM; check the beta range; draw densityPlot by status."
mset <- preprocessNoob(RGset)
gmset <- ratioConvert(mapToGenome(mset), what = "both")
beta <- getBeta(gmset)
M    <- getM(gmset)
dim(beta)
range(beta, na.rm = TRUE)              # must be within [0, 1]
summary(as.vector(M[, 1]))             # M = log2(beta / (1 - beta)), unbounded
par(mfrow = c(1, 2))
densityPlot(RGset, sampGroups = targets$status, main = "Raw", legend = FALSE)
densityPlot(beta, sampGroups = targets$status, main = "Noob beta")
par(mfrow = c(1, 1))

# PROMPT: "Using minfi::dmpFinder on the M values with phenotype = status
# (type 'categorical'), list the top 20 CpGs with their gene names from getAnnotation()."
dmp <- dmpFinder(M, pheno = targets$status, type = "categorical")
anno <- getAnnotation(gmset)
top20 <- head(dmp, 20)
data.frame(cpg = rownames(top20), gene = anno[rownames(top20), "UCSC_RefGene_Name"],
           qval = signif(top20$qval, 2),
           mean_beta_normal = round(rowMeans(beta[rownames(top20), targets$status == "normal"]), 2),
           mean_beta_cancer = round(rowMeans(beta[rownames(top20), targets$status == "cancer"]), 2))
```
</details>

**Finding MGMT probes.** Do not let the AI type probe IDs from memory: it will invent plausible `cg` numbers. Look them up in the annotation package. The `UCSC_RefGene_Name` column can hold several genes separated by `;`, so match whole names. Promoter probes are those labelled TSS1500, TSS200, 5′UTR or 1stExon. There are 24 on chromosome 10, none in the top 20.

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using the IlluminaHumanMethylation450kanno.ilmn12.hg19 annotation, find the
# probes whose UCSC_RefGene_Name contains MGMT and whose UCSC_RefGene_Group is TSS1500,
# TSS200, 5'UTR or 1stExon; plot their beta values by status. Flag any MGMT probe in the
# top 20 CpGs."
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
is_mgmt <- str_detect(anno$UCSC_RefGene_Name, "(^|;)MGMT(;|$)")
is_prom <- str_detect(anno$UCSC_RefGene_Group, "TSS1500|TSS200|5'UTR|1stExon")
mgmt_prom <- rownames(anno)[is_mgmt & is_prom]
length(mgmt_prom)
as.data.frame(anno[mgmt_prom, c("chr", "pos", "Relation_to_Island", "UCSC_RefGene_Group")])
intersect(mgmt_prom, rownames(top20))   # character(0) = no MGMT probe in the top 20

mgmt_long <- data.frame(cpg = rep(mgmt_prom, times = ncol(beta)),
                        status = rep(targets$status, each = length(mgmt_prom)),
                        beta = as.vector(beta[mgmt_prom, ]))
ggplot(mgmt_long, aes(cpg, beta, colour = status)) +
  geom_point(position = position_dodge(width = 0.5)) +
  ylim(0, 1) + theme_minimal() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(x = NULL, y = "beta", title = "MGMT promoter probes, minfiData")
```
</details>

<div class="bx-check" markdown="1">
**Check:** `range(beta)` must lie inside [0, 1]. For one MGMT probe, compute β by hand from `getMeth(mset)` and `getUnmeth(mset)`: β = Meth / (Meth + Unmeth). It must match `getBeta()` to 3 decimals. Paste one MGMT probe ID into the [UCSC Genome Browser](https://genome.ucsc.edu/) (hg19) and confirm it sits at the *MGMT* start on chr10.
</div>

Take-home: **methylKit** analyses bisulfite *sequencing* (whole-genome or reduced-representation) rather than arrays: read `methylKit` coverage files, filter by coverage, `unite()`, then `calculateDiffMeth()`. See chapter 8 of the course book.

<div class="bx-block" id="b3-10"><span class="t">150–172 min</span> <span class="pill hands">Hands-on</span>
<h2>Challenge: from a gene list to a biological story</h2></div>

Work in pairs. Split the DE genes into up and down, run enrichment on each with the correct background, and write **one paragraph (5–7 sentences)** that a colorectal surgeon could read: what differs between Lynch and FAP normal mucosa, which genes carry the signal, how strong the evidence is, and one technical explanation you cannot rule out. Then swap paragraphs with another pair and score theirs.

<div class="bx-prompt" markdown="1">
Prompt
```text
Split `res` into up-regulated (padj < 0.05, log2FC > 1) and down-regulated (padj < 0.05, log2FC < -1) genes in HET vs WT. Run gprofiler2::gost on each with custom_bg = all_tested. Show the top 5 terms per list with their intersecting genes.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Split `res` into up-regulated (padj < 0.05, log2FC > 1) and down-regulated
# (padj < 0.05, log2FC < -1) genes in HET vs WT. Run gprofiler2::gost on each with
# custom_bg = all_tested. Show the top 5 terms per list with their intersecting genes."
up_genes   <- rownames(res)[which(res$padj < 0.05 & res$log2FoldChange > 1)]
down_genes <- rownames(res)[which(res$padj < 0.05 & res$log2FoldChange < -1)]
c(up = length(up_genes), down = length(down_genes))
g_up   <- tryCatch(run_gost(up_genes, all_tested), error = function(e) cache$up)
g_down <- tryCatch(run_gost(down_genes, all_tested), error = function(e) cache$down)
g_up$result |> arrange(p_value) |> select(term_name, p_value, intersection) |> head(5)
if (is.null(g_down)) "No significant terms for the down-regulated genes" else
  g_down$result |> arrange(p_value) |> select(term_name, p_value, intersection) |> head(5)
sort(down_genes)
```
</details>

Hint: the up-regulated terms are carried by *FOS*, *FOSB*, *EGR1*, *NR4A1/2*: immediate-early genes that switch on within minutes of cell stress. Ask whether the two cohorts' biopsies were collected and handled the same way (the FAP and Lynch samples were sequenced in separate batches), and remember what shrinkage did to *FOSB*.

**Peer check rubric** (0–2 each, total /10):

| Criterion | 0 | 1 | 2 |
|---|---|---|---|
| Numbers | none | gene counts only | n per group, FDR cut-off, gene and term counts |
| Background | not mentioned | mentioned | states the background used and why |
| Genes named | none | genes listed | genes tied to the specific terms they drive |
| Caveats | none | generic ("needs validation") | specific: batch, handling stress, outlier-driven genes |
| Claim size | causal claim | association with hedging | association matched to the strength of evidence |

<div class="bx-block" id="b3-11"><span class="t">172–180 min</span>
<h2>Verification log</h2></div>

Add today's entries to your verification log (the same file as Sessions 1–2). For each AI-written chunk record: the prompt, what failed or was silently wrong, and how you found it. Minimum entries for today:

1. The sample-name mismatch and the `setdiff()` that caught it.
2. The batch decision: what PCA showed, which design you chose, and the not-full-rank error if you hit it.
3. The alpha you reported and the TPM/rounding trap.
4. The enrichment result with and without the background, and whether the web tool agreed.
5. One MGMT probe ID you verified in the annotation and in the genome browser.

## Take-home

- Run the full notebook with option 1 (`~ nd + mmr`) as the main analysis and compare the gene list and the enrichment with option 2. Which would you defend to a reviewer?
- Read the DESeq2 vignette section on `lfcShrink` and explain in two sentences why *FOSB* shrank and *SLC51A* did not.
- methylKit tutorial (bisulfite sequencing), book chapter 8.
- Bring a GEO accession from your own field for Session 4's capstone brief.

<div class="bx-block" id="b3-bonus"><span class="t">Bonus · take-home, about 30 min</span> <span class="pill hands">Hands-on</span>
<h2>Bonus: a GEO microarray with limma (colorectal cancer vs matched normal)</h2></div>

GSE153385 was RNA-seq: counts in a separate file, analysed with DESeq2. Most of GEO's older data, and many studies you will meet in papers, are **microarrays**. These measure light intensity from probes on a chip, not counts. The series matrix holds the values, usually already normalised and on a log2 scale, and the standard tool is **limma** (linear models with "borrowed" variance across genes).

[GSE32323](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32323) is small and clinical: tumour and adjacent normal colon from the same 17 patients, on the Affymetrix HG-U133 Plus 2.0 chip (platform GPL570), plus 5 colorectal cancer cell lines with and without the demethylating drug 5-aza-deoxycytidine. Three things differ from the RNA-seq workflow:

1. **Check the scale before you transform.** Values from 1 to 15 are already log2. AI code often adds `log2()` again; the result still runs, and the fold changes are wrong.
2. **Rows are probe sets, not genes.** GPL570 has 54,675 probe sets: 9,557 have no gene symbol and 2,214 map to more than one gene (`TRIM59///IFT80`). Some genes have several probe sets.
3. **The samples are paired.** Two samples from one patient are not independent. Put the patient in the design (`~ patient + tissue`), the microarray version of a paired t-test.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using GEOquery, download the microarray series GSE32323 (colorectal cancer and matched normal colon, Affymetrix HG-U133 Plus 2.0) without the platform file. Check whether the values are already on a log2 scale. Build a sample table with patient and tissue (normal/cancer) parsed from the titles, drop the cell lines, and with limma fit a paired design (~ patient + tissue). Give the number of probes up and down at FDR 0.05 and |log2FC| > 1, then the top 10 with gene symbols from the GPL570 annotation. Compare with an unpaired design (~ tissue).
```
</div>

<details markdown="1"><summary>Reference code (tested, about 20 seconds; downloads 18 MB the first time, or run <code>r/data_s3.R</code> beforehand)</summary>

```r
# PROMPT: "Using GEOquery, download the microarray series GSE32323 (colorectal cancer and
#          matched normal colon, Affymetrix HG-U133 Plus 2.0) without the platform file.
#          Check whether the values are already on a log2 scale. Build a sample table with
#          patient and tissue (normal/cancer) parsed from the titles, drop the cell lines,
#          and with limma fit a paired design (~ patient + tissue). Give the number of probes
#          up and down at FDR 0.05 and |log2FC| > 1, then the top 10 with gene symbols from
#          the GPL570 annotation. Compare with an unpaired design (~ tissue)."
library(GEOquery)
library(limma)
library(dplyr)
library(stringr)

gse <- getGEO("GSE32323", destdir = "../data/s3", getGPL = FALSE)[[1]]
dim(gse)                                 # this time the series matrix HAS values
ex <- exprs(gse)
round(quantile(ex, c(0, 0.5, 0.99, 1)), 1)   # max about 15: already log2 (RMA). Do not log again.

samples <- pData(gse) |>
  transmute(gsm = geo_accession, title,
            patient = str_extract(title, "(?<=patient )\\d+"),
            tissue  = factor(str_extract(title, "normal|cancer"), levels = c("normal", "cancer")))
tissue_samples <- filter(samples, !is.na(patient))   # 34 tissues; the 10 cell lines go
table(tissue_samples$tissue)
all(table(tissue_samples$patient) == 2)              # every patient: one normal, one cancer

x <- ex[, tissue_samples$gsm]
design_paired <- model.matrix(~ factor(patient) + tissue, data = tissue_samples)
fit <- eBayes(lmFit(x, design_paired))
summary(decideTests(fit, lfc = 1)[, "tissuecancer"])

# Probe -> gene: Affymetrix rows are probe sets, not genes.
gpl <- getGEO("GPL570", destdir = "../data/s3", AnnotGPL = TRUE)
ann <- Table(gpl)[, c("ID", "Gene symbol")]
names(ann) <- c("probe", "symbol")
c(probes = nrow(ann), no_symbol = sum(ann$symbol == ""),
  several_genes = sum(str_detect(ann$symbol, "///")))

top <- topTable(fit, coef = "tissuecancer", number = Inf)
top$symbol <- ann$symbol[match(rownames(top), ann$probe)]
head(top[, c("symbol", "logFC", "AveExpr", "adj.P.Val")], 10)

# Unpaired: same data, ignoring that the two samples come from the same person.
fit_unpaired <- eBayes(lmFit(x, model.matrix(~ tissue, data = tissue_samples)))
c(paired   = sum(topTable(fit, coef = "tissuecancer", number = Inf)$adj.P.Val < 0.05),
  unpaired = sum(topTable(fit_unpaired, coef = "tissuecancer", number = Inf)$adj.P.Val < 0.05))
c(paired = fit$df.residual[1], unpaired = fit_unpaired$df.residual[1])
```

</details>

What to see: 1,755 probe sets up and 1,678 down in cancer (FDR 0.05, |log2FC| > 1). The top genes are classic colorectal cancer genes: *CLDN1* and *MYC* up, *GCNT2* and *MMP28* down. Here pairing changes little (17,891 vs 18,181 probes at FDR 0.05) because tumour and normal colon differ hugely and the paired model has half the residual degrees of freedom (16 vs 32). With subtler effects, such as before and after treatment, pairing is often what makes a result appear. Use the design that matches how the samples were collected, not the one that gives more genes.

<div class="bx-prompt" markdown="1">
Prompt
```text
Plot CDH3 (probe 203256_at) for the 17 patients as normal -> cancer lines, one line per patient. Then, from the cell lines in GSE32323, show the MLH1 probe (202520_s_at) for each line, control and after 5-aza-deoxycytidine.
```
</div>

<details markdown="1"><summary>Reference code (tested; uses the objects from the previous chunk)</summary>

```r
# PROMPT: "Plot CDH3 (probe 203256_at) for the 17 patients as normal -> cancer lines, one
#          line per patient. Then, from the cell lines in GSE32323, show the MLH1 probe
#          (202520_s_at) for each line, control and after 5-aza-deoxycytidine."
library(ggplot2)
cdh3 <- data.frame(tissue_samples, value = x["203256_at", tissue_samples$gsm])
ggplot(cdh3, aes(tissue, value, group = patient)) +
  geom_line(colour = "grey60") + geom_point(aes(colour = tissue), size = 2.5) +
  labs(y = "CDH3 expression (log2)", x = NULL, title = "CDH3: each line is one patient") +
  theme_minimal() + theme(legend.position = "none")

cells <- filter(samples, is.na(patient)) |>
  mutate(line = word(title, 1), treatment = ifelse(str_detect(title, "5aza"), "5-aza", "control"),
         MLH1 = round(ex["202520_s_at", gsm], 1))
tidyr::pivot_wider(cells, id_cols = line, names_from = treatment, values_from = MLH1)
```

</details>

What to see: *CDH3* rises in every one of the 17 patients, which is the point of a paired plot. In the cell lines, *MLH1* is high in four and nearly silent in **RKO** (2.4 on the log2 scale against 7–9 for the others). RKO's *MLH1* promoter is methylated, the same mechanism as in sporadic MSI colorectal cancer (film E2 and the methylation block). The demethylating drug lifts it to 3.7, about 2.5-fold. *HCT116* is also mismatch-repair deficient, but through an *MLH1* mutation, so its mRNA is present. Expression alone cannot tell you a gene works.

**Take it further:** run `topTable()` on the unpaired fit and plot the two sets of t-statistics against each other; check whether the two *CA1* probe sets (205949_at, 205950_s_at) agree; repeat the paired analysis with only the first 5 patients and see how much pairing matters when n is small.

