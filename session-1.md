---
layout: page
title: "Session 1 — From patient data to sequences"
permalink: /session-1/
---

Today you start from a table of patients and end with protein sequences. By the end you will be able to clean and summarise a clinical cohort in R, draw and test survival curves, convert gene identifiers with Ensembl, and read, translate and align DNA and protein sequences with Bioconductor. Every exercise follows the same loop: write the prompt, predict the output, run the code, then check it against something you can verify yourself.

| Min | Block | Type |
|---|---|---|
| 0–10 | Welcome; setup check; how the course works (prompt → predict → run → verify) | talk |
| 10–15 | **E1 Central dogma → genome → why sequence** | film |
| 15–25 | What is bioinformatics in cancer care: omics layers, where KHCC uses them | talk |
| 25–55 | R basics + tidyverse on the Hodgkin cohort; own function (BSA); apply; merge; ggplot2; R Markdown | hands-on |
| 55–80 | Statistics & survival: Fisher/χ², t/Wilcoxon, correlation, regression, Table 1, KM + log-rank, Cox, `cox.zph` | hands-on |
| 80–90 | Break | |
| 90–95 | **E2 Biological databases** | film |
| 95–115 | biomaRt: Ensembl ID ↔ symbol (MMR genes); genes on chr20 challenge; ENCODE/GENCODE and GO | hands-on |
| 115–120 | **E3 Sequence alignment & BLAST** | film |
| 120–145 | Biostrings: SARS-CoV-2 genome and TP53; frequencies, GC, palindromes, translate; `pwalign`; k-mers with stringr; MSA + tree | hands-on |
| 145–155 | **BLAST**: identify a mystery sequence (a BCR::ABL1 fusion junction) with NCBI BLAST from R; E-value and bit score | hands-on |
| 155–165 | **Motifs**: the TP53 binding site as a position weight matrix and logo; scan p53 target promoters with `matchPWM` | hands-on |
| 165–175 | Genomic data ethics in 10 minutes | talk |
| 175–180 | Verification log | |
| Bonus | **Assemble a genome from reads**: simulate reads from phiX174, build a de Bruijn graph, measure N50, check against the truth (take-home, ~30 min) | hands-on |
| Bonus 2 | **Discover a motif nobody told you about**: hide TP53 sites in random DNA and find them with a Gibbs sampler (take-home, ~30 min) | hands-on |

**Files for today:** the notebook [r/session-1.Rmd]({{ "/r/session-1.Rmd" | relative_url }}) and the data script [r/data_s1.R]({{ "/r/data_s1.R" | relative_url }}). Open the course folder as an RStudio project, run `source("r/data_s1.R")` once (about 1 MB into `data/s1/`), then work through the notebook. The cohort is `assets/data/hodgkin_synthetic.csv`: 300 **synthetic** paediatric Hodgkin lymphoma patients with the same columns as the 2021 KHCC teaching file. No row belongs to a real patient.

**Slides for today:** [Biological databases: a guided tour]({{ "/assets/slides/E2_biological_databases.pptx" | relative_url }}) (PowerPoint, 15 slides · [PDF]({{ "/assets/slides/E2_biological_databases.pdf" | relative_url }})). One gene, *MLH1*, followed through 12 public databases, with the parts of each page that matter boxed and explained. We use it with film E2 at 90 min; skim it before class.

<div class="bx-block" id="b1-1"><span class="t">00–10 min</span> <span class="pill talk">Talk</span>
<h2>Welcome and setup check</h2></div>

Each hands-on block gives you one to three prompts. Type the prompt into your AI assistant, read the code it returns, and write down what you expect it to print before you run it. Then run the reference code and compare. The last step is the important one: every block has a check that does not depend on the AI, such as a hand calculation, a web tool, or `str()`. The AI writes fluent code that runs and is wrong often enough that you must check every time.

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# pacman loads packages and installs any CRAN package that is missing
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(tidyverse, lubridate, gtsummary, gt, survival, survminer, finalfit, ggsci)
theme_set(theme_classic())

R.version.string                        # expect R 4.4 or newer
as.character(packageVersion("Biostrings")) # Bioconductor is installed if this prints a version
file.exists("../assets/data/hodgkin_synthetic.csv")  # TRUE = you are in the course folder
file.exists("../data/s1/sarscov2_NC_045512.2.fasta")  # TRUE = r/data_s1.R has run
```
</details>

<div class="bx-check" markdown="1">
All four lines of the setup check print a version or `TRUE`. If the last one is `FALSE`, run `source("r/data_s1.R")` from the course folder.
</div>

<div class="bx-block" id="b1-2"><span class="t">10–15 min</span> <span class="pill film">Film</span>
<h2>E1 · From DNA to data</h2></div>

{% include film.html id="E1" %}

<div class="bx-block" id="b1-3"><span class="t">15–25 min</span> <span class="pill talk">Talk</span>
<h2>What is bioinformatics in cancer care?</h2></div>

Bioinformatics turns molecular measurements into decisions. Each "omics" layer measures one step of the central dogma: the genome (DNA variants), the epigenome (methylation), the transcriptome (RNA expression) and the proteome (proteins). At KHCC these layers already reach the clinic as NGS gene panels for solid tumours and leukaemia, flow cytometry immunophenotyping, FISH for translocations such as BCR::ABL1, and MGMT promoter methylation in glioblastoma. A colorectal cancer patient with loss of MLH1 on immunohistochemistry is a good example: the next questions (Lynch syndrome or sporadic MLH1 methylation? which germline test?) are answered by the same databases and tools you will use today. This course does not make you a bioinformatician. It teaches you to read the outputs, ask the right questions and check code that an AI writes for you.

<div class="bx-block" id="b1-4"><span class="t">25–55 min</span> <span class="pill hands">Hands-on</span>
<h2>R basics and tidyverse on the Hodgkin cohort</h2></div>

R stores data in objects: a single value, a vector of values, or a data frame where each column is a vector. Square brackets pick rows and columns (`ds[rows, columns]`); `dplyr` does the same with verbs (`filter`, `select`, `mutate`, `group_by`, `summarise`) chained by the pipe `|>`. Text columns such as Gender should become factors, so R knows the categories and their order. A function packages a formula you use repeatedly; body surface area (BSA) is the classic oncology example because it drives chemotherapy doses. Our CSV has weight but no height, so we also write a weight-only paediatric formula. Merging tables is where silent errors happen: a join can drop patients or add empty rows, so always compare row counts before and after.

<div class="bx-prompt" markdown="1">
Prompt
```text
Read ../assets/data/hodgkin_synthetic.csv into a data frame called ds and show its dimensions, column types and first rows. Then, using dplyr, keep patients younger than 10 years and count them.
```
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
Write an R function bsa_mosteller(weight_kg, height_cm) that returns body surface area in m2 with the Mosteller formula, and a second function bsa_weight(weight_kg) using the weight-only Costeff formula (4W + 7) / (W + 90). Apply the second one to ds$weight and summarise it. Then, using dplyr on ds, add age_group (<10 vs >=10 years) and for each RiskGroup report n, median age, mean BSA and the percentage with Event = 1.
```
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
With ggplot2, plot weight against age (patage) from ds, coloured by Gender, with a straight-line fit per gender, Lancet colours (ggsci) and axis labels with units. Then a stacked proportion bar chart of Regimen within RiskGroup.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
2 + 3; 2 ^ 3; sqrt(16); log(100, base = 10)
round(2.364, 1)

a <- 2              # "<-" assigns a value to a name
b <- 3
a == b              # == asks a question; = (or <-) assigns
a != b

x <- c(2, 23, 12)   # c() combines values into a vector
x * 2               # R works on the whole vector at once
x[2]                # square brackets pick elements (R counts from 1)
seq(12, 60, by = 12)

# ifelse(condition, value if TRUE, value if FALSE) works element by element
ifelse(x > 10, "high", "low")

# PROMPT: "Read ../assets/data/hodgkin_synthetic.csv into a data frame called ds and show its
#          dimensions, column types and first rows. Then, using dplyr, keep patients
#          younger than 10 years and count them."
ds <- read.csv("../assets/data/hodgkin_synthetic.csv")
dim(ds)
str(ds)
head(ds, 3)

ds[1:5, c("patage", "Gender", "weight")]     # rows 1-5, three columns
ds[ds$BMT == 1, c("patage", "Gender", "Regimen")] |> head()

# Challenge: patients younger than 10 years at diagnosis
ds2 <- dplyr::filter(ds, patage < 10)
nrow(ds2)

ds$Gender <- factor(ds$Gender, levels = c("M", "F"), labels = c("Male", "Female"))
table(ds$Gender, useNA = "ifany")
round(prop.table(table(ds$Gender)) * 100, 1)
addmargins(table(ds$Gender, ds$RiskGroup))

# PROMPT: "Write an R function bsa_mosteller(weight_kg, height_cm) that returns body
#          surface area in m2 with the Mosteller formula, and a second function
#          bsa_weight(weight_kg) using the weight-only Costeff formula (4W + 7) / (W + 90).
#          Apply the second one to ds$weight and summarise it. Then, using dplyr on ds,
#          add age_group (<10 vs >=10 years) and for each RiskGroup report n, median age,
#          mean BSA and the percentage with Event = 1."
bsa_mosteller <- function(weight_kg, height_cm) {
  sqrt(weight_kg * height_cm / 3600)
}
bsa_weight <- function(weight_kg) (4 * weight_kg + 7) / (weight_kg + 90)

bsa_mosteller(40, 120)                         # one child: hand check sqrt(4800/3600) = 1.155
bsa_mosteller(c(14, 16, 18), c(76, 82, 88))    # functions work on vectors too
ds$bsa <- round(bsa_weight(ds$weight), 2)      # our CSV has weight but no height
summary(ds$bsa)

m <- matrix(1:9, ncol = 3)
apply(m, 1, sum)       # 1 = by row
apply(m, 2, sum)       # 2 = by column
sapply(ds, class)      # a data frame is a list of columns, so sapply loops over columns
tapply(ds$patage, ds$Gender, median)

ds <- ds |>
  dplyr::mutate(age_group = ifelse(patage < 10, "<10 y", ">=10 y"))

ds |>
  dplyr::group_by(RiskGroup) |>
  dplyr::summarise(n = dplyr::n(),
                   median_age = median(patage),
                   mean_bsa = round(mean(bsa), 2),
                   pct_event = round(100 * mean(Event), 1))

# A lookup table of (made-up) cure rates by risk group. VHR has no patients in ds.
cure <- data.frame(RiskGroup = c("LR", "IR", "HR", "VHR"), cure = c(0.9, 0.8, 0.7, 0.5))

nrow(ds)
nrow(dplyr::left_join(ds, cure, by = "RiskGroup"))    # keeps every patient
nrow(dplyr::inner_join(ds, cure, by = "RiskGroup"))   # only matched rows
nrow(dplyr::right_join(ds, cure, by = "RiskGroup"))   # adds one empty VHR row
nrow(merge(ds, cure, by = "RiskGroup"))               # base R merge() = inner join

# PROMPT: "With ggplot2, plot weight against age (patage) from ds, coloured by Gender, with
#          a straight-line fit per gender, Lancet colours (ggsci) and axis labels with units.
#          Then a stacked proportion bar chart of Regimen within RiskGroup."
ggplot(ds, aes(x = patage, y = weight, colour = Gender)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  ggsci::scale_color_lancet() +
  labs(x = "Age at diagnosis (years)", y = "Weight (kg)", colour = NULL)

ggplot(ds, aes(x = RiskGroup, fill = Regimen)) +
  geom_bar(position = "fill") +
  ggsci::scale_fill_lancet() +
  labs(x = "Risk group", y = "Proportion of patients")
```
</details>

<div class="bx-check" markdown="1">
By hand: Mosteller BSA for 40 kg and 120 cm is √(4800/3600) = **1.155 m²**; Costeff for 20 kg is 87/110 = **0.79 m²**. Does R agree? For the merge, write down the four row counts before running: 300 (left), 300 (inner), **301** (right, one empty VHR row), 300 (`merge`). If an AI's join ever changes your patient count without you asking, stop and find out why.
</div>

**R Markdown and Quarto in one minute.** The notebook you are using is R Markdown (`.Rmd`): plain text with markdown headings, code chunks between ```` ```{r} ```` fences, and inline code such as `` `r nrow(ds)` `` that is computed when you knit. Knitting (Ctrl/Cmd + Shift + K) runs every chunk from a clean session and writes an HTML report, so the report always matches the code. Quarto (`.qmd`) is the newer version of the same idea; chunk options move inside the chunk as `#| echo: false`. If your notebook knits from top to bottom, someone else can reproduce your result.

<div class="bx-block" id="b1-5"><span class="t">55–80 min</span> <span class="pill hands">Hands-on</span>
<h2>Statistics and survival (Kaplan-Meier reteach)</h2></div>

Pick the test from the data type. Two categorical variables: Fisher's exact test for small 2×2 tables, χ² for larger tables. A number in two groups: the t-test if roughly normal, the Wilcoxon rank-sum test if not. Two numbers: correlation tells you how tightly they move together, linear regression tells you by how much (the slope). Survival data are different because many patients have not had the event yet; they are **censored** at their last follow-up. Kaplan-Meier estimates the probability of staying event-free over time using everyone at risk at each moment, the log-rank test compares curves, and the Cox model gives a hazard ratio adjusted for other variables. In this cohort, `Event` marks relapse, progression or death (event-free survival, EFS, timed from `DateOfDiagosis` to `dateOfEvent`) and `Died` marks death (overall survival, OS, timed to `dateOfDeath`). The Cox model assumes the hazard ratio is constant over time; `cox.zph()` tests that.

First, the data cleaning moment. `Stage` contains `"IV"`, `"IV "` and `"IV  "` (trailing spaces) plus `"IIIS"` and `"IVS"` (Ann Arbor S = spleen involved). R treats each spelling as a different stage. Look at the mess before you fix it:

<details markdown="1"><summary>Reference code (tested)</summary>

```r
table(ds$Stage)                       # "IV", "IV " and "IV  " look the same but are 3 levels
unique(sprintf("[%s]", ds$Stage))     # brackets make trailing spaces visible

# Trim spaces, then drop the "S" suffix (Ann Arbor S = spleen involved): IIIS -> III, IVS -> IV
ds <- ds |>
  dplyr::mutate(stage = trimws(Stage),
                stage = sub("S$", "", stage),
                stage = factor(stage, levels = c("I", "II", "III", "IV")))
table(Before = trimws(ds$Stage), After = ds$stage)

# Event = relapse, progression or death (event-free survival, EFS); Died = death (overall survival, OS)
ds <- ds |>
  dplyr::mutate(dx_date    = lubridate::mdy(DateOfDiagosis),
                event_date = lubridate::mdy(dateOfEvent),
                death_date = lubridate::mdy(dateOfDeath),
                efs_months = as.numeric(event_date - dx_date) / 30.44,
                os_months  = as.numeric(death_date - dx_date) / 30.44,
                Bsymptoms  = factor(Bsymptoms, levels = 0:1, labels = c("No", "Yes")),
                RiskGroup  = factor(RiskGroup, levels = c("LR", "IR", "HR")))
summary(ds[, c("efs_months", "os_months")])
table(EFS_event = ds$Event, OS_event = ds$Died)
```
</details>

<div class="bx-check" markdown="1">
The raw table shows **8** stage labels; after cleaning there are 4 and the cross-table still adds up to 300. Stage IV should be 31 + 21 + 6 + 4 = **62**.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
In R, ds has Gender (factor), Event (0/1), stage (factor I-IV), patage and weight. Test Gender vs Event with Fisher's exact test and stage vs Event with a chi-squared test; compare patage between Event groups with a t-test and a Wilcoxon test with a boxplot; test the correlation of patage and weight and fit lm(weight ~ patage).
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "In R, ds has Gender (factor), Event (0/1), stage (factor I-IV), patage and
#          weight. Test Gender vs Event with Fisher's exact test and stage vs Event with a
#          chi-squared test; compare patage between Event groups with a t-test and a Wilcoxon
#          test with a boxplot; test the correlation of patage and weight and fit
#          lm(weight ~ patage)."
table(ds$Gender, ds$Event)
fisher.test(ds$Gender, ds$Event)        # 2 x 2 table: exact test
chisq.test(table(ds$stage, ds$Event))   # 4 x 2 table: chi-squared test

ggplot(ds, aes(x = factor(Event), y = patage)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, alpha = 0.4) +
  labs(x = "Event (0 = no, 1 = yes)", y = "Age (years)")
t.test(patage ~ Event, data = ds)        # assumes roughly normal data
wilcox.test(patage ~ Event, data = ds)   # rank-based, no normality assumption

cor.test(ds$patage, ds$weight)                 # Pearson r
fit_lm <- lm(weight ~ patage, data = ds)
summary(fit_lm)$coefficients                   # slope = kg gained per year of age
```
</details>

<div class="bx-check" markdown="1">
From the 2×2 table (Male 115/36, Female 117/32) compute the odds ratio by hand: (115 × 32)/(36 × 117) = **0.87**. Fisher reports 0.874. The regression slope (~2.2 kg per year of age) should look right on the scatter plot from block 4.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
Using gtsummary, make Table 1 of ds by RiskGroup with patage, Gender, stage, Histology, Bsymptoms and Regimen; add p-values and bold labels.
```
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
ds has efs_months, Event (0/1) and stage (I-IV factor). With survival and survminer, plot Kaplan-Meier event-free survival by stage with a risk table, log-rank p and Lancet colours, x-axis in months with breaks every 12. Under the plot, print EFS ± SE at 12, 36 and 60 months per stage. Then with finalfit, fit univariable and multivariable Cox models for Surv(efs_months, Event) with stage, patage, Gender, Bsymptoms and Regimen, show the table with gt::gt(), and test proportional hazards with cox.zph().
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Using gtsummary, make Table 1 of ds by RiskGroup with patage, Gender, stage,
#          Histology, Bsymptoms and Regimen; add p-values and bold labels."
ds |>
  dplyr::select(RiskGroup, patage, Gender, stage, Histology, Bsymptoms, Regimen) |>
  gtsummary::tbl_summary(by = RiskGroup,
                         label = list(patage ~ "Age (years)", stage ~ "Stage",
                                      Bsymptoms ~ "B symptoms")) |>
  gtsummary::add_p() |>
  gtsummary::bold_labels()

# PROMPT: "ds has efs_months, Event (0/1) and stage (I-IV factor). With survival and
#          survminer, plot Kaplan-Meier event-free survival by stage with a risk table,
#          log-rank p and Lancet colours, x-axis in months with breaks every 12. Under the
#          plot, print EFS ± SE at 12, 36 and 60 months per stage. Then with finalfit, fit
#          univariable and multivariable Cox models for Surv(efs_months, Event) with stage,
#          patage, Gender, Bsymptoms and Regimen, show the table with gt::gt(), and test
#          proportional hazards with cox.zph()."
fit_km <- survfit(Surv(efs_months, Event) ~ stage, data = ds)
survminer::ggsurvplot(fit_km, data = ds, pval = TRUE, risk.table = TRUE,
                      palette = "lancet", break.time.by = 12, xlim = c(0, 120),
                      xlab = "Months from diagnosis", ylab = "Event-free survival",
                      legend.title = "Stage", legend.labs = levels(ds$stage),
                      ggtheme = theme_classic(), risk.table.height = 0.28)

# EFS estimate +/- standard error at 1, 3 and 5 years
s <- summary(fit_km, times = c(12, 36, 60))
data.frame(stage = s$strata, months = s$time, n_at_risk = s$n.risk,
           EFS = round(s$surv, 3), SE = round(s$std.err, 3))
survdiff(Surv(efs_months, Event) ~ stage, data = ds)   # log-rank test

# Overall survival for the whole cohort
fit_os <- survfit(Surv(os_months, Died) ~ 1, data = ds)
summary(fit_os, times = c(12, 36, 60))[c("time", "n.risk", "surv", "std.err")] |> as.data.frame()

explanatory <- c("stage", "patage", "Gender", "Bsymptoms", "Regimen")
cox_tab <- ds |> finalfit::finalfit("Surv(efs_months, Event)", explanatory)
gt::gt(cox_tab)

fit_cox <- coxph(Surv(efs_months, Event) ~ stage + patage + Gender + Bsymptoms + Regimen, data = ds)
cox.zph(fit_cox)    # p < 0.05 for a variable = its hazard ratio changes over time
```
</details>

<div class="bx-check" markdown="1">
Read 5-year EFS for stage IV from the printed table (0.565 ± 0.068) and find the same point on the curve at 60 months. The risk table at 0 months must equal the stage counts (28, 139, 71, 62). In the Cox table, stage I has only **one** event, so every hazard ratio against it has a very wide confidence interval: count events per level with `table(ds$stage, ds$Event)` before you trust an HR. `cox.zph` global p should be above 0.05.
</div>

**The trap: an AI that never saw your data.** The course outline's first prompt was written the way most people write it:

<div class="bx-prompt" markdown="1">
Prompt
```text
Data frame hl has os_months, os_event (0/1), stage (I–IV). With survival + survminer, plot KM curves by stage with risk table and log-rank p; then fit a Cox model with stage and age and test proportional hazards.
```
</div>

The AI will return clean, confident code for `hl$os_months`, `hl$os_event` and `stage`. None of these exists in your file: R stops with `object 'hl' not found`. The quieter failure is worse. If you rename the data but use the raw `Stage` column, the code runs and draws **eight** curves, three of them for stage IV:

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT (as usually written): "Data frame hl has os_months, os_event (0/1), stage (I–IV).
#   With survival + survminer, plot KM curves by stage with risk table and log-rank p; then
#   fit a Cox model with stage and age and test proportional hazards."
# The AI's code uses hl, os_months, os_event: none exists here ("object 'hl' not found").
# With the raw Stage column you get 8 curves instead of 4:
names(survfit(Surv(efs_months, Event) ~ Stage, data = ds)$strata)
```
</details>

<div class="bx-check" markdown="1">
Before you run any AI survival code, run `str(ds)` and `table(ds$stage)`. Do the real column names match the prompt? Does the number of curves in the legend match the number of stages?
</div>

<div class="bx-block" id="b1-6"><span class="t">90–95 min</span> <span class="pill film">Film</span>
<h2>E2 · Biological databases</h2></div>

{% include film.html id="E2" %}

**Slides: a guided tour of 12 databases.** One gene, *MLH1* (Lynch syndrome), followed through NCBI Gene, RefSeq, dbSNP, ClinVar, OMIM, GEO, SRA, Ensembl, the UCSC Genome Browser, UniProt, PDB and AlphaFold DB. Each slide shows the live page with the parts that matter boxed and numbered, explains them, and links to the page. Download: [PowerPoint (15 slides)]({{ "/assets/slides/E2_biological_databases.pptx" | relative_url }}) · [PDF]({{ "/assets/slides/E2_biological_databases.pdf" | relative_url }}). Screenshots taken on 21 December 2026; the live pages may have changed since.

<div class="bx-block" id="b1-7"><span class="t">95–115 min</span> <span class="pill hands">Hands-on</span>
<h2>biomaRt: from Ensembl IDs to gene symbols</h2></div>

Genes have several names. A gene symbol such as MLH1 is readable but can change; an Ensembl stable ID (`ENSG00000076242`) does not. Sequencing pipelines report Ensembl IDs, clinicians speak in symbols, so converting between them is an everyday task. `biomaRt` queries Ensembl BioMart: **filters** are what you search by (here `ensembl_gene_id` or `chromosome_name`) and **attributes** are the columns you want back. The four IDs below are mismatch-repair (MMR) genes; loss of MMR causes microsatellite instability, which matters for Lynch syndrome screening and for immunotherapy eligibility in colorectal and endometrial cancer. Two related ideas: **GENCODE** is the gene annotation Ensembl uses for human, built during the **ENCODE** project that mapped functional elements of the genome; the **Gene Ontology** (GO) gives each gene controlled terms for its function (for MLH1: "mismatch repair"), which you will use for enrichment in Session 3. Ensembl can be slow during class, so the code falls back to answers cached by `r/data_s1.R`.

<div class="bx-prompt" markdown="1">
Prompt
```text
With biomaRt, connect to the Ensembl human genes mart and convert these Ensembl gene IDs to HGNC symbol, Entrez ID, description, chromosome, band, start, end and transcript count: ENSG00000122512, ENSG00000076242, ENSG00000119684, ENSG00000064933. If Ensembl is unreachable, read ../data/s1/biomart_mmr.rds instead.
```
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
Challenge: with biomaRt, list all genes on human chromosome 20 with gene_biotype, start and end. Report the number of genes, the number of protein-coding genes, and the mean and median gene length in bp.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "With biomaRt, connect to the Ensembl human genes mart and convert these
#          Ensembl gene IDs to HGNC symbol, Entrez ID, chromosome, band, start, end,
#          description, transcript count: ENSG00000122512, ENSG00000076242, ENSG00000119684,
#          ENSG00000064933. If Ensembl is unreachable, read ../data/s1/biomart_mmr.rds instead."
library(biomaRt)
# Ensembl can be slow; if it fails we read the answer cached by r/data_s1.R
ensembl <- tryCatch(useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl"),
                    error = function(e) NULL)
live <- !is.null(ensembl)
live
if (live) listEnsembl()[1, ]   # record the Ensembl release you queried

mmr_ids <- c("ENSG00000122512", "ENSG00000076242", "ENSG00000119684", "ENSG00000064933")
mmr <- if (live) {
  getBM(filters = "ensembl_gene_id",
        attributes = c("ensembl_gene_id", "entrezgene_id", "hgnc_symbol", "description",
                       "chromosome_name", "band", "start_position", "end_position",
                       "transcript_count"),
        values = mmr_ids, mart = ensembl)
} else readRDS("../data/s1/biomart_mmr.rds")
mmr[, c("ensembl_gene_id", "hgnc_symbol", "chromosome_name", "band", "transcript_count")]

# Which attribute names exist? Search instead of guessing.
if (live) head(searchAttributes(ensembl, pattern = "hgnc"), 4)

# PROMPT (challenge): "With biomaRt, list all genes on human chromosome 20 with gene_biotype,
#          start and end. Report the number of genes, the number of protein-coding genes,
#          and the mean and median gene length in bp."
chr20 <- if (live) {
  getBM(filters = "chromosome_name",
        attributes = c("ensembl_gene_id", "hgnc_symbol", "gene_biotype",
                       "start_position", "end_position"),
        values = "20", mart = ensembl)
} else readRDS("../data/s1/biomart_chr20.rds")
chr20$length <- chr20$end_position - chr20$start_position + 1
nrow(chr20)                                           # all genes (any biotype)
sum(chr20$gene_biotype == "protein_coding")           # protein-coding genes only
round(mean(chr20$length))                             # mean length, bp
round(median(chr20$length))                           # median is much smaller: long genes skew the mean
head(sort(table(chr20$gene_biotype), decreasing = TRUE), 5)
```
</details>

<div class="bx-check" markdown="1">
Open [ensembl.org](https://www.ensembl.org), search ENSG00000076242 and confirm MLH1 on 3p22.2. For chromosome 20 we got 1,972 genes, 548 protein-coding, mean length about 25.6 kb and median about 4.9 kb (Ensembl release 116, December 2026). A newer release will give slightly different numbers; record the release that `listEnsembl()` prints. AI code often invents attribute names (`gene_symbol`, `chromosome`): `searchAttributes()` shows the real ones.
</div>

<div class="bx-block" id="b1-8"><span class="t">115–120 min</span> <span class="pill film">Film</span>
<h2>E3 · Sequence alignment and BLAST</h2></div>

{% include film.html id="E3" %}

<div class="bx-block" id="b1-9"><span class="t">120–145 min</span> <span class="pill hands">Hands-on</span>
<h2>Biostrings: genomes, proteins and alignment</h2></div>

Biostrings stores sequences as `DNAStringSet` and `AAStringSet` objects, which are much faster than plain text for genome-sized strings. We start with the SARS-CoV-2 reference genome (RefSeq NC_045512.2, 29,903 bases), small enough to explore in full. GC content, dinucleotide counts and palindromes (sequences equal to their own reverse complement, often restriction or binding sites) are the first descriptive statistics of any sequence. Translating the spike gene gives the protein targeted by the mRNA vaccines; the D614G change at position 614 was the first variant to spread worldwide. Then we compare human and mouse TP53, the most frequently mutated gene in human cancer. A global alignment with the BLOSUM62 scoring matrix lines up both proteins end to end; percent identity tells you how conserved p53 is, which is why mouse models of TP53 loss are informative. A multiple alignment of seven species then gives a tree that should match what you know of evolution. (The 2021 version downloaded the genome with `biomartr`; we now fetch the single FASTA directly from NCBI in `r/data_s1.R`, which is faster and has fewer moving parts.)

<div class="bx-prompt" markdown="1">
Prompt
```text
With Biostrings, read ../data/s1/sarscov2_NC_045512.2.fasta into a DNAStringSet and report its length, A/C/G/T counts, GC content, the 16 dinucleotide counts and the 5 most frequent trinucleotides. Show the reverse complement of the first 30 bases, palindromes with arm length >= 8, and translate the spike gene (positions 21563-25384).
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "With Biostrings, read ../data/s1/sarscov2_NC_045512.2.fasta into a DNAStringSet
#          and report its length, A/C/G/T counts, GC content, the 16 dinucleotide counts
#          and the 5 most frequent trinucleotides. Show the reverse complement of the first
#          30 bases, palindromes with arm length >= 8, and translate the spike gene
#          (positions 21563-25384)."
library(Biostrings)
sars <- readDNAStringSet("../data/s1/sarscov2_NC_045512.2.fasta")
sars
width(sars)
alphabetFrequency(sars)[, c("A", "C", "G", "T", "N")]
letterFrequency(sars, "GC", as.prob = TRUE)
dinucleotideFrequency(sars)
head(sort(trinucleotideFrequency(sars)[1, ], decreasing = TRUE), 5)

g <- sars[[1]]                     # one DNAString
subseq(g, 1, 30)
reverseComplement(subseq(g, 1, 30))
pal <- findPalindromes(g, min.armlength = 8)
length(pal); head(pal, 3)
vcountPattern("ACAG", sars)        # counts a motif (overlapping matches)

# The spike gene (S) is at 21563-25384 in NC_045512.2. Translate it.
spike_dna <- subseq(g, 21563, 25384)
spike <- translate(spike_dna)
length(spike)                      # 1274 = 1273 amino acids + stop (*)
subseq(spike, 1, 20)               # starts MFVFLVLLPLVSSQ...
subseq(spike, 614, 614)            # D614 (the D614G variant site)
```
</details>

<div class="bx-check" markdown="1">
GC by hand from the letter counts: (5492 + 5863)/29903 = **0.380**. The spike protein should be 1,273 amino acids plus a stop (`*`) and start with `MFVFLVLLPLVSS`; compare with UniProt [P0DTC2](https://www.uniprot.org/uniprotkb/P0DTC2). If an AI translates the whole genome in one go, you get a warning ("last 2 bases were ignored") and a 9,967-residue "protein" with 774 stop codons: a genome is not one reading frame.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
With Biostrings and pwalign, globally align human (../data/s1/tp53_human_P04637.fasta) and mouse (../data/s1/tp53_mouse_P02340.fasta) TP53 protein sequences using BLOSUM62 (gap opening 10, extension 0.5) and report the score and percent identity, and print the alignment.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
hs <- readAAStringSet("../data/s1/tp53_human_P04637.fasta")[[1]]
mm <- readAAStringSet("../data/s1/tp53_mouse_P02340.fasta")[[1]]
c(human = length(hs), mouse = length(mm))
subseq(hs, 175, 175)               # R175, a TP53 hotspot

# PROMPT: "With Biostrings and pwalign, globally align human (../data/s1/tp53_human_P04637.fasta)
#          and mouse (../data/s1/tp53_mouse_P02340.fasta) TP53 protein sequences using BLOSUM62
#          (gap opening 10, extension 0.5) and report the score and percent identity, and
#          print the alignment."
aln <- pwalign::pairwiseAlignment(hs, mm, substitutionMatrix = "BLOSUM62",
                                  gapOpening = 10, gapExtension = 0.5, type = "global")
pwalign::score(aln)
pwalign::pid(aln, type = "PID1")   # identical positions / aligned positions incl. gaps
pwalign::pid(aln, type = "PID3")   # identical positions / length of the shorter sequence
pwalign::writePairwiseAlignments(aln, block.width = 60) |> capture.output() |> head(22) |> cat(sep = "\n")
```
</details>

<div class="bx-check" markdown="1">
Paste both sequences into [NCBI BLASTp](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins) ("Align two or more sequences"). R gives 76.8% (PID1, 304/396 positions) and 77.9% (PID3). BLAST reports a similar value but is a **local** alignment with its own denominator, so small differences are expected; a large difference means something is wrong.

**Trap:** most AI assistants still write `library(Biostrings); pairwiseAlignment(...)`. Since Bioconductor 3.19 (2024) the function lives in **pwalign**; on Bioconductor 3.23 the old call fails with `could not find function "pairwiseAlignment"`, and `Biostrings::pairwiseAlignment` gives "is not an exported object". The fix is `pwalign::pairwiseAlignment`. Log it.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
With stringr, for kmers <- c("AAACGGTT","CCGGAATT","CCGGTTAA","ACTACGGT","ACGGTTACC") show which contain "AA", how many times, and replace AA or GG with NN. Then count "TTT" in the SARS-CoV-2 genome with stringr::str_count and with Biostrings::countPattern and explain any difference.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "With stringr, for kmers <- c("AAACGGTT","CCGGAATT","CCGGTTAA","ACTACGGT",
#          "ACGGTTACC") show which contain "AA", how many times, and replace AA or GG with NN.
#          Then count "TTT" in the SARS-CoV-2 genome with stringr::str_count and with
#          Biostrings::countPattern and explain any difference."
library(stringr)
kmers <- c("AAACGGTT", "CCGGAATT", "CCGGTTAA", "ACTACGGT", "ACGGTTACC")
str_detect(kmers, "AA")
str_subset(kmers, "AA")
str_count(kmers, "AA")
str_replace_all(kmers, "AA|GG", "NN")

# On the real genome: stringr and Biostrings disagree for repeats. Why?
sars_chr <- as.character(g)
c(stringr = str_count(sars_chr, "TTT"), Biostrings = countPattern("TTT", g))
```
</details>

<div class="bx-check" markdown="1">
stringr finds 709 "TTT" and Biostrings 1,004. Count by hand in `"TTTT"`: stringr says 1 (non-overlapping), Biostrings says 2 (overlapping). For motif counting in DNA you almost always want overlapping matches.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
Read ../data/s1/tp53_orthologs.fasta as an AAStringSet, align it with the msa package (ClustalOmega), convert the alignment to ape AAbin with msaConvert, compute a protein distance matrix with ape::dist.aa and draw a neighbour-joining tree rooted on zebrafish.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Read ../data/s1/tp53_orthologs.fasta as an AAStringSet, align it with msa
#          (ClustalOmega), convert the alignment to ape AAbin with msaConvert, compute a
#          protein distance matrix with ape::dist.aa and draw a neighbour-joining tree
#          rooted on zebrafish."
library(msa)
orth <- readAAStringSet("../data/s1/tp53_orthologs.fasta")
width(orth)
msa_aln <- msa(orth, method = "ClustalOmega")
aa <- msaConvert(msa_aln, type = "ape::AAbin")
d <- ape::dist.aa(aa, pairwise.deletion = TRUE, scaled = TRUE)   # proportion of differing residues
round(as.matrix(d)["human_P04637", ], 2)
tree <- ape::nj(d)
plot(ape::root(tree, outgroup = "zebrafish_P79734", resolve.root = TRUE), cex = 0.9)
```
</details>

<div class="bx-check" markdown="1">
Does the tree make biological sense? Mouse and rat should pair, human should sit with the other mammals, and chicken, frog and zebrafish should branch off further out. Human-to-mouse distance (0.23) should be close to 1 minus the pairwise identity you computed above.
</div>

<div class="bx-block" id="b1-blast"><span class="t">145–155 min</span> <span class="pill hands">Hands-on</span>
<h2>BLAST: what is this sequence?</h2></div>

Pairwise alignment answers "how similar are these two sequences?". **BLAST** answers a different question: "here is one sequence; what in the whole database looks like it?". Instead of aligning against every one of millions of entries, BLAST finds short exact words (seeds) shared with the query, then extends only those into local alignments. Each hit comes with a **bit score** (higher = better alignment) and an **E-value**: the number of hits this good you would expect by chance in a database this size. An E-value of 1e-20 means "not chance"; an E-value of 1 means "could be noise". Use blastn for DNA and RNA, blastp for proteins.

The query below is a 120-base "mystery" sequence of the kind a molecular lab might sequence from a leukaemia sample. We send it to NCBI's BLAST servers from R through the URL API, the same service as the web page, and ask which human RefSeq transcripts it matches. NCBI's queue usually takes 30–90 seconds; if it is slow, the code reads a saved copy of the result.

<div class="bx-prompt" markdown="1">
Prompt
```text
In R with httr2, send this 120-base mystery sequence to NCBI BLAST (blastn, megablast, database refseq_rna, Homo sapiens only) through the URL API: submit with CMD=Put, wait until the status is READY (check no more than every 30 s), then download the hits as a table (FORMAT_TYPE=Text, ALIGNMENT_VIEW=Tabular). Add each hit's title with NCBI esummary and plot which part of the query each hit covers. If NCBI does not answer within 3 minutes, read the saved result ../data/s1/blast_mystery.tsv instead.
```
</div>

<details markdown="1"><summary>Reference code (tested, about 40 seconds, most of it waiting for NCBI)</summary>

```r
# PROMPT: "In R with httr2, send this 120-base mystery sequence to NCBI BLAST (blastn,
#          megablast, database refseq_rna, Homo sapiens only) through the URL API: submit
#          with CMD=Put, wait until the status is READY (check no more than every 30 s),
#          then download the hits as a table (FORMAT_TYPE=Text, ALIGNMENT_VIEW=Tabular).
#          Add each hit's title with NCBI esummary and plot which part of the query each
#          hit covers. If NCBI does not answer within 3 minutes, read the saved result
#          ../data/s1/blast_mystery.tsv instead."
library(httr2)
mystery <- paste0("GGCTCTATGGGTTTCTGAATGTCATCGTCCACTCAGCCACTGGATTTAAGCAGAGTTCAA",
                  "AAGCCCTTCAGCGGCCAGTAGCATCTGACTTTGAGCCTCAGGGTCTGAGTGAAGCCGCTC")
blast_url <- "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
fields <- c("query", "subject", "identity", "length", "mismatches", "gaps",
            "q_start", "q_end", "s_start", "s_end", "evalue", "bitscore")

blast_ncbi <- function(seq, max_wait = 180) {
  put <- request(blast_url) |>
    req_body_form(CMD = "Put", PROGRAM = "blastn", MEGABLAST = "on", DATABASE = "refseq_rna",
                  ENTREZ_QUERY = "Homo sapiens[organism]", QUERY = seq, TOOL = "cci_course") |>
    req_perform() |> resp_body_string()
  rid <- regmatches(put, regexpr("(?<=RID = )\\S+", put, perl = TRUE))   # request ID
  message("RID ", rid, ": waiting for NCBI")
  t0 <- Sys.time()
  repeat {
    Sys.sleep(30)                                     # NCBI asks: poll no more than every 30-60 s
    info <- request(blast_url) |>
      req_url_query(CMD = "Get", FORMAT_OBJECT = "SearchInfo", RID = rid) |>
      req_perform() |> resp_body_string()
    if (grepl("Status=READY", info)) break
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > max_wait) stop("NCBI is slow")
  }
  txt <- request(blast_url) |>
    req_url_query(CMD = "Get", FORMAT_TYPE = "Text", ALIGNMENT_VIEW = "Tabular", RID = rid) |>
    req_perform() |> resp_body_string()
  rows <- grep("^Query_", strsplit(txt, "\n")[[1]], value = TRUE)          # one line per hit
  read.delim(text = rows, header = FALSE, col.names = fields)
}

hits <- tryCatch(blast_ncbi(mystery),
                 error = function(e) { message("Using the saved result: ", conditionMessage(e))
                                       read.delim("../data/s1/blast_mystery.tsv") })

# Titles for the accession numbers, from NCBI E-utilities
summ <- request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi") |>
  req_url_query(db = "nuccore", id = paste(unique(hits$subject), collapse = ","), retmode = "json") |>
  req_perform() |> resp_body_json()
titles <- sapply(summ$result[unlist(summ$result$uids)], function(x) c(x$accessionversion, x$title))
hits$title <- titles[2, match(hits$subject, titles[1, ])]
hits$gene  <- ifelse(grepl("\\(BCR\\)", hits$title), "BCR",
                     ifelse(grepl("\\(ABL1\\)", hits$title), "ABL1", "other"))
hits[, c("subject", "gene", "identity", "q_start", "q_end", "s_start", "s_end", "evalue", "bitscore")]
substr(unique(hits$title), 1, 90)

ggplot(hits, aes(x = q_start, xend = q_end, y = subject, yend = subject, colour = gene)) +
  geom_segment(linewidth = 5) +
  scale_colour_manual(values = c(BCR = "#0072B5", ABL1 = "#BC3C29", other = "grey60")) +
  geom_vline(xintercept = 60.5, linetype = 2) +
  labs(x = "Position in the mystery sequence (1-120)", y = NULL,
       title = "Which part of the query does each hit cover?")
```
</details>

<div class="bx-check" markdown="1">
**Check:**
- **No single transcript covers the whole query.** Bases 1–61 match *BCR* (NM_004327.4, 100% identity, E = 5e-24) and bases 61–120 match *ABL1* (NM_005157.6, E = 2e-23). The mystery sequence is the junction of the **BCR::ABL1** fusion (BCR exon 14 joined to ABL1 exon 2, the "e14a2" or "b3a2" transcript) made by the Philadelphia chromosome t(9;22) in chronic myeloid leukaemia and Ph-positive ALL. Imatinib targets the protein it makes. A normal reference has no fusion, so BLAST can only report the two halves.
- **Base 61 is counted twice.** BCR exon 14 ends in A and ABL1 exon 2 starts with A, so that one base fits both genes. Real fusion callers report the breakpoint with this kind of uncertainty.
- **The grey hits** are a predicted non-coding RNA (LOC107985554) that overlaps BCR on the opposite strand: look at `s_start` > `s_end`. Not every hit is biologically relevant; read the title.
- **Compare with the web page:** paste the sequence into [blastn](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&PROGRAM=blastn), database "RefSeq RNA", organism *Homo sapiens*. The top hits and E-values should be the same.

**Trap:** AI assistants often write `rBLAST` code for this. rBLAST runs BLAST on your own computer, so it needs BLAST+ installed and a database downloaded (gigabytes for human RefSeq). Ask for "the NCBI BLAST URL API with httr2" instead.
</div>

<div class="bx-block" id="b1-motif"><span class="t">155–165 min</span> <span class="pill hands">Hands-on</span>
<h2>Motifs: where does p53 bind?</h2></div>

Counting an exact word, as with "TTT" above, finds only perfect copies. Proteins that bind DNA are more tolerant. p53 binds about 20 bases made of two half-sites, RRRCWWGYYY (R = A or G, W = A or T, Y = C or T), and real sites differ from that pattern at several positions. A **motif** describes this tolerance. Line up many known sites and count the letters at each position: that is a **position frequency matrix**. Divide by the number of sites to get probabilities, then take log2 of each probability over the background (25%). The result is a **position weight matrix (PWM)**, in which a positive number means "seen more often than chance". A candidate site's score is the sum of its letters' weights. A **sequence logo** draws the same matrix: tall letters are the positions p53 cares about.

We take the TP53 matrix from [JASPAR](https://jaspar.elixir.no/matrix/MA0106.3/) (MA0106.3), the open database of binding motifs, and scan 5 kb around the start of transcription (TSS) of 12 genes: 6 known p53 targets (CDKN1A/p21, MDM2, BAX, GADD45A, BBC3/PUMA, RRM2B) and 6 control genes (ACTB, GAPDH, TBP, ALB, HBB, INS). `r/data_s1.R` downloads both from JASPAR and Ensembl (GRCh38). The p53 site is palindromic, so it scores on both strands; we count each position once.

<div class="bx-prompt" markdown="1">
Prompt
```text
Read the JASPAR TP53 count matrix ../data/s1/MA0106.3_TP53.jaspar. Add a pseudocount of 1, turn it into a probability matrix and a log2-odds position weight matrix (background 25% per base), and draw the sequence logo with ggseqlogo. Then scan both strands of the 12 promoters in ../data/s1/p53_promoters.fasta (3 kb upstream to 2 kb downstream of each TSS) with Biostrings::matchPWM. Keep sites scoring at least 85% of the way from the worst to the best possible score, and report per gene the number of sites, the best relative score and its position relative to the TSS.
```
</div>

<details markdown="1"><summary>Reference code (tested)</summary>

```r
# PROMPT: "Read the JASPAR TP53 count matrix ../data/s1/MA0106.3_TP53.jaspar. Add a pseudocount
#          of 1, turn it into a probability matrix and a log2-odds position weight matrix
#          (background 25% per base), and draw the sequence logo with ggseqlogo. Then scan both
#          strands of the 12 promoters in ../data/s1/p53_promoters.fasta (3 kb upstream to 2 kb
#          downstream of each TSS) with Biostrings::matchPWM. Keep sites scoring at least 85%
#          of the way from the worst to the best possible score, and report per gene the number
#          of sites, the best relative score and its position relative to the TSS."
library(Biostrings)
library(ggseqlogo)
x   <- readLines("../data/s1/MA0106.3_TP53.jaspar")[-1]           # line 1 is the header
pfm <- t(sapply(x, function(l) as.integer(strsplit(trimws(gsub(".*\\[|\\]", "", l)), " +")[[1]])))
dimnames(pfm) <- list(c("A", "C", "G", "T"), NULL)
ppm <- prop.table(pfm + 1, 2)            # counts -> probabilities (each column sums to 1)
pwm <- log2(ppm / 0.25)                  # log-odds: > 0 = more often than chance
round(pwm[, 1:6], 2)
ggseqlogo(ppm) + ggplot2::ggtitle("TP53 binding motif (JASPAR MA0106.3)")

prom <- readDNAStringSet("../data/s1/p53_promoters.fasta")
names(prom) <- sub(" .*", "", names(prom))
lo <- minScore(pwm); hi <- maxScore(pwm)
scan_one <- function(s, cut = 0.85) {
  f <- matchPWM(pwm, s, min.score = lo + cut * (hi - lo), with.score = TRUE)
  r <- matchPWM(reverseComplement(pwm), s, min.score = lo + cut * (hi - lo), with.score = TRUE)
  d <- data.frame(pos = c(start(f), start(r)) - 3001,             # 3001 = the TSS
                  site = c(as.character(f), as.character(r)),
                  rel = (c(mcols(f)$score, mcols(r)$score) - lo) / (hi - lo))
  d <- d[order(-d$rel), ]; d[!duplicated(d$pos), ]             # a palindromic site scores on both strands: count once
}
hits <- lapply(prom, scan_one)
p53_targets <- c("CDKN1A", "MDM2", "BAX", "GADD45A", "BBC3", "RRM2B")
data.frame(gene  = names(hits),
           group = ifelse(names(hits) %in% p53_targets, "p53 target", "control"),
           sites = sapply(hits, nrow),
           best  = sapply(hits, function(d) if (nrow(d)) round(100 * max(d$rel), 1) else NA),
           pos   = sapply(hits, function(d) if (nrow(d)) d$pos[which.max(d$rel)] else NA),
           row.names = NULL)
hits$CDKN1A

# How many sites would random DNA of the same composition give? Shuffle each promoter.
set.seed(1)
shuffled <- DNAStringSet(lapply(prom, function(s) s[sample(length(s))]))
sum(sapply(lapply(shuffled, scan_one), nrow))
```
</details>

<div class="bx-check" markdown="1">
**Check:**
- **The logo:** two copies of C-A-T-G (positions 3–6 and 13–16) separated by a few weak positions. These are the two half-sites.
- **The best site in the genome's most studied p53 target:** CDKN1A has one site, `AACATGTCCCAACATGTT` at **−2,264** (95% of the maximum score). This is the p21 enhancer site that el-Deiry and colleagues showed p53 binds (*Cell* 1993; reported as "2.4 kb upstream"). Find it yourself in the UCSC Genome Browser on hg38 (Session 2, E16): chr6:36,676,450-36,676,467, from the coordinates in the FASTA header.
- **Targets vs controls:** 5 of 6 targets have a site, against 2 of 6 controls (ALB and HBB, both below 89%). Shuffled DNA of the same composition gives 1 site in 60,000 bases. A PWM scan gives a list of *candidates*. Whether p53 binds there depends on chromatin and other proteins, and is tested with ChIP-seq.
- **RRM2B scores nothing:** its known p53 site is in intron 1, outside our window. A scan only sees the sequence you give it.

Ask the AI why we add 1 to every count before taking the log (hint: log2 of 0).
</div>

<div class="bx-block" id="b1-10"><span class="t">165–175 min</span> <span class="pill talk">Talk</span>
<h2>Genomic data ethics in 10 minutes</h2></div>

**Consent.** A patient who consents to a diagnostic NGS panel has not consented to research on their genome. Research use needs IRB approval and consent that names the use (specific) or the kind of future use (broad). Germline findings affect relatives who never consented; plan in advance what you will do with incidental findings such as a BRCA2 or MLH1 pathogenic variant.

**Re-identification.** Removing the name and MRN does not make a genome anonymous. The genome is itself an identifier: Y-chromosome markers have been matched to surnames in public genealogy databases (Gymrek et al., *Science* 2013), and summary statistics from a GWAS can reveal whether a person took part (Homer et al., *PLoS Genetics* 2008). Rare variants, dates and a small hospital population make it easier still. Treat genomic data from KHCC patients as identifiable, store it only in approved locations, and share it only under a data-use agreement.

**AI assistants.** Never paste patient rows, MRNs, names, dates of birth or variant lists linked to a patient into an external LLM (ChatGPT, Claude, Gemini or any web tool). Paste the **structure** instead: the output of `str(ds)` or `names(ds)` with made-up values. That is why this course uses a synthetic cohort: you can paste anything from `hodgkin_synthetic.csv` into a prompt. With a real extract you cannot.

<div class="bx-check" markdown="1">
Answer in two lines in your notebook: which column of today's CSV would be most identifying in a real extract (hint: think about dates), and why a genome cannot be fully anonymised.
</div>

<div class="bx-block" id="b1-11"><span class="t">175–180 min</span> <span class="pill talk">Log</span>
<h2>Take-home and verification log</h2></div>

**Take-home**

1. Look before you analyse: `str()`, `table()` and row counts catch most errors, including invisible spaces in `Stage`.
2. Survival analysis needs a time and an event per patient; check events per group before trusting a hazard ratio.
3. Use stable IDs (Ensembl, UniProt, RefSeq) and record the database release you queried.
4. AI code is a draft. Packages move (`pairwiseAlignment` → `pwalign`) and column names get invented; your check decides whether it is right.

**Verification log.** Fill the table at the end of `r/session-1.Rmd`: for each hands-on block, the prompt you used, what the AI got wrong (invented column, wrong package, wrong test, silent row loss), and the check that caught it. Knit the notebook to HTML and upload it to the course page. A log with "nothing went wrong" in every row is less credible than one with two honest failures.

<div class="bx-block" id="b1-bonus"><span class="t">Bonus · take-home, about 30 min</span> <span class="pill hands">Hands-on</span>
<h2>Bonus: assemble a genome from reads</h2></div>

A sequencer never reads a genome from end to end. It returns millions of short pieces (reads) from random places on both strands. When a reference genome exists, as for human, we **align** reads to it (Session 2). When none exists (a new virus, a new organism, or a tumour region rearranged beyond recognition), we have to **assemble**: put the pieces back together using only their overlaps.

We do it here on **phiX174**, a virus of bacteria with a 5,386-base circular DNA genome. It was the first DNA genome ever sequenced (Sanger, 1977), and Illumina still adds phiX DNA to sequencing runs as a quality control. Because we know the true sequence, we can check every step.

**How a de Bruijn assembler works.** Cut every read into overlapping words of length *k* (k-mers). Two k-mers are joined if the last k−1 letters of one equal the first k−1 letters of the next. Where the path has no forks, the joined k-mers spell one continuous sequence, a **contig**. Three things break contigs:

- **Sequencing errors** create k-mers that exist in one read only. We drop k-mers seen fewer than 3 times.
- **Repeats** longer than k create forks: the graph cannot tell which copy leads where. A larger k resolves more repeats, but each k-mer then needs a longer error-free stretch of read.
- **Gaps in coverage** leave no k-mers to join.

**N50** summarises an assembly: sort contigs from longest to shortest and add their lengths; N50 is the length of the contig at which you pass half the total. Higher is better, but N50 says nothing about whether the contigs are *correct*. Only a comparison with a known sequence, or with independent data, does that.

Real assemblers (SPAdes for bacteria and viruses, Flye or hifiasm for long reads) run on the command line, not in R, and handle far more: paired reads, uneven coverage, both alleles of a diploid genome. The toy assembler below is about 40 lines so you can read every step.

<div class="bx-prompt" markdown="1">
Prompt
```text
In R with Biostrings, take the phiX174 genome (pwalign::phiX174Phage, first sequence). Simulate 100-bp reads at 20x coverage from both strands, with a fixed seed. Then assemble them with a simple de Bruijn graph: count all k-mers (k = 31) in the reads and their reverse complements, keep k-mers seen at least 3 times, join k-mers that overlap by k-1 letters into contigs, and report the number of contigs, the longest contig and the N50. Finally align the longest contig to the true genome with pwalign.
```
</div>

<details markdown="1"><summary>Reference code (tested, runs in about 35 seconds)</summary>

```r
# PROMPT: "In R with Biostrings, take the phiX174 genome (pwalign::phiX174Phage, first
# sequence). Simulate 100-bp reads at 20x coverage from both strands, with a fixed seed.
# Then assemble them with a simple de Bruijn graph: count all k-mers (k = 31) in the reads
# and their reverse complements, keep k-mers seen at least 3 times, join k-mers that overlap
# by k-1 letters into contigs, and report the number of contigs, the longest contig and the
# N50. Finally align the longest contig to the true genome with pwalign."
library(Biostrings)
library(pwalign)
data(phiX174Phage, package = "pwalign")
genome <- phiX174Phage[[1]]                      # 5,386 bp, circular, first DNA genome sequenced (1977)
length(genome)

# 1. Simulate a sequencing run: random start positions, half the reads from the other strand.
simulate_reads <- function(genome, read_len = 100, coverage = 20, error_rate = 0, seed = 1) {
  set.seed(seed)
  n <- round(coverage * length(genome) / read_len)
  circ <- xscat(genome, subseq(genome, 1, read_len - 1))   # wrap around the circle
  starts <- sample(length(genome), n, replace = TRUE)
  reads <- DNAStringSet(Views(circ, start = starts, width = read_len))
  flip <- runif(n) < 0.5
  reads[flip] <- reverseComplement(reads[flip])
  if (error_rate > 0) {                                     # substitution errors
    r <- as.character(reads)
    for (i in seq_along(r)) {
      pos <- which(runif(read_len) < error_rate)
      for (p in pos) substr(r[i], p, p) <- sample(setdiff(c("A", "C", "G", "T"), substr(r[i], p, p)), 1)
    }
    reads <- DNAStringSet(r)
  }
  reads
}
reads <- simulate_reads(genome)
length(reads); width(reads)[1]

# 2. A tiny de Bruijn assembler: k-mers are the edges, joined where they overlap by k-1.
assemble <- function(reads, k = 31, min_count = 3) {        # k must be odd
  both <- as.character(c(reads, reverseComplement(reads)))   # we never know the strand
  kmers <- unlist(lapply(both, function(r) substring(r, 1:(nchar(r) - k + 1), k:nchar(r))))
  counts <- table(kmers)
  solid <- names(counts)[counts >= min_count]                # drop rare (error) k-mers
  rc <- setNames(as.character(reverseComplement(DNAStringSet(solid))), solid)
  nxt <- split(solid, substr(solid, 1, k - 1))               # k-mers that start with a (k-1)-mer
  prv <- split(solid, substr(solid, 2, k))                   # k-mers that end with a (k-1)-mer
  out_deg <- function(x) length(nxt[[substr(x, 2, k)]])
  in_deg  <- function(x) length(prv[[substr(x, 1, k - 1)]])
  used <- setNames(rep(FALSE, length(solid)), solid)
  mark <- function(x) used[c(x, rc[[x]])] <<- TRUE           # a k-mer and its other strand
  walk <- function(start) {                                  # extend while the path is unbranched
    path <- start; mark(start); cur <- start
    while (out_deg(cur) == 1) {
      cand <- nxt[[substr(cur, 2, k)]]
      if (in_deg(cand) != 1) break
      if (used[[cand]]) {                                    # back at the start: a circle
        if (cand == start) attr(path, "circular") <- TRUE
        break
      }
      path <- c(path, cand); mark(cand); cur <- cand
    }
    seq <- paste0(path[1], paste(substr(path[-1], k, k), collapse = ""))
    if (isTRUE(attr(path, "circular"))) seq <- substr(seq, 1, nchar(seq) - (k - 1))  # drop the overlap
    seq
  }
  is_start <- vapply(solid, function(x) {
    p <- prv[[substr(x, 1, k - 1)]]
    length(p) != 1 || out_deg(p) != 1
  }, logical(1))
  contigs <- character(0)
  for (x in solid[is_start]) if (!used[[x]]) contigs <- c(contigs, walk(x))
  for (x in solid) if (!used[[x]]) contigs <- c(contigs, walk(x))   # pure cycles (circular genome)
  DNAStringSet(contigs)
}
n50 <- function(w) { w <- sort(w, decreasing = TRUE); w[which(cumsum(w) >= sum(w) / 2)[1]] }

contigs <- assemble(reads, k = 31)
c(contigs = length(contigs), longest = max(width(contigs)), N50 = n50(width(contigs)))

# 3. Check against the truth. The genome is a circle, so the contig may start anywhere and
#    may be the reverse strand: align to the genome written twice, on both strands.
best <- contigs[which.max(width(contigs))][[1]]
ref2 <- xscat(genome, genome)
aln_f <- pairwiseAlignment(best, ref2, type = "global-local")
aln_r <- pairwiseAlignment(reverseComplement(best), ref2, type = "global-local")
aln <- if (score(aln_f) >= score(aln_r)) aln_f else aln_r
c(contig_length = length(best), percent_identity = round(pid(aln), 2), mismatches = nmismatch(aln))

# 4. Experiments: sequencing errors, and the size of k.
reads_err <- simulate_reads(genome, error_rate = 0.01)
sapply(c(keep_all = 1, min_3 = 3, min_5 = 5), function(m) {
  ctg <- assemble(reads_err, k = 31, min_count = m)
  c(contigs = length(ctg), longest = max(width(ctg)), N50 = n50(width(ctg)))
})
sapply(c(k9 = 9, k13 = 13, k21 = 21, k31 = 31), function(k) {
  ctg <- assemble(reads, k = k)
  c(contigs = length(ctg), longest = max(width(ctg)), N50 = n50(width(ctg)))
})
```
</details>

<div class="bx-check" markdown="1">
**Check:**
- **Clean reads:** 1,077 reads give **one contig of 5,386 bases, 100% identical** to phiX174 with 0 mismatches: the full circle. If you get 5,416, the code did not remove the k−1 letters where the circle joins itself.
- **Reads with 1% errors:** keeping every k-mer gives about 1,800 tiny contigs (N50 43). Requiring 3 copies gives 2 contigs (3,113 and 2,328 bases), both still 100% correct. Requiring 5 copies loses real k-mers too, giving 29 contigs.
- **The size of k:** k = 9 gives about 980 contigs, because 9-letter words repeat many times in 5,386 bases. k = 13 gives 7 contigs, and k = 21 or 31 gives the whole genome.

Ask the AI why k must be odd here. The answer: an odd-length k-mer can never be its own reverse complement, so each k-mer has a separate partner on the other strand.
</div>

**Try next:** assemble the SARS-CoV-2 genome from Block 9 (29,903 bases) with the same code. It takes about a minute. You will get 2 contigs: one of 29,929 bases and one that is just 31 A's. Work out why. Two hints: the genome ends in a run of 33 A's, so the k-mer AAA…A is followed by itself (a loop in the graph); and our simulator wraps reads around the end as if every genome were a circle, but SARS-CoV-2 is linear. Change the simulator so that no read crosses the end: you should get one contig of 29,866 bases. Where are the 37 missing bases?


<div class="bx-block" id="b1-bonus2"><span class="t">Bonus 2 · take-home, about 30 min</span> <span class="pill hands">Hands-on</span>
<h2>Bonus 2: discover a motif nobody told you about</h2></div>

In the Motifs block we knew the p53 motif and searched for it. Often you have the opposite problem: a set of sequences that you suspect share a binding site (the promoters of genes that rise together in an RNA-seq experiment, or the peaks from a ChIP-seq run) and no idea what the site looks like. Finding it is **de novo motif discovery**.

The **Gibbs sampler** (Lawrence et al., *Science* 1993) is the classic method and fits in 25 lines. Guess one window of width *w* in every sequence, at random. Then repeat: take one sequence out, build a probability matrix from the windows in all the others, score every window of the sequence you took out against that matrix, and choose its new window at random, with better-fitting windows more likely. Windows that contain the real motif agree with each other, so the matrix sharpens round by round. Because the start is random, run it several times and keep the best run.

We test it where we know the answer: 20 random sequences of 200 bases, each hiding one TP53 site drawn from the JASPAR probabilities. Then we run the same code on shuffled sequences, where no motif exists, to see what "nothing" looks like. Real tools (MEME, STREME, HOMER) add background models, repeat masking and statistics, and run outside R; the idea is the same.

<div class="bx-prompt" markdown="1">
Prompt
```text
In R, simulate 20 random DNA sequences of 200 bases (fixed seed) and hide one TP53 site in each, drawn letter by letter from the JASPAR TP53 probabilities (ppm). Then, without telling the program what the motif is, find it with a Gibbs sampler of width 10: start at random positions, repeatedly remove one sequence, build a profile from the others, and resample that sequence's position in proportion to how well each window fits the profile. Run 8 random restarts, keep the best, report how many of the found positions fall inside the hidden sites, draw the logo, and repeat on shuffled sequences as a negative control.
```
</div>

<details markdown="1"><summary>Reference code (tested, runs in about 5 seconds; needs <code>ppm</code> and <code>ggseqlogo</code> from the Motifs block)</summary>

```r
# PROMPT: "In R, simulate 20 random DNA sequences of 200 bases (fixed seed) and hide one TP53
#          site in each, drawn letter by letter from the JASPAR TP53 probabilities (ppm). Then,
#          without telling the program what the motif is, find it with a Gibbs sampler of
#          width 10: start at random positions, repeatedly remove one sequence, build a profile
#          from the others, and resample that sequence's position in proportion to how well
#          each window fits the profile. Run 8 random restarts, keep the best, report how many
#          of the found positions fall inside the hidden sites, draw the logo, and repeat on
#          shuffled sequences as a negative control."
set.seed(42)
n <- 20; L <- 200; w_site <- ncol(ppm)
planted <- integer(n)
seqs <- DNAStringSet(sapply(1:n, function(i) {
  bg   <- sample(c("A", "C", "G", "T"), L, replace = TRUE)
  site <- apply(ppm, 2, function(p) sample(c("A", "C", "G", "T"), 1, prob = p))
  planted[i] <<- sample(1:(L - w_site + 1), 1)
  bg[planted[i]:(planted[i] + w_site - 1)] <- site
  paste(bg, collapse = "")
}))
seqs[1:3]

gibbs <- function(seqs, w = 10, iters = 600, seed = 1) {
  set.seed(seed)
  S <- lapply(as.character(seqs), function(s) match(strsplit(s, "")[[1]], c("A", "C", "G", "T")))
  n <- length(S)
  pos <- sapply(S, function(s) sample(1:(length(s) - w + 1), 1))      # random start
  profile <- function(use) {                                            # 4 x w probabilities
    sites <- sapply(use, function(j) S[[j]][pos[j]:(pos[j] + w - 1)])
    sapply(1:w, function(k) (tabulate(sites[k, ], 4) + 0.5) / (length(use) + 2))
  }
  window_scores <- function(s, P) {                                     # log-odds of every window
    starts <- 1:(length(s) - w + 1)
    rowSums(sapply(1:w, function(k) log2(P[cbind(s[starts + k - 1], k)] / 0.25)))
  }
  for (it in 1:iters) {
    i  <- sample(1:n, 1)
    ll <- window_scores(S[[i]], profile(setdiff(1:n, i)))
    pos[i] <- sample(seq_along(ll), 1, prob = 2^(ll - max(ll)))         # better fit = more likely
  }
  P <- profile(1:n)
  list(pos = pos, P = `rownames<-`(P, c("A", "C", "G", "T")),
       score = sum(sapply(1:n, function(j) window_scores(S[[j]], P)[pos[j]])))
}
runs <- lapply(1:8, function(s) gibbs(seqs, seed = s))
round(sapply(runs, `[[`, "score"))                                      # restarts differ
best <- runs[[which.max(sapply(runs, `[[`, "score"))]]
paste(rownames(best$P)[apply(best$P, 2, which.max)], collapse = "")     # consensus
sum(best$pos >= planted & best$pos + 9 <= planted + w_site - 1)         # found inside the hidden site
info_bits <- function(P) round(sum(2 + colSums(P * log2(P))), 1)        # 0 = random, 20 = perfect
info_bits(best$P)
ggseqlogo(list(found = best$P, JASPAR = ppm))

# Negative control: the same letters, shuffled, so there is no motif to find.
shuffled_seqs <- DNAStringSet(lapply(seqs, function(s) s[sample(length(s))]))
ctrl <- lapply(1:8, function(s) gibbs(shuffled_seqs, seed = s))
info_bits(ctrl[[which.max(sapply(ctrl, `[[`, "score"))]]$P)
```
</details>

<div class="bx-check" markdown="1">
**Check:**
- **It finds the hidden site:** the best run's consensus is `ACATGTCCGG`, one half-site of p53 (compare positions 2–11 of the JASPAR logo), and 17 of its 20 windows fall inside the hidden sites.
- **Information content:** 9.9 bits for the found motif against 6.7 for the shuffled control. The control is not zero: given enough random windows, the sampler always finds *something*. That is why real tools report a p-value or E-value.
- **The restarts differ** (scores from 227 to 244 with the seed above). One run is not enough.

Ask the AI why we search with width 10 and not 18 (hint: each half-site is a strong motif on its own, and a wide window has more ways to go wrong).
</div>

**Try next:** run `gibbs()` on the 6 real p53 target promoters from the Motifs block (`prom[p53_targets]`, width 10, 1,500 iterations, 8 restarts; about 15 seconds). You will not get p53. You will get `TTTTTTTTTT`. Find out why: look at the windows it chose, then search for "Alu poly-A tail". Real promoters are full of simple repeats that match each other far better than any binding site, which is why motif finders mask repeats first and compare against a background built from the same kind of DNA.
