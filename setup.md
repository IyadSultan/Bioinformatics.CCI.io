---
layout: page
title: "Setup — before Session 1"
permalink: /setup/
---
<a class="bx-download" href="https://github.com/IyadSultan/Bioinformatics.CCI.io/releases/latest/download/Bioinformatics_CCI_course.zip">⬇ Download all course files (zip, 90 MB)</a>
<p class="bx-dim">Notebooks, install script, all data already downloaded, and the slides. Unzip, then double-click <code>Bioinformatics_CCI_course.Rproj</code>. Details in step 3.</p>

Allow **45 minutes** the first time, on a good connection. Do it at least two days before Session 1 so we can fix problems by email.

## 1. Install R and RStudio (10 min)
1. Install **R 4.5 or newer** from [cran.r-project.org](https://cran.r-project.org).
2. Install **RStudio Desktop** from [posit.co/download/rstudio-desktop](https://posit.co/download/rstudio-desktop/).
3. Open RStudio and type `R.version.string` in the Console. You should see 4.5 or higher.

No admin rights or a slow laptop? Use [Posit Cloud](https://posit.cloud) (free tier) — the course runs there, but Session 2 alignment and Session 3 methylation are slower.

## 2. Install the course packages (15–40 min)
Download [`install.R`]({{ "/r/install.R" | relative_url }}), open it in RStudio and click **Source**. When it ends with `All course packages installed.` you are done. If it lists missing packages, send the message to the instructor.

## 3. Download the notebooks and data

**Easiest: everything in one file.** [Download Bioinformatics_CCI_course.zip](https://github.com/IyadSultan/Bioinformatics.CCI.io/releases/latest/download/Bioinformatics_CCI_course.zip) (90 MB). It holds the four session notebooks, `install.R`, **all the data already downloaded** (`data/s1`–`s4`), the synthetic cohort, the processed GEO files, a sample FASTQ and the database slides.

1. Unzip it somewhere simple, for example `Documents/Bioinformatics_CCI_course`.
2. Double-click `Bioinformatics_CCI_course.Rproj` to open the folder in RStudio as a project.
3. Open `r/session-1.Rmd`. You do not need to run the `data_sN.R` scripts: the data are already there.

**Using Claude Code?** The folder includes a `CLAUDE.md` and a `/r` command. Write a prompt, a question or rough code anywhere in a notebook, then type `/r` (or `/r session-2` for one notebook) in Claude Code. Claude turns your changes into working R code, explains each fix in `# Claude:` comments, stamps the time at the end of each chunk it touched, knits the notebook, and commits the working version to a local git history (it never uploads anything). You need [git](https://git-scm.com/downloads) installed.

**Or download the parts one by one:**
- Session notebooks: [Session 1]({{ "/r/session-1.Rmd" | relative_url }}) · [Session 2]({{ "/r/session-2.Rmd" | relative_url }}) · [Session 3]({{ "/r/session-3.Rmd" | relative_url }}) · [Session 4]({{ "/r/session-4.Rmd" | relative_url }})
- Data scripts (run once, they cache files under `data/`): [S1]({{ "/r/data_s1.R" | relative_url }}) · [S2]({{ "/r/data_s2.R" | relative_url }}) · [S3]({{ "/r/data_s3.R" | relative_url }}) · [S4]({{ "/r/data_s4.R" | relative_url }})
- Teaching cohort: [`hodgkin_synthetic.csv`]({{ "/assets/data/hodgkin_synthetic.csv" | relative_url }}) — 300 **synthetic** paediatric Hodgkin lymphoma patients with the same columns as the KHCC teaching file used in 2021. No real patient is in it.

If you download the parts one by one, make one folder (for example `Documents/bioinformatics`) with sub-folders `r/`, `data/` and `assets/data/`, open it in RStudio as a project (File → New Project → Existing Directory), and run each `data_sN.R` once. `r/` holds the code, `data/` the downloaded data, `assets/data/` the small course files.

## Optional: the IGV genome browser (5 min)
Session 2 opens your own alignment (BAM file) in IGV, the Integrative Genomics Viewer from the Broad Institute.
- **Desktop:** [download IGV](https://igv.org/download/html/download.html) for Windows, macOS or Linux; the installers include Java.
- **No install:** [IGV-Web](https://igv.org/app/) runs in the browser. Files you load from your computer stay on your computer.

## 4. Choose an AI assistant
Any of ChatGPT, Claude, Gemini or GitHub Copilot in RStudio works. Rules for this course:
- Paste **prompts and code**, never patient data. The course data are public or synthetic.
- Keep a **verification log** (a plain text file): for every prompt, what the AI got wrong and how you found out.
- When the AI's code fails, paste the **error message** back with the line `Use only functions that exist in <package> version <x>; check the help page.`

## 5. Check
Run this in the Console. Every line should print `TRUE`.
```r
pk <- c("tidyverse","survival","Biostrings","ShortRead","Rsamtools","VariantAnnotation",
        "snpStats","DESeq2","gprofiler2","minfi","maftools","bio3d","AlphaMissenseR")
sapply(pk, requireNamespace, quietly = TRUE)
```
