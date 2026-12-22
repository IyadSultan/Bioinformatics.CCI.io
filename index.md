---
layout: page
title: ""
permalink: /
---
<div class="bx-hero">
  <div class="eyebrow">MSc Cancer Care Informatics · KHCC &amp; University of Jordan</div>
  <h1>Bioinformatics, hands-on, in R</h1>
  <p>Four three-hour sessions. Every exercise follows the same loop: watch a five-minute film, type a prompt into your AI assistant, predict the result, run the code in RStudio, then <strong>check it</strong> — and log every mistake the AI made.</p>
</div>

<div class="bx-cards">
  <a class="bx-card" href="{{ "/setup/" | relative_url }}"><div class="n">Before session 1</div><h3>Setup</h3><p>Install R, RStudio and the course packages; download the data; pick an AI assistant.</p></a>
  <a class="bx-card" href="{{ "/session-1/" | relative_url }}"><div class="n">Session 1 · 180 min</div><h3>From patient data to sequences</h3><p>R and tidyverse on a lymphoma cohort, statistics and Kaplan-Meier, biological databases, FASTA, alignment and BLAST, genomic data ethics.</p></a>
  <a class="bx-card" href="{{ "/session-2/" | relative_url }}"><div class="n">Session 2 · 180 min</div><h3>Reads, alignments, variants and GWAS</h3><p>FASTQ and Phred, quality control, align your own reads into a BAM, coordinates, VCF and variant interpretation, pharmacogenomics, GWAS tests.</p></a>
  <a class="bx-card" href="{{ "/session-3/" | relative_url }}"><div class="n">Session 3 · 180 min</div><h3>Expression and the epigenome</h3><p>RNA-seq from GEO, PCA and batch effects, DESeq2 and volcano plots, g:Profiler enrichment, DNA methylation arrays and MGMT.</p></a>
  <a class="bx-card" href="{{ "/session-4/" | relative_url }}"><div class="n">Session 4 · 180 min</div><h3>Cancer genomics, structure and AI</h3><p>maftools oncoplots and TMB, cBioPortal, AlphaFold DB from R, AlphaMissense on TP53, AlphaGenome and CellGemma demos, agent vs human.</p></a>
  <a class="bx-card" href="{{ "/films/" | relative_url }}"><div class="n">16 short films</div><h3>Explainers</h3><p>FASTQ, SAM/BAM, VCF, coordinates, GWAS, methylation, AlphaFold and more — five minutes each.</p></a>
  <a class="bx-card" href="{{ "/assets/slides/E2_biological_databases.pptx" | relative_url }}"><div class="n">Slides · PowerPoint</div><h3>Biological databases: a guided tour</h3><p>One gene, MLH1, through 12 databases (NCBI Gene, ClinVar, GEO, Ensembl, UniProt, AlphaFold DB…), with the key parts of each page boxed and explained.</p></a>
  <a class="bx-card" href="{{ "/capstone/" | relative_url }}"><div class="n">Assessment</div><h3>Capstone</h3><p>One reproducible report on a public cancer dataset, with a prompt log.</p></a>
</div>

## How every exercise works

1. **Film** — five minutes on the concept.
2. **Prompt** — copy the prompt into your AI assistant (ChatGPT, Claude, Copilot). Prompts name the packages and the objects so the AI does not guess.
3. **Predict** — before running, say what you expect to see.
4. **Run** — paste the code into the session notebook in RStudio.
5. **Check** — every block has a "Check yourself" box: a hand calculation, a web tool, or `str()`. If the AI was wrong, write it in your verification log.

Large language models write plausible Bioconductor code that often calls functions that do not exist or use outdated defaults. In a published benchmark of 296 Bioconductor tasks, the best model passed about 55%. The check step is the skill this course teaches.

<p class="bx-dim">Built on: the 2021 CCI bioinformatics talks, P.P. Sinha, <em>Bioinformatics with R Cookbook</em> (Packt, 2014), the Carpentries <em>bioc-intro</em> and <em>bioc-rnaseq</em> lessons, the Bioconductor workflows and the Harvard Chan Bioinformatics Core training. See <a href="{{ "/references/" | relative_url }}">references</a>.</p>
