---
layout: page
title: "Capstone — one reproducible analysis"
permalink: /capstone/
---
**Due:** two weeks after Session 4. **Format:** one R Markdown (or Quarto) file plus its rendered HTML, and your verification log.

## The task
Pick one **public** cancer dataset (GEO, TCGA via maftools/TCGAmutations, cBioPortal, or a Bioconductor data package). Produce a short report that contains:

1. **A question** a clinician would care about, in one sentence.
2. **One quality step** — for example sample QC, PCA for batch effects, FASTQ quality, or β-value densities.
3. **One main analysis** — differential expression, a GWAS-style association, differential methylation, or a mutation landscape (oncoplot, TMB).
4. **One interpretation step** — enrichment with g:Profiler, or a Kaplan-Meier / Cox analysis linking the finding to outcome.
5. **Prompt log** — every prompt you used, what the AI got wrong, and how you verified the final code.
6. **Limitations** — three sentences on what your analysis cannot say about a patient.

## Marking (100)
| Part | Marks |
|---|---|
| Report renders from a clean R session with `sessionInfo()` at the end | 15 |
| Question and dataset choice are clear and appropriate | 10 |
| Quality step done and interpreted | 15 |
| Main analysis correct (design, thresholds, multiple testing) | 25 |
| Interpretation (enrichment or survival) correct and honest | 15 |
| Prompt and verification log — errors found and fixed | 15 |
| Limitations | 5 |

No patient-level data from KHCC or any other hospital may be used.
