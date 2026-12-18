---
layout: page
title: "References"
permalink: /references/
---
## Core text and earlier material
- Sinha PP. *Bioinformatics with R Cookbook*. Packt, 2014. ISBN 9781783283149. Chapters 1–4, 6 and 8 map to this course; microarray (ch. 5) and NGS (ch. 8) code predates current Bioconductor — use the course notebooks instead.
- CCI Bioinformatics talks 1 and 2 (2021, KHCC) — the R basics, survival, GRanges, GEO/DESeq2 and ShortRead material reused here.
- Akalin A. [*Computational Genomics with R*](https://compgenomr.github.io/book/) (free online book).

## Open lessons we build on
- The Carpentries Incubator: [bioc-intro](https://carpentries-incubator.github.io/bioc-intro/) and [bioc-rnaseq](https://carpentries-incubator.github.io/bioc-rnaseq/) (CC-BY 4.0).
- Bioconductor workflow [rnaseqGene](https://www.bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html); [maftools vignette](https://www.bioconductor.org/packages/release/bioc/vignettes/maftools/inst/doc/maftools.html); [DESeq2 vignette](https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).
- Harvard Chan Bioinformatics Core: [training hub](https://hbctraining.github.io/main/), [Intro to DGE](https://hbctraining.github.io/Intro-to-DGE/).
- [Galaxy Training Network — transcriptomics](https://training.galaxyproject.org/training-material/topics/transcriptomics/); [Data Carpentry genomics workshop](https://datacarpentry.github.io/genomics-workshop).
- [Carpentries live-coding guidance](https://preview.carpentries.org/instructor-training/17-live.html).

## File formats and specifications
- [SAM/BAM specification (hts-specs)](https://samtools.github.io/hts-specs/) — SAMv1, VCF v4.5, CRAM.
- [FASTQ format](https://en.wikipedia.org/wiki/FASTQ_format); [FastQC module help](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/).
- [GDC MAF format](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/); [UCSC coordinate FAQ](https://genome.ucsc.edu/FAQ/FAQtracks.html#tracks1).
- [GRCh38.p14 assembly](https://www.ncbi.nlm.nih.gov/grc/human/data?asm=GRCh38.p14); [GENCODE statistics](https://www.gencodegenes.org/human/stats.html).

## Cancer genomics
- [FDA approval of pembrolizumab for TMB-high tumours (2020)](https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-pembrolizumab-adults-and-children-tmb-h-solid-tumors).
- [PCAWG pan-cancer analysis of whole genomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025898).
- [cBioPortal](https://www.cbioportal.org); [COSMIC](https://cancer.sanger.ac.uk/cosmic).

## AI models
- AlphaFold DB: [database](https://alphafold.ebi.ac.uk); [2026 API changes](https://www.ebi.ac.uk/pdbe/news/breaking-changes-afdb-predictions-api); EMBL-EBI guides to [pLDDT](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/) and [PAE](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/pae-a-measure-of-global-confidence-in-alphafold-predictions); [AlphaFold Server](https://www.ebi.ac.uk/training/online/courses/alphafold/alphafold-3-and-alphafold-server/alphafold-server-your-gateway-to-alphafold-3).
- AlphaGenome: Avsec et al., [*Nature* 2026](https://www.nature.com/articles/s41586-025-10014-0); [tutorials](https://www.alphagenomedocs.com/tutorials/index.html); [terms of use](https://deepmind.google.com/science/alphagenome/terms).
- AlphaMissense in R: [AlphaMissenseR](https://bioconductor.org/packages/release/bioc/html/AlphaMissenseR.html).
- CellGemma: [model card](https://huggingface.co/google/cellgemma-e4b). C2S-Scale: [model card](https://huggingface.co/vandijklab/C2S-Scale-Gemma-2-27B), [Google blog on the silmitasertib hypothesis](https://blog.google/technology/ai/google-gemma-ai-cancer-therapy-discovery/).
- ESM: [Biohub/esm](https://github.com/Biohub/esm). Evo 2: [NVIDIA hosted model](https://build.nvidia.com/arc/evo2-40b).

## AI for code
- Piccolo et al., [LLMs solving introductory bioinformatics exercises](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10564134/).
- [K-Dense scientific-agent-skills](https://github.com/k-dense-ai/scientific-agent-skills).

## Videos for further watching
- Khan Academy — [Central dogma](https://www.youtube.com/watch?v=KIvBn6gfRgY) (4:22); yourgenome — [From DNA to protein](https://www.youtube.com/watch?v=gG7uCskUOrA) (2:42).
- Illumina — [SBS workflow](https://www.youtube.com/watch?v=fCd6B5HRaZ8) (5:13); PacBio — [HiFi sequencing](https://www.youtube.com/watch?v=F6J8P3IRRw4) (5:36); Oxford Nanopore — [How nanopore sequencing works](https://www.youtube.com/watch?v=VxGliKyYuFQ) (1:04); iBiology — [NGS overview, Eric Chow](https://www.youtube.com/watch?v=mI0Fo9kaWqo) (31:25).
- StatQuest — [RNA-seq](https://www.youtube.com/watch?v=tlf6wYJrwKY), [DESeq2 normalisation](https://www.youtube.com/watch?v=UFB993xufUU), [TPM/FPKM](https://www.youtube.com/watch?v=TTUrtCY2k-w), [FDR](https://www.youtube.com/watch?v=K8LQSvtjcEo), [Fisher's exact test](https://www.youtube.com/watch?v=udyAvvaMjfM).
- Biostatsquid — [Pathway enrichment](https://www.youtube.com/watch?v=H1cUs6pql9s), [GSEA](https://www.youtube.com/watch?v=egO7Lt92gDY).
- Khan Academy — [Tumour suppressors](https://www.youtube.com/watch?v=XhSsMjuzt9Y); NGS101 — [maftools oncoplots, TMB, signatures](https://www.youtube.com/watch?v=V7OfBTDa3BQ) (25:23).
