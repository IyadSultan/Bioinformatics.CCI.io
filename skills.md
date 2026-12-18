---
layout: page
title: "Agent skills — how experts write prompts"
permalink: /skills/
---
An **agent skill** is a folder of instructions (a `SKILL.md` plus references and scripts) that an AI agent such as Claude Code loads before a task. A good skill names the right package versions, the defaults that matter, the pitfalls and the data sources — exactly what a bare prompt lacks.

The course uses skills from the open [K-Dense scientific-agent-skills](https://github.com/k-dense-ai/scientific-agent-skills) library (MIT licence, 177 skills; copies of the ones we use are in [`assets/SKILLS/`]({{ "/assets/SKILLS/" | relative_url }}) with the [licence]({{ "/assets/SKILLS/LICENSE-K-Dense.md" | relative_url }})). They are written for Python; in this R course we use them in three ways.

## 1. Read them as model prompts
Open a `SKILL.md` and compare it with the prompt you typed in class. Notice what it specifies that you did not.

| Skill | Pairs with | What to look for |
|---|---|---|
| `genomic-coordinates` | Session 2 — coordinates | 0- vs 1-based conversions, chr-prefix and assembly mismatch checks |
| `pysam`, `biopython` | Session 2 — FASTQ/BAM | how SAM/BAM fields and FLAGs are handled in another language |
| `bulk-rnaseq` | Session 3 — RNA-seq | count validation before DESeq2; what inputs are acceptable |
| `pathway-enrichment` | Session 3 — enrichment | background sets, multiple testing, reporting |
| `alphagenome`, `esm` | Session 4 — AI models | access routes, licences, what the outputs mean |
| `gget`, `depmap` | Take-home | quick gene look-ups; cancer dependency data |

## 2. Agent vs human (Session 4 demo)
The instructor gives Claude Code, with a skill loaded, the same task the class did by hand. The class scores both answers: invented functions, wrong defaults, missing provenance, and whether the result matches the checked answer.

## 3. Write your own (optional)
Turn your best prompt from the course into a ten-line `SKILL.md` for one task you will repeat (for example: "DESeq2 on a GEO count matrix"). Include the package versions, the checks, and the traps you found.

These skills are community-written and have not been independently evaluated. Treat them as a method to compare against, not a source of truth.
