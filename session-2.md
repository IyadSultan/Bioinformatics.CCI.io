---
layout: page
title: "Session 2 — Reads, alignments, variants and GWAS"
permalink: /session-2/
---

Today you follow DNA from the sequencer to a clinical decision. You will open a real FASTQ file, check and trim its reads, align them to a reference genome, read the alignments, intersect genomic intervals, filter a VCF, look up variants in ClinVar, and run the statistics behind a genome-wide association study (GWAS). Every step starts with a prompt to an AI assistant and ends with a check you can do yourself.

| Min | Block | Type |
|---|---|---|
| 0–10 | Review of logs from Session 1 | talk |
| 10–15 | E4 Sequencing technologies | film |
| 15–20 | E5 FASTQ and Phred | film |
| 20–25 | E6 FASTQ quality control | film |
| 25–50 | FASTQ QC and trimming with ShortRead | hands-on |
| 50–55 | E7 SAM/BAM | film |
| 55–80 | Align your own reads (Rbowtie, Rsamtools) | hands-on |
| 80–90 | Break | |
| 90–95 | E8 Coordinates | film |
| 95–100 | E16 Navigating the UCSC Genome Browser | film |
| 100–110 | GRanges, BED files, PMS2 challenge | hands-on |
| 110–115 | E9 VCF and variant interpretation | film |
| 115–130 | VariantAnnotation, ClinVar, pharmacogenomics | hands-on |
| 130–135 | E10 GWAS | film |
| 135–175 | GWAS tests | hands-on |
| 175–180 | Verification log | |

**Files:** [session-2.Rmd]({{ "/r/session-2.Rmd" | relative_url }}) (the notebook) · [data_s2.R]({{ "/r/data_s2.R" | relative_url }}) (run once before class: `Rscript r/data_s2.R` from the course folder; it downloads about 65 MB into `data/s2/` in under a minute).

**Packages:** ShortRead, Rbowtie, Rsamtools, GenomicAlignments, rtracklayer, GenomicRanges, VariantAnnotation, HardyWeinberg, snpStats, qqman, pasillaBamSubset, Rqc, httr2, dplyr, tidyr, ggplot2. Tested on R 4.6.0 / Bioconductor 3.23 (macOS); the whole notebook runs in about 35 seconds.

The first chunk of the notebook loads the packages and sets the file paths used below:

<details markdown="1"><summary>Reference code (tested)</summary>

```r
library(ShortRead)          # FASTQ reading, QC, trimming
library(Rbowtie)            # the bowtie aligner, inside R
library(Rsamtools)          # SAM -> BAM, index, scanBam
library(GenomicAlignments)  # readGAlignments, coverage
library(rtracklayer)        # import BED files
library(GenomicRanges)      # GRanges and overlaps
library(VariantAnnotation)  # VCF files
library(HardyWeinberg)      # HWE tests
library(snpStats)           # GWAS data and tests
library(qqman)              # Manhattan and QQ plots
library(ggplot2)
library(dplyr)

s2   <- file.path("../data", "s2")
work <- file.path(s2, "work")              # everything we create today goes here
dir.create(work, showWarnings = FALSE)
raw_r1 <- file.path(s2, "SRR15067740_1.fastq.gz")
raw_r2 <- file.path(s2, "SRR15067740_2.fastq.gz")
ref    <- file.path(s2, "NC_045512.2.fasta")
```
</details>

<div class="bx-block" id="b2-1"><span class="t">00–10 min</span> <span class="pill talk">Talk</span>
<h2>Review of logs</h2></div>

Two or three students read one line from their Session 1 verification log: the prompt, the AI error, and how they caught it. We list the error types on the board (invented function, wrong column name, wrong test). Keep the list; today adds new types.

<div class="bx-block" id="b2-2"><span class="t">10–25 min</span> <span class="pill film">Film</span>
<h2>From the sequencer to a FASTQ file</h2></div>

{% include film.html id="E4" %}
{% include film.html id="E5" %}
{% include film.html id="E6" %}

<div class="bx-block" id="b2-3"><span class="t">25–50 min</span> <span class="pill hands">Hands-on</span>
<h2>FASTQ quality control and trimming with ShortRead</h2></div>

A FASTQ file is the raw output of a sequencer: four lines per read (name, bases, a `+`, and one quality character per base). The quality character encodes a Phred score Q = −10·log10(P), where P is the chance the base is wrong; R reads it as the ASCII code minus 33. Before any clinical NGS panel is called, the lab checks these scores, cuts adapter sequence and removes poor reads, because errors in the reads become false variants later. Our file is the one used in 2021: **SRR15067740**, a SARS-CoV-2 sample sequenced on an Illumina MiniSeq (paired-end, 2 × 150). The old NCBI download link from 2021 no longer works, so `data_s2.R` takes the same run from the European Nucleotide Archive (ENA) and makes a 40,000-read-pair subsample.

**Try it in the browser first:** the [Phred quality converter]({{ "/assets/apps/phred-converter.html" | relative_url }}) opens with 1,000 real reads from this run. Click any base to see its quality character, Q score and error probability, look at quality along the read, and switch between Phred+33 and the older Phred+64 encoding. Files you open stay on your computer; nothing is uploaded. The sample file is here: [SRR15067740_R1_1000reads.fastq]({{ "/assets/data/fastq/SRR15067740_R1_1000reads.fastq" | relative_url }}) (360 KB, the first 1,000 read-1 records of the class subsample). Open it in a text editor too: four lines per read.

**A1. Count reads and look at one record**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using ShortRead, count the reads in ../data/s2/SRR15067740_1.fastq.gz with countFastq(), then read the 40,000-read subsample ../data/s2/s2_R1.fastq.gz with readFastq() and show the ID, sequence and quality string of the first read.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using ShortRead, count the reads in ../data/s2/SRR15067740_1.fastq.gz with countFastq(),
# then read the 40,000-read subsample ../data/s2/s2_R1.fastq.gz with readFastq() and show the
# ID, sequence and quality string of the first read.
countFastq(raw_r1)

fq <- readFastq(file.path(s2, "s2_R1.fastq.gz"))
fq
id(fq)[1]
sread(fq)[1]
quality(fq)[1]
```
</details>

<div class="bx-check" markdown="1">
`countFastq()` should report 400,776 reads in the raw R1 file. ENA's file report for SRR15067740 lists `read_count = 400776`: the two numbers must match.
</div>

**A2. Decode quality by hand**

The 2021 notebook taught that `I` means Q40. This MiniSeq run uses *binned* qualities: you will mostly see `F` (Q37), `A` (Q32), `/` (Q14) and `#` (Q2). That is normal for newer Illumina machines.

<div class="bx-prompt" markdown="1">
Prompt
```text
In R, convert the FASTQ quality characters "I", "F", "A", "/" and "#" to Phred scores (ASCII code minus 33) and to the probability that the base call is wrong (10^(-Q/10)). Then use ShortRead to get the numeric quality matrix of `fq` and plot the mean quality per cycle.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: In R, convert the FASTQ quality characters "I", "F", "A", "/" and "#" to Phred scores
# (ASCII code minus 33) and to the probability that the base call is wrong (10^(-Q/10)).
# Then use ShortRead to get the numeric quality matrix of `fq` and plot the mean quality per cycle.
qchar <- c("I", "F", "A", "/", "#")
Q <- sapply(qchar, utf8ToInt) - 33
data.frame(char = qchar, Q = Q, p_error = signif(10^(-Q / 10), 2))

# Which quality letters actually occur in this run?
sort(table(unlist(strsplit(as.character(quality(quality(fq))[1:2000]), ""))), decreasing = TRUE)

qm <- as(quality(fq), "matrix")            # reads x cycles, Phred numbers (NA past read end)
per_cycle <- data.frame(cycle = seq_len(ncol(qm)), mean_Q = colMeans(qm, na.rm = TRUE))
ggplot(per_cycle, aes(cycle, mean_Q)) +
  geom_line(colour = "#0B6E69") +
  geom_hline(yintercept = 30, linetype = 2) +
  labs(x = "Cycle (position in read)", y = "Mean Phred quality", title = "SRR15067740 read 1") +
  theme_classic()
```
</details>

<div class="bx-check" markdown="1">
Do one by hand: `F` is ASCII 70, so Q = 70 − 33 = 37 and P = 10^(−3.7) ≈ 0.0002, about 1 error in 5,000 bases. Compare with the table the code prints.
</div>

**A3. A modern QC report with fastp (Rfastp)** — what sequencing labs run today, on both reads at once.

**See the result first:** [the fastp report for this run (SRR15067740)]({{ "/assets/data/fastq/SRR15067740_fastp_report.html" | relative_url }}), exactly what the code below writes. Hover over the charts; scroll to the per-position quality, the adapter table and the insert-size histogram.

ShortRead also has `qa()` and `report()`, but its report text was written in 2009 for Illumina's Genome Analyzer (it talks about 300 tiles per lane and PhiX control lanes), so we use **fastp** instead, through the Bioconductor package Rfastp. It needs nothing outside R, reads read 1 and read 2 together, finds and cuts adapters by itself, filters bad reads, and writes one interactive HTML report.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using Rfastp, run rfastp() on the paired raw files raw_r1 and raw_r2 (SRR15067740, read 1 and read 2) with the output prefix ../data/s2/work/fastp. Print qcSummary(), draw curvePlot(), and tell me the detected adapters, the insert-size peak and how many reads passed the filters. Where is the HTML report?
```
</div>
<details markdown="1"><summary>Reference code (tested, about 5 seconds)</summary>

```r
# Prompt: Using Rfastp, run rfastp() on the paired raw files raw_r1 and raw_r2 (SRR15067740,
# read 1 and read 2) with the output prefix ../data/s2/work/fastp. Print qcSummary(), draw
# curvePlot(), and tell me the detected adapters, the insert-size peak and how many reads
# passed the filters. Where is the HTML report?
library(Rfastp)
fp <- rfastp(read1 = raw_r1, read2 = raw_r2, outputFastq = file.path(work, "fastp"), thread = 1)   # 1 thread = same numbers every run
qcSummary(fp)                                    # before vs after: reads, Q20/Q30 rates, length, GC
suppressWarnings(print(curvePlot(fp)))           # quality per position, read 1 and read 2
fp$adapter_cutting$read1_adapter_sequence        # found without being told the kit
fp$insert_size$peak                              # typical fragment length (estimated from a sample of pairs)
fp$filtering_result$passed_filter_reads
report_html <- file.path(work, "fastp.html")     # the full interactive report
if (interactive()) browseURL(report_html)
```
</details>

<div class="bx-check" markdown="1">
**Check yourself**

Open `../data/s2/work/fastp.html` (from the `r/` folder; it is `data/s2/work/fastp.html` in the course folder). You should see 801,552 reads before filtering (400,776 pairs, the same number `countFastq()` gave for read 1), 92.0% of bases at Q30 or above, and 98.6% of reads passing. fastp found the **Nextera adapter** `CTGTCTCTTATACACATCT…` without being told the kit. The insert size (the length of the DNA fragment between the adapters) peaks broadly at about **75–90 bases**; fastp estimates it from a sample of read pairs, so the exact peak moves a little with the number of threads. Either way, most virus fragments are shorter than the 150-base reads, so the sequencer reads past the fragment into the adapter. That is why 440,535 reads had adapter cut and the mean read length falls from 148 to 118. In A5 you trim read 1 by hand with ShortRead: compare your result with fastp's.
</div>

**A4. Subsample with `FastqSampler`** — real files have millions of reads; you test your code on a random sample.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using ShortRead, draw a random sample of 40,000 reads from ../data/s2/SRR15067740_1.fastq.gz with FastqSampler() and yield(), with set.seed(123). Report the number of reads and the read-width table.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using ShortRead, draw a random sample of 40,000 reads from ../data/s2/SRR15067740_1.fastq.gz
# with FastqSampler() and yield(), with set.seed(123). Report the number of reads and the read-width table.
set.seed(123)
sampler <- FastqSampler(raw_r1, n = 40000)
fq_sample <- yield(sampler)
close(sampler)
length(fq_sample)
head(sort(table(width(fq_sample)), decreasing = TRUE), 3)
```
</details>

**A5. Clean and trim — the adapter trap**

This library was made with Nextera, whose adapter starts with `CTGTCTCTTATACACATCT`. When a DNA fragment is shorter than 150 bases, the sequencer reads through it into the adapter. Almost half the reads here (18,560 of 40,000) contain the adapter.

**What the AI usually gets wrong:** asked to "remove the adapter", assistants reach for `trimLRPatterns()`. That function only trims an adapter that touches the *end* of the read; here the adapter sits in the middle with more sequence after it. The code runs without error and looks right. You only catch it by counting reads that still contain the adapter: 18,250 after the AI version, 0 after the correct one.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using ShortRead and Biostrings, remove the Nextera adapter CTGTCTCTTATACACATCT from the reads in `fq`. How many reads contain the adapter before and after trimming?
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using ShortRead and Biostrings, remove the Nextera adapter CTGTCTCTTATACACATCT from the
# reads in `fq`. How many reads contain the adapter before and after trimming?
adapter <- "CTGTCTCTTATACACATCT"
has_adapter <- function(x) sum(vcountPattern(adapter, sread(x), max.mismatch = 1) > 0)
has_adapter(fq)

# What an AI assistant usually writes: trimLRPatterns() only trims an adapter that touches the
# 3' END of the read. When the DNA fragment is shorter than the read, the adapter sits in the middle.
fq_ai <- trimLRPatterns(Rpattern = adapter, subject = fq, max.Rmismatch = 0.1)
has_adapter(fq_ai)      # still thousands: the check catches the error
```
</details>

<div class="bx-prompt" markdown="1">
Prompt
```text
For a ShortRead object `fq`, cut every read just before the first match of the adapter (vmatchPattern, max.mismatch = 1), then trim partial adapters at the 3' end with trimLRPatterns, trim low-quality ends (quality <= "5", i.e. Q20) with trimEnds, remove reads with N using clean(), keep reads of at least 30 bases, and write the result to ../data/s2/work/trimmed_R1.fastq.gz.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: For a ShortRead object `fq`, cut every read just before the first match of the adapter
# (vmatchPattern, max.mismatch = 1), then trim partial adapters at the 3' end with trimLRPatterns,
# trim low-quality ends (quality <= "5", i.e. Q20) with trimEnds, remove reads with N using clean(),
# keep reads of at least 30 bases, and write the result to ../data/s2/work/trimmed_R1.fastq.gz.
cut_adapter <- function(x) {
  hits  <- vmatchPattern(adapter, sread(x), max.mismatch = 1)
  first <- vapply(startIndex(hits), function(s) if (is.null(s)) NA_integer_ else min(s), 1L)
  keep  <- ifelse(is.na(first), width(x), pmax(first - 1L, 0L))
  narrow(x, start = 1, end = keep)
}
fq_trim <- cut_adapter(fq)
fq_trim <- trimLRPatterns(Rpattern = adapter, subject = fq_trim, max.Rmismatch = 0.1)
fq_trim <- trimEnds(fq_trim, "5")
fq_trim <- clean(fq_trim)
fq_trim <- fq_trim[width(fq_trim) >= 30]

c(before = length(fq), after = length(fq_trim))
has_adapter(fq_trim)
summary(width(fq_trim))

trimmed_r1 <- file.path(work, "trimmed_R1.fastq.gz")
if (file.exists(trimmed_r1)) file.remove(trimmed_r1)
writeFastq(fq_trim, trimmed_r1, compress = TRUE)
```
</details>

<div class="bx-check" markdown="1">
After trimming, `has_adapter(fq_trim)` must be 0 and no read is shorter than 30 bases. In the next block you will see the payoff: the share of reads that align rises from about 45% (raw) to about 97% (trimmed).
</div>

**A6. Rqc (optional)** — a second QC package. On R 4.6/macOS `rqcQA()` crashed R without an error message on our SARS-CoV-2 file (it works on the small files that ship with ShortRead), so we run it there. ShortRead's `qa()` remains the main QC tool for this course.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using Rqc, run rqcQA() (workers = 1) on the two small paired FASTQ files that ship with ShortRead in extdata/E-MTAB-1147, then draw rqcCycleQualityBoxPlot and rqcCycleBaseCallsLinePlot.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using Rqc, run rqcQA() (workers = 1) on the two small paired FASTQ files that ship with
# ShortRead in extdata/E-MTAB-1147, then draw rqcCycleQualityBoxPlot and rqcCycleBaseCallsLinePlot.
# Note: on R 4.6 / macOS, rqcQA() crashed R (no error message) on our SARS-CoV-2 FASTQ, so we use
# the bundled files here. If R restarts during Rqc, this is why: skip this chunk.
library(Rqc)
rqc_files <- dir(system.file("extdata", "E-MTAB-1147", package = "ShortRead"), "fastq.gz", full.names = TRUE)
qa_rqc <- rqcQA(rqc_files, workers = 1)
rqcCycleQualityBoxPlot(qa_rqc)
rqcCycleBaseCallsLinePlot(qa_rqc)
```
</details>

<div class="bx-block" id="b2-4"><span class="t">50–55 min</span> <span class="pill film">Film</span>
<h2>Inside a SAM/BAM file</h2></div>

{% include film.html id="E7" %}

<div class="bx-block" id="b2-5"><span class="t">55–80 min</span> <span class="pill hands">Hands-on</span>
<h2>Align your own reads</h2></div>

Alignment finds where each read came from in the reference genome. The aligner first builds an index of the reference (a compressed lookup table), then places each read and writes one line per read in a SAM file. The FLAG column tells you if the read mapped and on which strand, the CIGAR string tells you how it matched (M = aligned bases, I/D = insertion/deletion, S = soft clip, N = skipped intron), and MAPQ tells you how sure the aligner is that the read belongs there. In a hereditary cancer panel this matters: *PMS2* (Lynch syndrome) has a near-identical pseudogene, *PMS2CL*, so many reads get MAPQ near 0 and variants there need a second method. We use bowtie (through Rbowtie) on the 29,903-base SARS-CoV-2 reference NC_045512.2, which takes seconds.

**B1. Build the index and align**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using Rbowtie, build a bowtie index of ../data/s2/NC_045512.2.fasta in ../data/s2/work/index with bowtie_build(), then align (a) the raw subsample ../data/s2/s2_R1.fastq.gz and (b) ../data/s2/work/trimmed_R1.fastq.gz as single-end reads with bowtie(sam = TRUE, best = TRUE). Print bowtie's alignment summary for both.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using Rbowtie, build a bowtie index of ../data/s2/NC_045512.2.fasta in ../data/s2/work/index
# with bowtie_build(), then align (a) the raw subsample ../data/s2/s2_R1.fastq.gz and
# (b) ../data/s2/work/trimmed_R1.fastq.gz as single-end reads with bowtie(sam = TRUE, best = TRUE).
# Print bowtie's alignment summary for both.
idx_dir <- file.path(work, "index")
invisible(bowtie_build(references = ref, outdir = idx_dir, prefix = "sars2", force = TRUE))
idx <- file.path(idx_dir, "sars2")

sam_raw  <- file.path(work, "raw.sam")
sam_trim <- file.path(work, "trimmed.sam")
log_raw  <- bowtie(sequences = file.path(s2, "s2_R1.fastq.gz"), index = idx, outfile = sam_raw,
                   sam = TRUE, best = TRUE, force = TRUE)
log_trim <- bowtie(sequences = trimmed_r1, index = idx, outfile = sam_trim,
                   sam = TRUE, best = TRUE, force = TRUE)
# bowtie writes its summary to the console; capture it with system2 for the notebook
align_rate <- function(fastq) {
  out <- system2(file.path(system.file(package = "Rbowtie"), "bowtie"),
                 c("-x", shQuote(idx), shQuote(fastq), "--best", "-p", "2"), stdout = FALSE, stderr = TRUE)
  grep("at least one", out, value = TRUE)
}
c(raw = align_rate(file.path(s2, "s2_R1.fastq.gz")), trimmed = align_rate(trimmed_r1))
strtrim(readLines(sam_trim, n = 6), 90)
```
</details>

<div class="bx-check" markdown="1">
Look at line 4 of the SAM file: the 11 fixed columns are QNAME, FLAG, RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ, QUAL. The CIGAR length (e.g. `92M`) must equal the length of SEQ in that line.
</div>

**B2. SAM → BAM → index → `scanBam`**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using Rsamtools, convert ../data/s2/work/trimmed.sam to a sorted, indexed BAM with asBam(), then scanBam() the fields flag, strand, pos, cigar, mapq. Show a FLAG table, the top 5 CIGAR strings and a MAPQ table. Decode the FLAG values with bamFlagAsBitMatrix().
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using Rsamtools, convert ../data/s2/work/trimmed.sam to a sorted, indexed BAM with asBam(),
# then scanBam() the fields flag, strand, pos, cigar, mapq. Show a FLAG table, the top 5 CIGAR strings
# and a MAPQ table. Decode the FLAG values with bamFlagAsBitMatrix().
bam <- asBam(sam_trim, destination = file.path(work, "trimmed"), overwrite = TRUE, indexDestination = TRUE)
bam
file.exists(paste0(bam, ".bai"))

aln <- scanBam(bam, param = ScanBamParam(what = c("flag", "strand", "pos", "cigar", "mapq")))[[1]]
table(aln$flag)
bamFlagAsBitMatrix(as.integer(names(table(aln$flag))))[, c("isUnmappedQuery", "isMinusStrand")]
head(sort(table(aln$cigar), decreasing = TRUE), 5)
table(aln$mapq, useNA = "ifany")
```
</details>

Two surprises, both caused by the aligner rather than by the data. Bowtie 1 does not open gaps, so every CIGAR is just `<n>M`; and it writes MAPQ 255 ("not available") for every aligned read, so a MAPQ plot is a single bar. An AI assistant will happily draw that plot and explain it as "all reads map with high confidence". That explanation is wrong. B5 shows a file from an aligner that does report gaps and MAPQ.

**B3. Coverage along the genome**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using GenomicAlignments, read ../data/s2/work/trimmed.bam with readGAlignments(), compute per-base coverage with coverage(), and plot it along the SARS-CoV-2 genome (log10 y axis) with ggplot2. Shade the spike (S, 21563-25384) and nucleocapsid (N, 28274-29533) genes. Report the mean depth and the percentage of bases with coverage >= 10.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using GenomicAlignments, read ../data/s2/work/trimmed.bam with readGAlignments(), compute
# per-base coverage with coverage(), and plot it along the SARS-CoV-2 genome (log10 y axis) with ggplot2.
# Shade the spike (S, 21563-25384) and nucleocapsid (N, 28274-29533) genes. Report the mean depth and
# the percentage of bases with coverage >= 10.
ga  <- readGAlignments(bam)
cov <- as.numeric(coverage(ga)[["NC_045512.2"]])
length(cov)
c(mean_depth = round(mean(cov), 1), pct_ge10 = round(100 * mean(cov >= 10), 1))

genes <- data.frame(gene = c("S", "N"), start = c(21563, 28274), end = c(25384, 29533))
ggplot(data.frame(pos = seq_along(cov), depth = cov + 1), aes(pos, depth)) +
  geom_rect(data = genes, aes(xmin = start, xmax = end, ymin = 1, ymax = Inf),
            inherit.aes = FALSE, fill = "#FCE4EC") +
  geom_text(data = genes, aes(x = (start + end) / 2, y = max(cov) * 2, label = gene), inherit.aes = FALSE) +
  geom_line(colour = "#0B6E69", linewidth = 0.3) +
  scale_y_log10() +
  labs(x = "Position in NC_045512.2 (bp)", y = "Depth + 1 (log scale)",
       title = "Coverage of 40,000 trimmed reads") +
  theme_classic()
```
</details>

<div class="bx-check" markdown="1">
Mean depth by hand: total aligned bases ÷ genome length. Run `sum(width(ga)) / 29903`; it must equal the `mean_depth` printed (about 153×).
</div>

**B4. Paired-end reads: FLAG 99/147**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using Rbowtie, align ../data/s2/s2_R1.fastq.gz and ../data/s2/s2_R2.fastq.gz as a pair (type = "paired", X = 1000) against the same index, convert to BAM with Rsamtools, and show the FLAG table. Decode 99, 147, 83, 163, 77 and 141 into their bits with bamFlagAsBitMatrix().
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using Rbowtie, align ../data/s2/s2_R1.fastq.gz and ../data/s2/s2_R2.fastq.gz as a pair
# (type = "paired", X = 1000) against the same index, convert to BAM with Rsamtools, and show the FLAG
# table. Decode 99, 147, 83, 163, 77 and 141 into their bits with bamFlagAsBitMatrix().
sam_pe <- file.path(work, "paired.sam")
invisible(bowtie(sequences = list(file.path(s2, "s2_R1.fastq.gz"), file.path(s2, "s2_R2.fastq.gz")),
                 index = idx, type = "paired", outfile = sam_pe, sam = TRUE, best = TRUE, X = 1000, force = TRUE))
bam_pe <- asBam(sam_pe, destination = file.path(work, "paired"), overwrite = TRUE)
pe <- scanBam(bam_pe, param = ScanBamParam(what = "flag"))[[1]]
sort(table(pe$flag), decreasing = TRUE)
bits <- bamFlagAsBitMatrix(c(99L, 147L, 83L, 163L, 77L, 141L))
rownames(bits) <- c(99, 147, 83, 163, 77, 141)
bits[, c("isPaired", "isProperPair", "isUnmappedQuery", "hasUnmappedMate",
         "isMinusStrand", "isMateMinusStrand", "isFirstMateRead", "isSecondMateRead")]
```
</details>

99 = 1 + 2 + 32 + 64: paired, proper pair, mate on the minus strand, first in pair. Its partner is 147 = 1 + 2 + 16 + 128. Only about 41% of pairs align as proper pairs here, against 97% single-end, because many fragments are shorter than the read and bowtie 1 rejects mates that overlap past each other. That is why the main exercise uses read 1 alone.

**B5. Backup data: pasillaBamSubset** — if the alignment above fails on your laptop, use this small fly RNA-seq BAM that installs with the package.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using pasillaBamSubset and Rsamtools, scanBam the paired-end file untreated3_chr4() for flag, cigar and mapq. Show the top FLAG values, the top CIGAR strings and a MAPQ table. Which CIGAR operation tells you the read spans an intron?
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using pasillaBamSubset and Rsamtools, scanBam the paired-end file untreated3_chr4() for flag,
# cigar and mapq. Show the top FLAG values, the top CIGAR strings and a MAPQ table.
# Which CIGAR operation tells you the read spans an intron?
library(pasillaBamSubset)
pb <- scanBam(untreated3_chr4(), param = ScanBamParam(what = c("flag", "cigar", "mapq")))[[1]]
head(sort(table(pb$flag), decreasing = TRUE), 6)
head(sort(table(pb$cigar), decreasing = TRUE), 6)
sum(grepl("N", pb$cigar))            # reads that span an intron
table(pb$mapq, useNA = "ifany")
```
</details>

<div class="bx-check" markdown="1">
Find a CIGAR like `28M61N9M`: 28 aligned bases, a 61-base intron skipped, then 9 bases. 28 + 9 = 37, the read length shown by the most common CIGAR (`37M`).
</div>

**IGV demo (instructor, 3 min).** Get [IGV desktop](https://igv.org/download/html/download.html), or use [IGV-Web](https://igv.org/app/) in the browser with no install (*Genome → Local File*, then *Tracks → Local File*, choosing the `.bam` and `.bai` together). Open IGV desktop → *Genomes → Load Genome from File* → `data/s2/NC_045512.2.fasta`; *File → Load from File* → `data/s2/work/trimmed.bam` (the `.bai` must sit next to it). Zoom to the S gene (21,563–25,384), show the coverage track, coloured mismatches where this virus differs from the Wuhan reference, and reads on each strand. No code for students.

<div class="bx-block" id="b2-6"><span class="t">80–90 min</span> <span class="pill talk">Break</span>
<h2>Break</h2></div>

<div class="bx-block" id="b2-7"><span class="t">90–100 min</span> <span class="pill film">Film</span>
<h2>Reference genomes and coordinates; the UCSC Genome Browser</h2></div>

{% include film.html id="E8" %}

{% include film.html id="E16" %}

E16 walks through the PMS2 region you are about to analyse: the same tracks and the Table Browser export that produced the BED files in `data/s2/`. Screens in E16 are from the UCSC Genome Browser (Kent WJ et al., Genome Res 2002; genome.ucsc.edu), shown for teaching. Open [genome.ucsc.edu](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg19&position=chr7:6010556-6048680) beside it and follow along.

<div class="bx-block" id="b2-8"><span class="t">100–110 min</span> <span class="pill hands">Hands-on</span>
<h2>Genomic ranges, BED files and the PMS2 challenge</h2></div>

A genomic interval is a chromosome, a start, an end and a strand. BED files store the start **0-based** (the first base of a chromosome is 0) and the end exclusive; VCF, GTF, SAM and R's GRanges are **1-based** with both ends included. `rtracklayer::import()` adds 1 for you. If you build ranges by hand from a BED file and forget it, every SNP moves one base and has width 2, and a variant at a splice site can be reported on the wrong side of the exon boundary. The four BED files in `data/s2/` were exported from the UCSC Genome Browser (hg19, chr7:6,010,556–6,048,680) through its REST API: RefSeq transcripts of *PMS2*, ENCODE transcription-factor (TF) ChIP-seq clusters, ENCODE DNase hypersensitive sites, and common dbSNP 153 variants. This replaces the 2021 manual Table Browser export; the content is the same.

**C1. Import a BED file; the off-by-one exercise**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using rtracklayer and GenomicRanges, import ../data/s2/PMS2.bed into a GRanges object `gr`. Show seqnames, start, end, width and strand of the first range, and compare start(gr)[1] with the second column of the raw BED line.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using rtracklayer and GenomicRanges, import ../data/s2/PMS2.bed into a GRanges object `gr`.
# Show seqnames, start, end, width and strand of the first range, and compare start(gr)[1]
# with the second column of the raw BED line.
gr <- import(file.path(s2, "PMS2.bed"))
gr[1:3]
length(gr)
readLines(file.path(s2, "PMS2.bed"), n = 1)       # BED: 0-based start, half-open
start(gr)[1]                                       # GRanges: 1-based, closed
```
</details>

<div class="bx-prompt" markdown="1">
Prompt
```text
The SNP rs111584000 is on line 1 of ../data/s2/PMS2_SNP.bed. Build a GRanges for it by hand (a) copying the BED start as is and (b) adding 1 to the BED start. Which one has width 1, and which one matches import()?
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: The SNP rs111584000 is on line 1 of ../data/s2/PMS2_SNP.bed. Build a GRanges for it by hand
# (a) copying the BED start as is and (b) adding 1 to the BED start. Which one has width 1, and which one
# matches import()?
snp_line <- strsplit(readLines(file.path(s2, "PMS2_SNP.bed"), n = 1), "\t")[[1]]
snp_line
wrong <- GRanges("chr7", IRanges(start = as.integer(snp_line[2]),     end = as.integer(snp_line[3])))
right <- GRanges("chr7", IRanges(start = as.integer(snp_line[2]) + 1, end = as.integer(snp_line[3])))
c(width_wrong = width(wrong), width_right = width(right))
gr_SNP <- import(file.path(s2, "PMS2_SNP.bed"))
gr_SNP[1]
```
</details>

<div class="bx-check" markdown="1">
A SNP is one base, so its width must be 1. Open the UCSC Genome Browser (hg19), paste `rs111584000`, and confirm the position shown is the GRanges start (6,011,922), not the BED number (6,011,921).
</div>

**C2. Intra-range, inter-range and nearest methods**

Intra-range methods act on each range alone (`shift`, `flank`, `promoters`, `resize`); inter-range methods act on the set (`reduce`, `range`, `gaps`, `disjoin`); nearest methods compare two sets (`nearest`, `distanceToNearest`, `precede`, `follow`). *PMS2* is on the minus strand, so "upstream" is to the right: check that `promoters()` returns a window that extends *beyond* the gene end (6,048,680), not below the gene start.

<div class="bx-prompt" markdown="1">
Prompt
```text
With GenomicRanges on `gr` (PMS2 transcripts), show reduce(gr), range(gr), promoters(gr[1]) with 2,000 bp upstream and 200 downstream, flank(gr[1], 2000) and shift(gr[1], 1000). Import ../data/s2/PMS2_TF.bed as gr_TF and report, for the first 5 SNPs, the nearest TF site and the distance.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: With GenomicRanges on `gr` (PMS2 transcripts), show reduce(gr), range(gr), promoters(gr[1])
# with 2,000 bp upstream and 200 downstream, flank(gr[1], 2000) and shift(gr[1], 1000).
# Import ../data/s2/PMS2_TF.bed as gr_TF and report, for the first 5 SNPs, the nearest TF site and the distance.
reduce(gr)                      # 61 transcripts collapse into one locus
range(gr)
promoters(gr[1], upstream = 2000, downstream = 200)   # minus strand: "upstream" is to the right
flank(gr[1], 2000)
shift(gr[1], 1000)

gr_TF <- import(file.path(s2, "PMS2_TF.bed"))
length(gr_TF)
head(sort(table(gr_TF$name), decreasing = TRUE))
d <- distanceToNearest(gr_SNP[1:5], gr_TF)
data.frame(snp = gr_SNP$name[queryHits(d)], nearest_TF = gr_TF$name[subjectHits(d)],
           distance_bp = mcols(d)$distance)
```
</details>

**C3. Challenge (2021 Talk 2): how many common SNPs in the *PMS2* region sit inside a TF binding site?**

Try it yourself first (one line of code), then compare.

**What the AI usually gets wrong:** `length(findOverlaps(gr_SNP, gr_TF))` returns 227. That counts SNP–TF *pairs*; one SNP inside a promoter can overlap 40 TF clusters. The answer to the question is the number of distinct SNPs: 30.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using GenomicRanges, count how many SNPs in gr_SNP (../data/s2/PMS2_SNP.bed) overlap at least one transcription-factor binding site in gr_TF (../data/s2/PMS2_TF.bed). Then list the SNPs and the TFs they hit.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using GenomicRanges, count how many SNPs in gr_SNP (../data/s2/PMS2_SNP.bed) overlap at least one
# transcription-factor binding site in gr_TF (../data/s2/PMS2_TF.bed). Then list the SNPs and the TFs they hit.
hits <- findOverlaps(gr_SNP, gr_TF)
length(hits)                              # number of SNP-TF PAIRS (the usual AI answer)
length(unique(queryHits(hits)))           # number of SNPs: the answer to the question
sum(overlapsAny(gr_SNP, gr_TF))           # same answer, one line
snp_tf <- data.frame(snp = gr_SNP$name[queryHits(hits)], tf = gr_TF$name[subjectHits(hits)])
snp_tf %>% group_by(snp) %>% summarise(n_TF = n(), TFs = paste(unique(tf), collapse = ",")) %>%
  arrange(desc(n_TF)) %>% head(8)

# Extra: TF sites that are also in open chromatin (DNase hypersensitive sites)
gr_DNAse <- import(file.path(s2, "PMS2_DNAse.bed"))
sum(overlapsAny(gr_TF, gr_DNAse))
```
</details>

<div class="bx-check" markdown="1">
Open rs3735295 in the UCSC browser with the "Txn Factor ChIP" track on: it should sit in the dense TF cluster at the *PMS2* promoter. Then check `sum(overlapsAny(gr_SNP, gr_TF)) <= length(gr_SNP)` — a count of SNPs can never exceed the number of SNPs (201).
</div>

<div class="bx-block" id="b2-9"><span class="t">110–115 min</span> <span class="pill film">Film</span>
<h2>VCF and clinical variant interpretation</h2></div>

{% include film.html id="E9" %}

<div class="bx-block" id="b2-10"><span class="t">115–130 min</span> <span class="pill hands">Hands-on</span>
<h2>VCF files, ClinVar and pharmacogenomics</h2></div>

A VCF has eight fixed columns (CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO), then a FORMAT column and one column per sample. GT is the genotype: `0` is the reference allele, `1` the first ALT, `2` the second ALT; `/` means unphased and `|` means phased (we know which parental chromosome each allele is on). A germline VCF from a hereditary panel has genotypes of 0/1 or 1/1; a somatic tumour VCF is better read through the variant allele fraction, because tumour purity and copy number make 0/1 meaningless. ClinVar is where labs deposit their classifications (pathogenic, likely pathogenic, VUS, benign, drug response) with a review status. We use two example files that ship with VariantAnnotation: `chr22.vcf.gz` (1000 Genomes, 5 people, 10,376 variants) and `ex2.vcf` (the 5-line example from the VCF specification).

**D1. Count SNVs and indels**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using VariantAnnotation, read the 1000 Genomes example file chr22.vcf.gz shipped in the package's extdata (genome "hg19"). Report the number of variants and samples, the FILTER table, and how many variants are SNVs and how many are indels (isSNV, isIndel).
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using VariantAnnotation, read the 1000 Genomes example file chr22.vcf.gz shipped in the
# package's extdata (genome "hg19"). Report the number of variants and samples, the FILTER table,
# and how many variants are SNVs and how many are indels (isSNV, isIndel).
vcf_file <- system.file("extdata", "chr22.vcf.gz", package = "VariantAnnotation")
vcf <- readVcf(vcf_file, "hg19")
dim(vcf)                                   # variants x samples
table(rowRanges(vcf)$FILTER)
c(SNV = sum(isSNV(vcf)), indel = sum(isIndel(vcf)), other = sum(!isSNV(vcf) & !isIndel(vcf)))
table(info(vcf)$VT)                        # the file's own label, for comparison
```
</details>

<div class="bx-check" markdown="1">
The file labels its own variants in INFO/VT: 9,969 SNP, 404 INDEL, 3 SV. `isSNV()` agrees on 9,969; `isIndel()` gives 406 because it also counts 2 of the structural variants as indels. Two methods, two definitions — say which one you used.
</div>

**D2. Filter on depth and PASS; read genotypes**

<div class="bx-prompt" markdown="1">
Prompt
```text
Using VariantAnnotation, read ex2.vcf from the package extdata. Show CHROM, POS, REF, ALT, QUAL, FILTER and INFO/DP for every variant, keep variants with FILTER == "PASS" and DP >= 10, and show the GT matrix for the kept variants. Explain 0|1, 1/1 and 1|2.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using VariantAnnotation, read ex2.vcf from the package extdata. Show CHROM, POS, REF, ALT,
# QUAL, FILTER and INFO/DP for every variant, keep variants with FILTER == "PASS" and DP >= 10,
# and show the GT matrix for the kept variants. Explain 0|1, 1/1 and 1|2.
v2 <- readVcf(system.file("extdata", "ex2.vcf", package = "VariantAnnotation"), "hg19")
data.frame(chrom = as.character(seqnames(v2)), pos = start(v2), ref = as.character(ref(v2)),
           alt = sapply(alt(v2), function(a) paste(as.character(a), collapse = ",")),
           qual = qual(v2), filter = rowRanges(v2)$FILTER, DP = info(v2)$DP, row.names = names(v2))
keep <- rowRanges(v2)$FILTER == "PASS" & info(v2)$DP >= 10
geno(v2)$GT[keep, ]
```
</details>

<div class="bx-check" markdown="1">
Read the raw file: `readLines(system.file("extdata", "ex2.vcf", package = "VariantAnnotation"))`. Of the 5 variants, `20:17330` fails (`q10`) and `microsat1` has DP 9, so 3 remain. `1|2` in NA00001 at rs6040355 means one copy of G and one copy of T, neither the reference A.
</div>

**D3. Three variants in ClinVar**

| rsID | Gene | Why it matters | ClinVar |
|---|---|---|---|
| rs3918290 | *DPYD* c.1905+1G>A (*2A) | fluoropyrimidine toxicity | [link](https://www.ncbi.nlm.nih.gov/clinvar/?term=rs3918290) |
| rs28934578 | *TP53* c.524G>A (p.R175H) | Li-Fraumeni; common somatic hotspot | [link](https://www.ncbi.nlm.nih.gov/clinvar/?term=rs28934578) |
| rs116855232 | *NUDT15* c.415C>T (p.R139C) | thiopurine toxicity, frequent in East Asian and Hispanic patients | [link](https://www.ncbi.nlm.nih.gov/clinvar/?term=rs116855232) |

Look them up in the browser first. The optional code does the same through the NCBI E-utilities (no key needed; the code waits between calls to respect NCBI's limit of 3 requests per second). It needs internet; offline it prints a message and continues.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using httr2 and the NCBI E-utilities (no API key), search ClinVar for rs3918290, rs28934578 and rs116855232 with esearch, then call esummary on the IDs and return a table of title, germline classification and review status.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using httr2 and the NCBI E-utilities (no API key), search ClinVar for rs3918290, rs28934578
# and rs116855232 with esearch, then call esummary on the IDs and return a table of title,
# germline classification and review status.
library(httr2)
eutils <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
clinvar_lookup <- function(rs) {
  ids <- request(paste0(eutils, "esearch.fcgi")) |>
    req_url_query(db = "clinvar", term = rs, retmode = "json") |>
    req_retry(max_tries = 3) |> req_timeout(20) |>  # NCBI sometimes fails for a moment: retry
    req_perform() |> resp_body_json()
  ids <- unlist(ids$esearchresult$idlist)
  Sys.sleep(0.4)                                   # stay under 3 requests per second
  sm <- request(paste0(eutils, "esummary.fcgi")) |>
    req_url_query(db = "clinvar", id = paste(ids, collapse = ","), retmode = "json") |>
    req_retry(max_tries = 3) |> req_timeout(20) |>
    req_perform() |> resp_body_json()
  do.call(rbind, lapply(sm$result$uids, function(u) {
    r <- sm$result[[u]]
    data.frame(rs = rs, clinvar_id = u, title = r$title,
               classification = r$germline_classification$description,
               review = r$germline_classification$review_status)
  }))
}
clinvar_tab <- tryCatch(
  do.call(rbind, lapply(c("rs3918290", "rs28934578", "rs116855232"), clinvar_lookup)),
  error = function(e) {
    message("ClinVar not reachable, so using the offline copy made by data_s2.R: ", conditionMessage(e))
    readRDS(file.path(s2, "clinvar_s2.rds"))   # same table, saved on the date in attr(, "date")
  })
clinvar_tab
```
</details>

<div class="bx-check" markdown="1">
One rsID can carry more than one allele. rs3918290 returns two ClinVar records (c.1905+1G>A "drug response" and c.1905+1G>C "pathogenic"), and rs28934578 returns R175H and R175L. Always match on the HGVS change, not on the rsID alone. The web page and the table must show the same classification and review status.
</div>

**D4. Pharmacogenomics mini-case (made-up patients)**

Two drug families in daily oncology use have germline tests with CPIC guidelines. Thiopurines (mercaptopurine in ALL maintenance): *TPMT* and *NUDT15* loss-of-function alleles cause severe myelosuppression at standard doses ([CPIC thiopurines](https://cpicpgx.org/guidelines/guideline-for-thiopurines-and-tpmt/)). Fluoropyrimidines (5-FU, capecitabine): *DPYD* variants reduce clearance; CPIC translates the genotype into an activity score (AS) and recommends a 50% starting dose for AS 1–1.5 and avoiding the drug at AS 0 ([CPIC fluoropyrimidines](https://cpicpgx.org/guidelines/guideline-for-fluoropyrimidines-and-dpyd/)). The table below is made up for teaching, and the lookup table is a simplified extract: the dosing text must always be checked against the current CPIC guideline before any clinical use.

<div class="bx-prompt" markdown="1">
Prompt
```text
Data frame `pts` has made-up patients with TPMT, NUDT15 and DPYD diplotypes. Join it to a small lookup table that maps each diplotype to a CPIC phenotype, then print, per patient, the thiopurine (mercaptopurine) and fluoropyrimidine (5-FU/capecitabine) starting-dose message.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Data frame `pts` has made-up patients with TPMT, NUDT15 and DPYD diplotypes.
# Join it to a small lookup table that maps each diplotype to a CPIC phenotype, then print, per patient,
# the thiopurine (mercaptopurine) and fluoropyrimidine (5-FU/capecitabine) starting-dose message.
pts <- data.frame(
  patient = c("P1", "P2", "P3", "P4"),
  drug    = c("mercaptopurine", "mercaptopurine", "capecitabine", "capecitabine"),
  TPMT    = c("*1/*1", "*1/*3A", "*1/*1", "*1/*1"),
  NUDT15  = c("*1/*3", "*1/*1", "*1/*1", "*1/*1"),
  DPYD    = c("*1/*1", "*1/*1", "*1/*2A", "c.1905+1G>A/c.1905+1G>A")
)
pheno <- data.frame(
  gene = c("TPMT", "TPMT", "TPMT", "NUDT15", "NUDT15", "DPYD", "DPYD", "DPYD"),
  diplotype = c("*1/*1", "*1/*3A", "*3A/*3A", "*1/*1", "*1/*3", "*1/*1", "*1/*2A", "c.1905+1G>A/c.1905+1G>A"),
  phenotype = c("normal", "intermediate", "poor", "normal", "intermediate",
                "normal (AS 2)", "intermediate (AS 1)", "poor (AS 0)")
)
advice <- c("normal" = "standard starting dose",
            "intermediate" = "reduced starting dose (CPIC: 30-80% of normal for mercaptopurine), adjust to myelosuppression",
            "poor" = "drastically reduced dose or alternative drug (CPIC)",
            "normal (AS 2)" = "standard starting dose",
            "intermediate (AS 1)" = "reduce starting dose by 50%, then titrate (CPIC)",
            "poor (AS 0)" = "avoid fluoropyrimidines (CPIC)")
long <- pts %>%
  tidyr::pivot_longer(c(TPMT, NUDT15, DPYD), names_to = "gene", values_to = "diplotype") %>%
  left_join(pheno, by = c("gene", "diplotype")) %>%
  mutate(advice = advice[phenotype])
long %>%
  filter((drug == "mercaptopurine" & gene %in% c("TPMT", "NUDT15")) |
         (drug == "capecitabine" & gene == "DPYD")) %>%
  select(patient, drug, gene, diplotype, phenotype, advice) %>%
  as.data.frame()
```
</details>

<div class="bx-check" markdown="1">
Check P3 against the CPIC DPYD guideline: *2A has activity value 0 and *1 has 1, so the activity score is 0 + 1 = 1 → intermediate metaboliser → 50% starting dose. Then ask: what should the code print for a genotype that is not in the lookup table? (It prints NA; a safe pipeline must flag it, not pass it as "normal".)
</div>

<div class="bx-block" id="b2-11"><span class="t">130–135 min</span> <span class="pill film">Film</span>
<h2>GWAS in five minutes</h2></div>

{% include film.html id="E10" %}

<div class="bx-block" id="b2-12"><span class="t">135–175 min</span> <span class="pill hands">Hands-on</span>
<h2>GWAS tests</h2></div>

A GWAS compares the frequency of hundreds of thousands of SNPs between cases and controls, one SNP at a time. Each test is a simple 2×2 or 2×3 table; the difficulty is doing a million of them. With a million tests, p < 0.05 gives 50,000 false positives, so the field uses p < 5×10⁻⁸ (0.05 ÷ 1,000,000). Two plots summarise the scan: the Manhattan plot (−log10 p by position) and the QQ plot (observed vs expected p). If the QQ plot lifts off the diagonal everywhere, the cases and controls differ in ancestry (population stratification) rather than disease, and the genomic inflation factor λ goes above 1. The colorectal cancer risk loci at 8q24 and *SMAD7* were found this way.

**E1. The 2×2 challenge (2021 Talk 1)**

5,000 people are enrolled in a colorectal cancer (CRC) GWAS. Of 415 carriers of a SNP, 15 developed CRC by age 60; of the remaining 4,585 people, 5 did. Is the SNP associated with CRC?

<div class="bx-prompt" markdown="1">
Prompt
```text
5,000 people in a colorectal cancer (CRC) GWAS. Of 415 carriers of a SNP, 15 developed CRC by age 60; of the 4,585 non-carriers, 5 developed CRC. Build the 2x2 table in R and run fisher.test(). Report the odds ratio, its 95% CI, the p-value and -log10(p).
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: 5,000 people in a colorectal cancer (CRC) GWAS. Of 415 carriers of a SNP, 15 developed CRC by
# age 60; of the 4,585 non-carriers, 5 developed CRC. Build the 2x2 table in R and run fisher.test().
# Report the odds ratio, its 95% CI, the p-value and -log10(p).
ct <- matrix(c(15, 400, 5, 4580), nrow = 2,
             dimnames = list(CRC = c("yes", "no"), SNP = c("carrier", "non-carrier")))
ct
ft <- fisher.test(ct)
ft
-log10(ft$p.value)
# the 2021 notebook compared it with -log(0.05): that is the natural log (3.0), not -log10(0.05) (1.3)
c(natural_log = -log(0.05), log10 = -log10(0.05))
```
</details>

**Spot the bug in the 2021 code:** it compared −log10(p) with `-log(0.05)`. In R, `log()` is the natural log, so the threshold was 3.0 instead of 1.3. AI assistants make the same slip; read every `log` in generated code.

<div class="bx-check" markdown="1">
Odds ratio by hand: (15 × 4580) / (400 × 5) = 34.35. `fisher.test()` gives 34.28 because it reports the conditional maximum-likelihood estimate, not the simple cross-product. Close, but not identical — know why.
</div>

**E2. Allelic χ² vs Cochran-Armitage trend test**

The allelic test counts alleles (each person contributes two); the trend test counts people and assumes each extra copy of the allele adds the same risk. With genotypes in Hardy-Weinberg equilibrium they give almost the same answer.

<div class="bx-prompt" markdown="1">
Prompt
```text
For one SNP with genotype counts cases AA=180, AB=240, BB=80 and controls AA=230, AB=220, BB=50, run (1) the allelic chi-square test on the 2x2 table of allele counts and (2) the Cochran-Armitage trend test with prop.trend.test(), scores 0, 1, 2. Then compute the trend statistic by hand.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: For one SNP with genotype counts cases AA=180, AB=240, BB=80 and controls AA=230, AB=220, BB=50,
# run (1) the allelic chi-square test on the 2x2 table of allele counts and (2) the Cochran-Armitage
# trend test with prop.trend.test(), scores 0, 1, 2. Then compute the trend statistic by hand.
cases    <- c(AA = 180, AB = 240, BB = 80)
controls <- c(AA = 230, AB = 220, BB = 50)

alleles <- rbind(case    = c(A = 2 * cases[["AA"]] + cases[["AB"]],       B = 2 * cases[["BB"]] + cases[["AB"]]),
                 control = c(A = 2 * controls[["AA"]] + controls[["AB"]], B = 2 * controls[["BB"]] + controls[["AB"]]))
alleles
chisq.test(alleles, correct = FALSE)

# prop.trend.test counts "successes" (here: the B allele dosage groups) -> use case counts per genotype
trend <- prop.trend.test(x = cases, n = cases + controls, score = c(0, 1, 2))
trend

# by hand: the Cochran-Armitage statistic
s <- c(0, 1, 2); n <- cases + controls; N <- sum(n); R <- sum(cases)
T_stat <- sum(s * (cases - n * R / N))
var_T  <- R * (N - R) / N^2 * (sum(s^2 * n) - sum(s * n)^2 / N)
c(chi2_by_hand = T_stat^2 / var_T, chi2_prop_trend = unname(trend$statistic))
```
</details>

<div class="bx-check" markdown="1">
The hand-built trend statistic must equal `prop.trend.test()` to the last decimal (13.86482). The allelic χ² (13.889) is close but not equal.
</div>

**E3. Hardy-Weinberg equilibrium in controls**

If allele frequencies are p and q, genotype frequencies in a large random-mating population are p², 2pq and q². A strong departure in *controls* usually means a genotyping error, not biology; SNPs with HWE p < 10⁻⁶ in controls are removed before a GWAS.

<div class="bx-prompt" markdown="1">
Prompt
```text
Controls have genotype counts AA=230, AB=220, BB=50. Using the HardyWeinberg package, run HWChisq() and HWExact() (verbose = FALSE). Then compute p, q and the expected counts by hand.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Controls have genotype counts AA=230, AB=220, BB=50. Using the HardyWeinberg package, run
# HWChisq() and HWExact() (verbose = FALSE). Then compute p, q and the expected counts by hand.
hw_chi   <- HWChisq(controls, verbose = FALSE)
hw_exact <- HWExact(controls, verbose = FALSE)
c(chisq_p = hw_chi$pval, exact_p = hw_exact$pval)

n_c <- sum(controls)
p <- (2 * controls[["AA"]] + controls[["AB"]]) / (2 * n_c); q <- 1 - p
expected <- c(AA = p^2, AB = 2 * p * q, BB = q^2) * n_c
hw_chi$expected            # note: the package puts the MINOR allele first (BB, AB, AA)
rbind(observed = controls, by_hand = round(expected, 1),
      package = round(hw_chi$expected[names(controls)], 1))   # match by name, not by position
```
</details>

<div class="bx-check" markdown="1">
p(A) = (2 × 230 + 220) / 1000 = 0.68; expected AA = 0.68² × 500 = 231.2. Watch the trap printed above: HardyWeinberg returns the expected counts with the **minor** allele first (BB, AB, AA). Pasting that vector next to yours by position puts 51.2 under AA. Match by name.
</div>

**E4. Logistic regression, additive model**

Logistic regression gives the same answer as the trend test and lets you add covariates (age, sex, ancestry principal components). "Additive" means the genotype is coded 0, 1, 2 copies.

<div class="bx-prompt" markdown="1">
Prompt
```text
Turn the genotype counts for cases and controls into one row per person with columns status (1 = case, 0 = control) and dosage (0, 1, 2 copies of B). Fit glm(status ~ dosage, family = binomial) and report the per-allele odds ratio with 95% CI and the p-value.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Turn the genotype counts for cases and controls into one row per person with columns
# status (1 = case, 0 = control) and dosage (0, 1, 2 copies of B). Fit glm(status ~ dosage, family = binomial)
# and report the per-allele odds ratio with 95% CI and the p-value.
people <- data.frame(
  status = rep(c(1, 0), times = c(sum(cases), sum(controls))),
  dosage = c(rep(0:2, times = cases), rep(0:2, times = controls))
)
table(people$status, people$dosage)
fit <- glm(status ~ dosage, family = binomial, data = people)
summary(fit)$coefficients
exp(cbind(OR = coef(fit), confint.default(fit)))["dosage", ]
```
</details>

<div class="bx-check" markdown="1">
The per-allele OR (1.42) should be close to the allelic OR from E2: (400/600) / (320/680) = 1.42. The Wald p (0.00021) should be close to the trend p (0.00020).
</div>

**E5. Bonferroni vs FDR**

<div class="bx-prompt" markdown="1">
Prompt
```text
Simulate 10,000 null p-values (runif) plus 20 true signals (p = 1e-6 each). Count how many p-values are < 0.05 unadjusted, after p.adjust(method = "bonferroni") and after p.adjust(method = "BH").
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Simulate 10,000 null p-values (runif) plus 20 true signals (p = 1e-6 each). Count how many
# p-values are < 0.05 unadjusted, after p.adjust(method = "bonferroni") and after p.adjust(method = "BH").
set.seed(2027)
pv <- c(runif(10000), rep(1e-6, 20))
c(unadjusted = sum(pv < 0.05),
  bonferroni = sum(p.adjust(pv, "bonferroni") < 0.05),
  BH_FDR     = sum(p.adjust(pv, "BH") < 0.05))
0.05 / 1e6     # Bonferroni for ~1 million independent common SNPs -> the 5e-8 genome-wide line
```
</details>

Bonferroni controls the chance of *any* false positive (strict, used for GWAS); Benjamini-Hochberg (BH) controls the *proportion* of false positives among the hits (used for RNA-seq in Session 3). With 10,020 tests, 521 raw "hits" shrink to 20 (Bonferroni) or 23 (BH).

**E6. A genome-wide scan with snpStats**

`for.exercise` (snpStats) has 1,000 people (500 cases, 500 controls) and 28,501 SNPs, all on chromosome 10, with positions in `snp.support`. The people come from two populations (CEU = European ancestry; JPT+CHB = Japanese and Han Chinese), and cases are not spread evenly between them. That is the lesson.

<div class="bx-prompt" markdown="1">
Prompt
```text
Using snpStats, load data(for.exercise). Run single.snp.tests() for case/control status `cc` in subject.support on snps.10. Build a data frame with SNP, CHR, BP (from snp.support) and the 1-df trend p-value, draw a qqman Manhattan plot with a line at 5e-8, a QQ plot, and report the genomic inflation factor lambda.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: Using snpStats, load data(for.exercise). Run single.snp.tests() for case/control status `cc`
# in subject.support on snps.10. Build a data frame with SNP, CHR, BP (from snp.support) and the 1-df
# trend p-value, draw a qqman Manhattan plot with a line at 5e-8, a QQ plot, and report the genomic
# inflation factor lambda.
data(for.exercise)
snps.10
table(subject.support$cc, subject.support$stratum)

tests <- single.snp.tests(cc, data = subject.support, snp.data = snps.10)
gw <- data.frame(SNP = rownames(snp.support), CHR = as.integer(as.character(snp.support$chromosome)),
                 BP = snp.support$position, P = p.value(tests, df = 1),
                 CHISQ = chi.squared(tests, df = 1)) %>%
  filter(!is.na(P))
nrow(gw)

manhattan(gw, genomewideline = -log10(5e-8), suggestiveline = -log10(1e-5),
          main = "for.exercise: chromosome 10 (no stratification)", xlab = "Chromosome 10 position")
qq(gw$P, main = "QQ plot, unadjusted")
lambda <- median(gw$CHISQ) / qchisq(0.5, df = 1)
c(lambda = round(lambda, 2), median_chisq = round(median(gw$CHISQ), 3), expected = round(qchisq(0.5, 1), 3))
```
</details>

<div class="bx-check" markdown="1">
λ by hand: `median(gw$CHISQ) / 0.456` = 0.779 / 0.455 ≈ 1.71. A λ of 1.71 is far above the usual 1.0–1.05: the scan is inflated. Ask the AI why; then test its answer with the next chunk.
</div>

<div class="bx-prompt" markdown="1">
Prompt
```text
The samples come from two populations (subject.support$stratum: CEU and JPT+CHB). Re-run single.snp.tests with stratum = stratum, recompute lambda and the number of SNPs below 5e-8 and below Bonferroni and BH thresholds.
```
</div>
<details markdown="1"><summary>Reference code (tested)</summary>

```r
# Prompt: The samples come from two populations (subject.support$stratum: CEU and JPT+CHB).
# Re-run single.snp.tests with stratum = stratum, recompute lambda and the number of SNPs below 5e-8
# and below Bonferroni and BH thresholds.
tests_s <- single.snp.tests(cc, stratum, data = subject.support, snp.data = snps.10)
chi_s <- chi.squared(tests_s, df = 1); p_s <- p.value(tests_s, df = 1)
ok <- !is.na(p_s)
c(lambda_unstratified = round(lambda, 2),
  lambda_stratified   = round(median(chi_s[ok]) / qchisq(0.5, 1), 2))
c(raw_5e8     = sum(gw$P < 5e-8),
  strat_5e8   = sum(p_s[ok] < 5e-8),
  strat_bonf  = sum(p.adjust(p_s[ok], "bonferroni") < 0.05),
  strat_BH    = sum(p.adjust(p_s[ok], "BH") < 0.05))
qq(p_s[ok], main = "QQ plot, stratified by population")
```
</details>

Stratifying by population brings λ down to 1.01: the inflation came from ancestry, not from the disease. In a real GWAS you adjust for ancestry principal components in the logistic model. The single SNP that passes 5×10⁻⁸ (rs870041) passes in both analyses.

<div class="bx-block" id="b2-13"><span class="t">175–180 min</span> <span class="pill talk">Talk</span>
<h2>Verification log</h2></div>

## Take-home

- Check the data before trusting the code: count reads, decode a quality score, and count the adapters left after trimming. Code that runs without error can still be wrong.
- Know which coordinate system you are in: BED starts at 0, VCF/SAM/GRanges at 1. Width-2 SNPs mean the conversion was skipped.
- One rsID can carry several alleles with different ClinVar labels; match on the HGVS change. Pharmacogenomic dosing comes from CPIC, never from an AI summary.
- A GWAS is many small tests. Look at the QQ plot and λ before you look at the hits; λ far above 1 usually means ancestry, not disease.

## Verification log

At the end of the notebook (`# Verification log`), add one line per block you completed:

`block | prompt used | what the AI produced | the check you ran | error found (or "none")`

Count today's error types: invented functions, wrong arguments, wrong counts (pairs vs SNPs), wrong coordinate system, wrong log base, positional matching of named vectors. Bring the log to Session 3.
