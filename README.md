# Variant calling: simulation, validation and a two-caller pipeline

RP1B Task 2 (SL50188, University of Bath). Ali Abusohiban.

The question behind this work is **how far a variant caller can be trusted**.

- **Part 1** measures that where the answer is known. I put mutations I chose into two genomes, simulated sequencing reads, called variants with minimap2 and bcftools, and measured precision and recall.
- **Part 2** is a pipeline for when the answer is not known. It runs two callers (bcftools and snippy), merges their calls into one VCF and gives every record a trust score. I tested it on the simulated data, then ran it on a real *E. coli* isolate.

How AI was used in this project is described in [AI_STATEMENT.md](AI_STATEMENT.md).

## Key results

- On 30x perfect simulated reads, minimap2 + bcftools found 298 of 300 SNPs in *E. coli* and 299 of 300 in *P. falciparum*, plus all 20 indels in each genome, with no false calls.
- All three missed SNPs sit in repeats, where the reads map with mapping quality near 0. Depth was normal at all three.
- Adding a second caller (snippy) did not improve this on perfect reads. The union of the two callers is the same as bcftools alone, and asking for agreement loses two real SNPs that sit in repeats.
- On a real *E. coli* isolate (SRR25083113), the two callers agreed on 94.4% of 70,388 records. The trust score marks the remaining records MEDIUM or LOW. When I checked four records by eye in `samtools tview`, the score was right three times. The one failure was a real complex variant that the two callers wrote in different ways.

![Depth and mapping quality at every true SNP in Part 1; the missed SNPs are at mapping quality near 0](figures/fig1_part1_missed_snps.png)

## Contents

- [Repository layout](#repository-layout)
- [Installation](#installation)
- [How to run everything](#how-to-run-everything)
- [Part 1: validating the caller](#part-1-validating-the-caller)
- [Part 2: two callers, one scored VCF](#part-2-two-callers-one-scored-vcf)
- [What works and what does not](#what-works-and-what-does-not)
- [Limitations and what I would do next](#limitations-and-what-i-would-do-next)
- [Where the results are on CLIMB](#where-the-results-are-on-climb)
- [References](#references)

## Repository layout

```
environment.yml               conda environment "task2" (snippy 4.6.0 + mappers/callers)
scripts/
  mutate_genome.py            add SNPs and indels to a genome, write the truth VCF
  test_mutate_genome.py       tests for the mutator
  simulate_reads.py           simulate perfect paired-end reads at a chosen depth
  test_simulate_reads.py      tests for the read simulator
  call_variants.py            minimap2 -> samtools -> bcftools (Part 1, and branch A of Part 2)
  evaluate_calls.py           precision and recall of a VCF against a truth VCF
  pipeline.py                 Part 2: bcftools + snippy, merge, score
  compare_callers.py          Part 2 on simulated data: is the combined VCF better?
  test_pipeline.py            tests for the scoring and merging helpers
  make_figures.py             draws the figures in this README from the result files
  utils.py                    shared helpers (running commands, checking inputs)
figures/                      PNG figures made by make_figures.py
AI_STATEMENT.md               how AI was used
```

Data, reads, BAMs and VCFs are not in the repository (see `.gitignore`). They are on CLIMB.

## Installation

Part 1 ran in the course environment `varcall` on CLIMB (minimap2 2.31, samtools 1.24, bcftools 1.24). Part 2 needs snippy, so it runs in its own environment:

```bash
conda env create -f environment.yml     # creates "task2"
conda activate task2
```

This gave snippy 4.6.0, minimap2 2.28, samtools 1.20 and bcftools 1.21. The same environment can also run Part 1, since snippy brings minimap2, samtools and bcftools with it. Every pipeline run records the tool versions in its `summary.json`.

## How to run everything

Run from the repository root. The reference genomes are in `data/`, copied from `/shared/team/SL50188A/task2/data/`.

```bash
# Part 1: test the code, then simulate, call and evaluate (both genomes)
python scripts/test_mutate_genome.py
python scripts/test_simulate_reads.py
python scripts/mutate_genome.py --ref data/EcoliK12-MG1655.fasta --out_prefix sim/ecoli --seed 1
python scripts/mutate_genome.py --ref data/NC_037282.1.fasta     --out_prefix sim/pf    --seed 2
python scripts/simulate_reads.py --genome sim/ecoli_mutated.fasta --out_prefix sim/ecoli --seed 1
python scripts/simulate_reads.py --genome sim/pf_mutated.fasta    --out_prefix sim/pf    --seed 2
python scripts/call_variants.py --ref data/EcoliK12-MG1655.fasta --r1 sim/ecoli_1.fastq.gz --r2 sim/ecoli_2.fastq.gz --outdir results/ecoli_sim --name ecoli_sim
python scripts/call_variants.py --ref data/NC_037282.1.fasta     --r1 sim/pf_1.fastq.gz    --r2 sim/pf_2.fastq.gz    --outdir results/pf_sim    --name pf_sim
python scripts/evaluate_calls.py --ref data/EcoliK12-MG1655.fasta --truth sim/ecoli_truth.vcf --calls results/ecoli_sim/ecoli_sim.bcftools.vcf.gz --out_prefix results/ecoli_sim/ecoli_sim.bcftools
python scripts/evaluate_calls.py --ref data/NC_037282.1.fasta     --truth sim/pf_truth.vcf    --calls results/pf_sim/pf_sim.bcftools.vcf.gz       --out_prefix results/pf_sim/pf_sim.bcftools

# Part 2: pipeline on simulated data, then real data
conda activate task2
python scripts/test_pipeline.py
python scripts/pipeline.py --ref data/EcoliK12-MG1655.fasta --r1 sim/ecoli_1.fastq.gz --r2 sim/ecoli_2.fastq.gz --outdir results/ecoli_sim_pipeline --cpus 4
python scripts/pipeline.py --ref data/NC_037282.1.fasta     --r1 sim/pf_1.fastq.gz    --r2 sim/pf_2.fastq.gz    --outdir results/pf_sim_pipeline    --cpus 4
python scripts/compare_callers.py --ref data/EcoliK12-MG1655.fasta --truth sim/ecoli_truth.vcf --pipeline_dir results/ecoli_sim_pipeline
python scripts/compare_callers.py --ref data/NC_037282.1.fasta     --truth sim/pf_truth.vcf    --pipeline_dir results/pf_sim_pipeline
python scripts/pipeline.py --ref data/EcoliK12-MG1655.fasta \
    --r1 /shared/team/SL50188A/task2/data/fastq-to-use-at-the-end/SRR25083113_1.fastq.gz \
    --r2 /shared/team/SL50188A/task2/data/fastq-to-use-at-the-end/SRR25083113_2.fastq.gz \
    --outdir results/ecoli_real_pipeline --cpus 4

# Figures for this README (needs matplotlib: python -m pip install matplotlib)
python scripts/make_figures.py
```

Every script prints its options with `--help`. Fixed seeds make every simulation reproducible.

---

## Part 1: validating the caller

### The genomes

| | *E. coli* K-12 MG1655 | *P. falciparum* 3D7 chromosome 11 |
|---|---|---|
| Accession | NC_000913.3 | NC_037282.1 |
| Length | 4,641,652 bp | 2,038,340 bp |
| GC content | 50.8% | 19.0% |
| Non-ACGT characters | 0 | 0 |

I chose these two because they are very different. *P. falciparum* is 81% A/T, with long runs like `AAAAAAAA` and tandem repeats (the chromosome starts with telomeric repeats). My hypothesis was that mapping and calling would be harder there.

### Step 1: mutating a genome (`mutate_genome.py`)

The script adds 300 SNPs, 10 insertions and 10 deletions (indels of 1 to 10 bp) to a genome. It writes the mutated genome (FASTA) and the true mutations (VCF). The design choices:

- Mutations are at least 50 bp apart, and at least 50 bp from both ends. A 10 bp deletion covers 11 reference bases including its anchor, and overlapping mutations would make the truth ambiguous.
- A SNP always changes the base. The new base is drawn from the three bases that differ from the reference.
- Indels use a VCF anchor base. An insertion is written `REF=A, ALT=A+new bases`, and a deletion `REF=A+deleted bases, ALT=A`, because VCF does not allow an empty REF or ALT.
- The new genome is built in one pass over the original sequence. Applying mutations one at a time would shift the coordinates of everything after each indel. One pass keeps the truth VCF in reference coordinates, which is what a caller reports.
- VCF positions are 1-based (Python's are 0-based), and the seed is fixed (1 for *E. coli*, 2 for *P. falciparum*).

### Step 2: how I tested the mutator

| Test | What it checks | Result |
|---|---|---|
| 14 bp toy genome with the answer worked out by hand | the logic of `apply_mutations` | PASS |
| All 320 mutations on a 100 kb random genome | REF matches the genome; indels keep the anchor; SNPs change the base; gaps ≥ 50 bp | PASS |
| New length = original + inserted - deleted | indels applied correctly | *E. coli* 4,641,657 = 4,641,657; *P. falciparum* 2,038,357 = 2,038,357 |
| Independent tool: `bcftools consensus` rebuilds the mutated genome from my truth VCF, and I compare MD5 checksums | the FASTA and the VCF agree exactly | identical MD5 for both genomes |

The last test is the strongest. The other tests use my own code to check my own code, while this one uses a separate, trusted tool.

### Step 3: simulating reads (`simulate_reads.py`)

The script simulates perfect paired-end reads:

- Fragment length is drawn from a normal distribution (mean 300, SD 30).
- Half the fragments are taken from the reverse strand.
- Read 1 is the first 100 bases of the fragment, and read 2 is the reverse complement of its last 100 bases.
- All base qualities are `I` (Q40), because the brief asks for perfect reads.
- The number of pairs comes from depth = total read bases ÷ genome length.

The tests check the reverse complement, the pair-count formula, and that every simulated read occurs in the genome at the position and strand written in its name.

| | Read pairs | Depth |
|---|---|---|
| *E. coli* | 696,249 | 30.00x |
| *P. falciparum* | 305,754 | 30.00x |

Known simplification: the *E. coli* chromosome is circular but is treated as linear, so the first and last ~300 bp have lower coverage. The 50 bp margin keeps mutations away from the very ends.

### Step 4: mapping and calling (`call_variants.py`)

```
minimap2 -a -x sr REF R1 R2 | samtools view -h -F 0x900 - | samtools sort -O bam -o X.bam
samtools index X.bam
bcftools mpileup -Ou -a AD,DP -f REF X.bam | bcftools call -mv --ploidy 1 -Ou | bcftools norm -f REF -m -any -Oz -o X.vcf.gz
```

- Reads are mapped to the original, unmutated reference, as in a real study.
- `-F 0x900` removes secondary and supplementary alignments, so each read is counted once.
- `--ploidy 1` is used because both genomes are haploid (*P. falciparum* in the blood stage). Without it, bcftools assumes a diploid genome and can call heterozygous sites that cannot exist.
- `bcftools norm` left-aligns indels, so the same event is always written the same way.
- The commands run through Python's `subprocess` with `set -o pipefail`, so a failure anywhere in a pipe stops the script.

100% of simulated reads mapped in both genomes (`samtools flagstat`).

### Step 5: precision and recall (`evaluate_calls.py`)

Both the truth VCF and the calls are normalised with `bcftools norm`, then compared on CHROM, POS, REF and ALT. A call that matches the truth is a true positive (TP), a call that is not in the truth is a false positive (FP), and a true mutation that was not called is a false negative (FN).

| Genome | Type | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| *E. coli* | SNP | 298 | 0 | 2 | 1.0000 | 0.9933 |
| *E. coli* | Indel | 20 | 0 | 0 | 1.0000 | 1.0000 |
| *P. falciparum* | SNP | 299 | 0 | 1 | 1.0000 | 0.9967 |
| *P. falciparum* | Indel | 20 | 0 | 0 | 1.0000 | 1.0000 |

**Answer to the brief:** on 30x perfect reads, bcftools had a SNP precision of 100% on both genomes, and a SNP recall of 99.3% (*E. coli*) and 99.7% (*P. falciparum*).

### Where were the missed SNPs?

I looked at each false negative with `samtools depth`, `bcftools mpileup -a AD` and `samtools tview`:

| Position | Depth | Reads (ref / alt) | Region |
|---|---|---|---|
| *E. coli* 4,035,825 C>T | 22 | 16 / 6 | ribosomal RNA operon (7 near-identical copies in *E. coli*) |
| *E. coli* 2,289,423 T>C | 36 | 35 / 1, all reads MQ 0 | repeated region |
| *P. falciparum* 1,903,538 A>T | 41 | 29 / 10; 38 of 41 reads MQ 0 | tandem repeat with a long A run |

The figure at the top of this page shows all 300 true SNPs of each genome. Nearly every called SNP sits at mapping quality 60, while the three missed SNPs sit near 0 at ordinary depth. In each case the mutation is in a repeat: reads from the other copies map to the same place, carry the reference base and outvote the mutation. Mapping quality 0 is minimap2 saying that it cannot place those reads uniquely.

### Discussion of Part 1

- **What works.** On unique sequence, minimap2 + bcftools is essentially perfect: zero false positives and every indel found.
- **What doesn't.** Every miss is in a repeat, the known blind spot of short reads. If a clinically important mutation (for example an antimicrobial resistance mutation) were in such a region, this pipeline could miss it.
- **The hypothesis about *P. falciparum* was not supported.** I expected the AT-rich genome to be much harder, but it had one miss to *E. coli*'s two. With perfect reads, low complexity only hurts inside true repeats. Real Illumina data has trouble with long A/T runs, so the gap would probably be larger with real reads.
- **These are best-case numbers.** The reads have no errors, depth is exactly 30x, and the sample is the same strain as the reference.
- **20 indels is a small sample.** The exact 95% confidence interval for 20/20 is 0.83 to 1.0, so indel recall is probably above 83%, and I can't say more. For SNPs, 298/300 gives 0.976 to 0.999.

---

## Part 2: two callers, one scored VCF

### Design (`pipeline.py`)

```
reference + R1 + R2
   ├── branch A: minimap2 -> samtools -> bcftools call --ploidy 1   (call_variants.py)
   └── branch B: snippy (bwa mem -> freebayes -> snippy filters)
both VCFs normalised the same way: bcftools norm -f REF -a -m -any, then -d exact
merged: one record per (CHROM, POS, REF, ALT), noting which caller(s) found it
evidence from the minimap2 BAM at every site: depth and mean mapping quality (samtools mpileup -q 0 -Q 0)
each record scored 0 to 1 and given a tier
outputs: combined.vcf.gz, combined.tsv, summary.json (versions, counts, tiers, run time)
```

- **Why two callers.** The branches differ in mapper, calling algorithm and filters, so a variant found by both has two independent lines of support.
- **What snippy does inside.** I read the snippy 4.6.0 script to see what its testimony is based on. It maps with bwa mem, removes PCR duplicates and reads with more than 10 soft-clipped bases, then runs freebayes with a minimum mapping quality of 60. Freebayes runs with a diploid model, and snippy keeps only the `1/1` calls with QUAL ≥ 100 and depth ≥ 10. The diploid model is a trick: a mixed site, where half the reads disagree, becomes `0/1` and is thrown away. So snippy is cautious. My bcftools branch keeps reads of any mapping quality and applies no filter, so it is more sensitive.
- **Why `-a` in `bcftools norm`.** It splits snippy's "complex" and "mnp" records into single SNPs and indels, so they can be compared with bcftools' records.
- **The pipeline fails early.** It checks that the tools are installed and the input files are non-empty before doing anything, and it carries on with one caller if the other returns no variants.

### The trust score

| Evidence | Weight | Why |
|---|---|---|
| Found by both callers | 0.35 | two independent methods agree |
| Allele fraction (AF) | 0.25 | the genome is haploid, so a real variant should be in close to 100% of reads |
| Depth within 0.5 to 2 times the genome median (1), somewhat outside (0.5), far outside (0) | 0.15 | too low means weak evidence; too high suggests reads from several repeat copies piling up |
| Mean mapping quality ÷ 60 (capped at 1) | 0.25 | low MQ means the reads could belong elsewhere |

Tiers: **HIGH** ≥ 0.85, **MEDIUM** ≥ 0.6, **LOW** < 0.6. Every component is written into the VCF's INFO column, so any score can be checked by hand.

The weights are my judgement, not fitted to data. The score ranks records by how much evidence supports them, but it is not a probability. Agreement carries the largest weight, so a record found by one caller can score at most 0.25 + 0.15 + 0.25 = 0.65, and can never be HIGH.

### Precision and recall of the tool on simulated data

I ran the whole pipeline on the Part 1 reads and scored five call sets against the truth with the same code as Part 1 (`compare_callers.py`):

| Call set | *E. coli* SNP precision | *E. coli* SNP recall | *P. falciparum* SNP precision | *P. falciparum* SNP recall |
|---|---|---|---|---|
| bcftools alone | 1.000 | 0.993 (298/300) | 1.000 | 0.997 (299/300) |
| snippy alone | 1.000 | 0.987 (296/300) | 1.000 | 0.997 (299/300) |
| Combined, all records (union) | 1.000 | 0.993 (298/300) | 1.000 | 0.997 (299/300) |
| Combined, found by both callers | 1.000 | 0.987 (296/300) | 1.000 | 0.997 (299/300) |
| Combined, score ≥ 0.6 | 1.000 | 0.987 (296/300) | 1.000 | 0.997 (299/300) |

Indels were 20/20 with no false positives in every call set, for both genomes.

![SNP recall of the five call sets with 95% confidence intervals](figures/fig2_sim_recall_by_callset.png)

### Is the combined VCF better than either caller alone?

- **No, not on perfect reads.** bcftools already has no false positives, so the union is identical to bcftools, and requiring agreement loses two true SNPs. The confidence intervals of all five call sets overlap, so with 300 SNPs these differences of two SNPs are not meaningful anyway.
- **Why snippy lost those two.** snippy missed two *E. coli* SNPs (positions 228,745 and 3,621,040) that sit in repeats, with mean mapping quality 31 and 13. Its freebayes step ignores every read with mapping quality below 60, and bcftools does not.
- **The score marks those two LOW, although they are real.** That is the honest trade-off: in a repeat there really is less evidence. The score measures evidence, not truth.
- **Where combining should help** is the case this test could not show: single callers making false calls, which happens with sequencing errors and divergent strains. The simulation has neither, so the second caller had nothing to correct.

### What happened on real data: SRR25083113 against *E. coli* K-12

| Measure | Value |
|---|---|
| Primary reads | 2,362,240 |
| Reads mapped to K-12 | 75.4% (properly paired 74.7%) |
| K-12 covered by at least one read | 89.3% |
| Mean / median depth | 89x / 94x |
| Mean mapping quality | 55.6 |
| Records: bcftools / snippy / combined | 68,889 / 67,966 / 70,388 |
| Found by both / bcftools only / snippy only | 66,467 (94.4%) / 2,422 / 1,499 |
| HIGH / MEDIUM / LOW | 65,338 / 1,996 / 3,054 |
| Run time (4 CPUs) | 14 min |

| Type | Found by | HIGH | MEDIUM | LOW |
|---|---|---|---|---|
| SNP | both | 64,966 | 1,128 | 0 |
| SNP | bcftools only | 0 | 362 | 1,900 |
| SNP | snippy only | 0 | 175 | 904 |
| Indel | both | 372 | 1 | 0 |
| Indel | bcftools only | 0 | 74 | 86 |
| Indel | snippy only | 0 | 256 | 164 |

![Trust score of every record in the real isolate, split by which caller found it](figures/fig3_real_score_by_caller.png)

The score splits the records mainly by agreement. Every record found by both callers is MEDIUM or HIGH, and no single-caller record can be HIGH.

The snippy-only panel has a spike at exactly 0.25: 532 records. In 510 of them the minimap2 BAM has no reads at all at the site, so depth and mapping quality both score 0 and only the allele fraction, taken from snippy's own reads, counts. These records come in tight clusters, for example eight SNPs between positions 75,728 and 75,806. I counted the reads over that cluster (positions 75,700 to 75,850) in each caller's BAM: minimap2 placed 0 reads there, and bwa, inside snippy, placed 29. So the two mappers disagree about these stretches, and the score judges snippy's calls with minimap2's evidence. This is limitation 7 (below) showing up in real data. Why minimap2 leaves these reads out I have not tested. My guess is that the stretches are so divergent from K-12, with many SNPs close together, that minimap2 does not align the reads there.

![Allele fraction against mapping quality for every record, split by which caller found it](figures/fig4_real_af_vs_mq.png)

Records that only bcftools found often have an allele fraction well below 1, while snippy-only records almost all sit at 1. That fits how snippy works: it keeps only `1/1` calls, so it throws away the mixed sites that bcftools reports.

![Variant density and read depth along the K-12 genome](figures/fig5_real_along_genome.png)

**What this says about the biology**

- **This isolate is a different *E. coli* lineage from K-12, not a close relative.** It has about 70,000 differences, roughly 1.7 per 100 covered bases, against 320 in the simulation.
- **Reference bias cuts both ways.** A quarter of its reads have no counterpart in K-12 (accessory genes, plasmids, phages). About 11% of K-12 has no reads, because this strain lacks those regions; they are the grey windows in the figure above. Variants in either part are invisible to any pipeline that maps to K-12.
- **Depth is not flat along the genome.** It falls smoothly from about 120x at the right end of the map to about 60x between 1.2 and 2.0 Mb. In K-12 the origin of replication is at about 3.9 Mb and the terminus at about 1.6 Mb, so this looks like DNA from growing cells: regions near the origin have already been copied more often when the cells are harvested. A stretch near 2.1 to 2.25 Mb has about 1.6 times the normal depth, which could be a region present in more than one copy in this strain. I have not tested either idea.
- **Doubtful records cluster.** Several of the biggest MEDIUM and LOW peaks sit next to grey windows, at the edges of regions this strain lacks, like the LOW record at 19,796.
- **The callers agree on 94% of records.** Indels are where they disagree most: 580 of 953 indel records come from one caller only. Indels are harder to place inside runs, often sit in complex changes, and each caller models them differently.

### Does tview support the high and low scores?

I checked one HIGH and three LOW records with `samtools tview` (text output saved with `-d T -w 80`).

![The four records checked in tview, each score split into its four parts](figures/fig6_tview_records.png)

**HIGH, 1,329,652 T>C, score 0.983: tview agrees.** Every read shows the C, on both strands, at normal depth. The same reads share two more SNPs to the right. This is what a real haploid variant looks like.

```
         1329651   1329661   1329671   1329681   1329691   1329701   1329711
GGGTGCTGGATTTTAAAGGCAGCATGGACGCCCATGAAGTGAACTCGCTACGTGAAGAGATAACGGCTGTACTCGCAGCA
..........C........................................................G.....T......
,,,,,,,,,,c,,,,,,,,,,,,,,,      ...................................G.....T......
..........C.............        ,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,g,,,,,t,,,,,,
```

**LOW, 19,796 G>T, bcftools only, depth 3, score 0.471: tview agrees.** Almost every read stops one base before the variant, and nothing to the right is covered. This is the edge of a region K-12 has and this strain lacks. A call from three read ends is not trustworthy.

**LOW, 25,714 20 bp deletion, bcftools only, AF 0.5, score 0.516: tview agrees.** The reads tell different stories: one group carries the deletion, others do not reach it, and a third group has a different deletion further right. Half the reads supporting a variant in a haploid genome points to a messy, possibly repeated region.

**LOW, 34,756 to 34,762, score 0.558: tview disagrees.** Nearly every read carries the same complex change: three base substitutions, a 4 bp deletion and a 34 bp insertion. This is a real, well-supported variant. bcftools reported it as one SNP at 34,756, and snippy as three SNPs at 34,760 to 34,762. Because the records do not match, each looks like a single-caller call, and the score drops.

```
     34751      34761                                         34771
CATCTTATCCAG*CAACC**AGGT**********************************CGCATCCGGCAAGATCACCGTT
..........G.C.T..****...TGCTCTCCAGCAGAGTTGGATAAGGCGTTTACGC......................
,,,,,,,,,,g,c,t,,****,,,tgctctccagcagagttggataaggcgtttacgc,,,,,,,,,,,,,,,,,,,,,,
```

**Verdict:** tview supports the score in 3 of the 4 records I checked. The failure points to a specific weakness: the merge compares records by exact CHROM/POS/REF/ALT. `bcftools norm` makes simple indels comparable, but not clusters of nearby changes. So the score can mistake a disagreement about *how to write* a variant for a disagreement about *whether it exists*. Four records are only a spot check; a proper test would look at a random sample of HIGH and LOW records without knowing their tier first.

A cautious observation: the sequence `GGATAAGGCGTTTAC` appears in both the deleted region at 25,714 and the insertion at 34,756. This suggests a short repeated element that differs between the two strains. I have not tested this.

---

## What works and what does not

**Works**

- The validation: the mutator is checked by an independent tool, and the simulated truth sets give exact precision and recall.
- minimap2 + bcftools on unique sequence: no false positives and full indel recall on perfect reads.
- The pipeline runs from reads to one scored VCF in a single command, fails early on missing tools or inputs, and records versions and counts in `summary.json`.
- The score is transparent: every part of it is in the VCF. On the real isolate it kept every single-caller record out of HIGH, and the LOW records I checked in tview really were weak or messy in the reads, apart from the complex variant at 34,756.

**Does not work, or not yet**

- Repeats: both callers lose variants there, and the score cannot rescue them, because the evidence really is weaker.
- Complex variants: exact-record merging splits one real event into several single-caller records and scores them too low.
- The score is not calibrated, so it ranks records but does not say how likely a record is to be true.
- On perfect reads the second caller adds nothing, so this test cannot show the benefit of combining callers.

## Limitations and what I would do next

1. **Mapper and caller are confounded.** Branch A uses minimap2 + bcftools and branch B uses bwa + freebayes, so when they disagree I cannot tell which step caused it. Running snippy on the minimap2 BAM (`snippy --bam`) would separate the two.
2. **The score is not calibrated.** To make it a real probability, I would simulate a divergent strain with realistic sequencing errors, label each call as TP or FP, fit the weights (for example with logistic regression), and check that each tier's precision matches what the tier claims.
3. **Exact-record merging fails on complex variants.** The fix is to compare the resulting sequences rather than the records, or to re-genotype each candidate allele from the reads. This is what minos does when it combines callers ([Hunt 2022](https://doi.org/10.1186/s13059-022-02714-x)).
4. **The real sample has no truth set.** Assembling this isolate's own genome, ideally with long reads, would give the true differences from K-12, and the VCF could then be scored against it.
5. **The simulation is a best case.** Adding sequencing errors, several depths and more divergent genomes would test the caller where it is actually likely to fail.
6. **No repeat mask was applied.** Published work shows that most short-read errors concentrate in repeats and low-mappability regions ([Marin 2022](https://doi.org/10.1093/bioinformatics/btac023)), which matches what I found.
7. **Smaller issues in the score that I found after the runs.** I have not changed the code, so that it still matches the results above:
   - The bcftools branch has no QUAL or depth filter, and QUAL is not part of the score.
   - When both callers report an allele fraction, the score takes the larger one, which is optimistic.
   - Depth and mapping quality are measured in the minimap2 BAM, even for records that only snippy found. On the real isolate this gave 510 snippy-only records a score of 0.25 because minimap2 had no reads there (see the real-data section).
   - The median depth includes positions with no reads. Here 89% of K-12 was covered, so this did not matter, but for a strain covering less than half of the reference the median would be 0 and the depth part of the score would be lost.
   - Duplicates are not marked in branch A, which can inflate depth in real data.
   - Every record has `FILTER=PASS`, even LOW ones. Writing a filter name for LOW records would let other tools drop them.

My results agree with published benchmarks of bacterial variant calling:

- accuracy falls as the sample diverges from the reference ([Bush 2020](https://doi.org/10.1093/gigascience/giaa007));
- false calls concentrate near indels and in repeats ([Bush 2021](https://doi.org/10.1099/mgen.0.000615));
- Illumina errors are mostly missed calls in repetitive and variant-dense regions ([Hall 2024](https://doi.org/10.7554/eLife.98300)).

## Where the results are on CLIMB

All outputs (truth VCFs, simulated reads, BAMs, VCFs, evaluation tables, the combined VCF, `summary.json`, tview text files) are in:

```
/home/jovyan/shared-team/SL50188A/task2_submissions/ali/
  sim/                          mutated genomes, truth VCFs, simulated reads
  results/ecoli_sim/            Part 1 E. coli: BAM, VCF, summary.tsv, errors.tsv
  results/pf_sim/               Part 1 P. falciparum
  results/ecoli_sim_pipeline/   Part 2 on simulated E. coli (+ evaluation/comparison.tsv)
  results/pf_sim_pipeline/      Part 2 on simulated P. falciparum (+ evaluation/comparison.tsv)
  results/ecoli_real_pipeline/  Part 2 on SRR25083113 (combined.vcf.gz, combined.tsv, summary.json)
  results/tview/                tview text views of the four checked records
```

## References

- Li H (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)
- Danecek P et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
- Seemann T. Snippy: rapid haploid variant calling. https://github.com/tseemann/snippy
- Bush SJ et al. (2020). Genomic diversity affects the accuracy of bacterial single-nucleotide polymorphism-calling pipelines. *GigaScience*. [doi:10.1093/gigascience/giaa007](https://doi.org/10.1093/gigascience/giaa007)
- Bush SJ (2021). Generalizable characteristics of false-positive bacterial variant calls. *Microbial Genomics*. [doi:10.1099/mgen.0.000615](https://doi.org/10.1099/mgen.0.000615)
- Marin M et al. (2022). Benchmarking the empirical accuracy of short-read sequencing across the *M. tuberculosis* genome. *Bioinformatics*. [doi:10.1093/bioinformatics/btac023](https://doi.org/10.1093/bioinformatics/btac023)
- Hunt M et al. (2022). Minos: variant adjudication and joint genotyping of cohorts of bacterial genomes. *Genome Biology*. [doi:10.1186/s13059-022-02714-x](https://doi.org/10.1186/s13059-022-02714-x)
- Hall MB et al. (2024). Benchmarking reveals superiority of deep learning variant callers on bacterial nanopore sequence data. *eLife*. [doi:10.7554/eLife.98300](https://doi.org/10.7554/eLife.98300)
