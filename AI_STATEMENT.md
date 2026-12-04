# AI statement

I used **Claude (Anthropic)**, through the claude.ai app, throughout this task. This statement describes honestly what the AI did and what I did.

## How much of the code is mine

**I did not write the code myself, line by line.** Claude wrote every script in `scripts/` and the `environment.yml`:

- `mutate_genome.py`, `simulate_reads.py`, `call_variants.py`, `evaluate_calls.py`
- `pipeline.py`, `compare_callers.py`, `utils.py`
- the three test files

Claude also ran the scripts on its own copy of the two reference genomes before giving them to me, so that it could check they worked and that the expected numbers matched.

Most design decisions were proposed by Claude, and I accepted them after asking for the reasons:

- the 50 bp gap between mutations, and splitting the 20 indels into 10 insertions and 10 deletions
- paired-end reads with 300 bp fragments
- `--ploidy 1` and `bcftools norm` before comparing
- the trust score, its four components, its weights and its tier cut-offs

The score's weights are a judgement call, not something I fitted or tested systematically.

## What I did

- **Set up and ran everything on CLIMB.** I copied the data, activated the course environment, created the `task2` conda environment with snippy, uploaded the scripts, and ran every test and every step of Parts 1 and 2. All the numbers in the README come from my own runs on CLIMB.
- **Checked the results.** I ran the three tests of the mutator (including the independent `bcftools consensus` MD5 check), checked that my numbers matched the expected ones, and ran the real *E. coli* data through the pipeline.
- **Looked at the evidence.** I ran `samtools tview` on one HIGH and three LOW records and saved the text views used in the README.
- **Managed the repository.** I set up Git and GitHub (`.gitignore`, commits, push, and fixing token and permission errors).
- **Learned the material.** I asked for an explanation of every command and every step, and worked through the explanations until I understood them.

## What kinds of things I asked the AI

- **To understand Prof. Iqbal's lecture slides and the Task 2 brief**, and to plan the work in steps.
- **To explain commands and file formats.** For example: what `mkdir -p`, `grep ">"`, `samtools faidx`, conda environments and the `+` line in FASTQ do, and how FASTA, FAI, FASTQ, SAM/BAM and VCF files are structured.
- **To explain the biology.** For example: SNPs and indels, the VCF anchor base, why indels need normalising, read pairs versus depth, why repeats cause missed calls, and what a low allele fraction means in a haploid genome.
- **To write the code**, and then to explain what each part of it does.
- **To help with errors.** These included a wrong file path in Jupyter, Git `pathspec` and `403` errors, the GitHub token setup, and a conda warning about corrupted package files.
- **To interpret results.** This covered the precision and recall table, why the three missed SNPs were missed, the real-data numbers, and what each tview view shows.
- **To prepare explanations for myself.** Claude made a PDF explaining Part 1 in Arabic (my first language), a PDF guide to Part 2, and diagrams of read pairs and depth. These were for my own understanding and are not part of the submission.
- **To draft this README and this statement**, using the results from my runs. I then read and edited both.
- **To check references.** Claude searched the literature for the papers cited in the README and checked their DOIs.

## What I take responsibility for

- I ran all the analyses and checked the outputs.
- I understand what every step does and why it is there.
- I can explain the results and their limitations, including where my pipeline fails (the complex variant at 34,756) and the fact that the trust score is not calibrated.
