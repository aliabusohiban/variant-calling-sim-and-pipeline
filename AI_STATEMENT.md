# AI statement

I used Claude (Anthropic), through the claude.ai app, throughout this task. This is an honest account of what the AI did and what I did.

## How much of the code is mine

I did not write the code myself line by line. Claude wrote every script in `scripts/` and the `environment.yml`:

- `mutate_genome.py`, `simulate_reads.py`, `call_variants.py`, `evaluate_calls.py`
- `pipeline.py`, `compare_callers.py`, `make_figures.py`, `utils.py`
- the three test files

Before giving me a script, Claude ran it on its own copy of the two reference genomes to check that it worked and that the numbers made sense.

The weights and tier cut-offs of the trust score, written in `pipeline.py`, are a judgement call. They were not fitted to data or tested systematically.

## What I did

- I set up and ran everything on CLIMB. I copied the data, used the course environment, created the `task2` conda environment with snippy, uploaded the scripts, and ran every test and every step of Parts 1 and 2, including the real *E. coli* run. All the numbers in the README come from my own runs.
- I checked the results, including the independent `bcftools consensus` MD5 check of the mutated genomes, and compared my numbers with the expected ones.
- I looked at the evidence myself with `samtools tview` on one HIGH and three LOW records, and saved the views used in the README.
- I made the figures by running `make_figures.py` on my result files on CLIMB.
- I set up Git and GitHub and managed the repository.

## What I asked the AI

- To help me understand the project and the code: what each step, command and file format does, and why it is there.
- To write the code, and then to explain each part of it to me.
- To help me fix errors, for example a wrong file path in Jupyter, Git `pathspec` and `403` errors, the GitHub token setup, and a conda warning about corrupted package files.
- To draft the README and this statement from my results. Claude also found the published papers I compare my results with and checked their DOIs. I read both documents, asked for changes, and checked the numbers in the README against my own output files.

## What I take responsibility for

- I ran all the analyses and checked the outputs.
- I understand what every step does and why it is there.
- I can explain the results and their limitations, including where my pipeline fails (the complex variant at 34,756) and the fact that the trust score is not calibrated.
