"""Simulate perfect paired-end Illumina-style reads from a genome.

Each read pair comes from one random DNA fragment:
    read 1 = first <read_len> bases of the fragment (forward strand)
    read 2 = last <read_len> bases of the fragment, reverse complemented
Half the fragments are taken from the reverse strand, like real sequencing.
Reads are perfect: no sequencing errors, all base qualities set to 'I' (Q40).

Example:
    python scripts/simulate_reads.py --genome sim/ecoli_mutated.fasta \
        --out_prefix sim/ecoli --depth 30 --seed 1
"""
import gzip
import math
import random
from argparse import ArgumentParser

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def read_fasta(path):
    name = None
    pieces = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                pieces.append(line)
    return name, "".join(pieces).upper()


def reverse_complement(seq):
    letters = []
    for base in reversed(seq):
        letters.append(COMPLEMENT[base])
    return "".join(letters)


def number_of_pairs(genome_length, depth, read_len):
    # depth = total bases in all reads / genome length (Lander-Waterman)
    # each pair contributes 2 * read_len bases
    return math.ceil(depth * genome_length / (2 * read_len))


def make_pair(seq, read_len, frag_mean, frag_sd, rng):
    frag_len = int(rng.gauss(frag_mean, frag_sd))
    if frag_len < read_len:
        frag_len = read_len
    start = rng.randint(0, len(seq) - frag_len)
    fragment = seq[start:start + frag_len]

    if rng.random() < 0.5:
        fragment = reverse_complement(fragment)
        strand = "-"
    else:
        strand = "+"

    read1 = fragment[:read_len]
    read2 = reverse_complement(fragment[-read_len:])
    return read1, read2, start, frag_len, strand


def main():
    parser = ArgumentParser(description="Simulate perfect paired-end reads")
    parser.add_argument("--genome", required=True, help="genome FASTA to sequence")
    parser.add_argument("--out_prefix", required=True,
                        help="writes <prefix>_1.fastq.gz and <prefix>_2.fastq.gz")
    parser.add_argument("--depth", type=float, default=30)
    parser.add_argument("--read_len", type=int, default=100)
    parser.add_argument("--frag_mean", type=int, default=300)
    parser.add_argument("--frag_sd", type=int, default=30)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    name, seq = read_fasta(args.genome)
    n_pairs = number_of_pairs(len(seq), args.depth, args.read_len)
    quality = "I" * args.read_len

    f1 = gzip.open(args.out_prefix + "_1.fastq.gz", "wt", compresslevel=1)
    f2 = gzip.open(args.out_prefix + "_2.fastq.gz", "wt", compresslevel=1)
    for i in range(n_pairs):
        read1, read2, start, frag_len, strand = make_pair(
            seq, args.read_len, args.frag_mean, args.frag_sd, rng)
        read_name = "@%s_%d_%d_%d_%s" % (name, i, start + 1, frag_len, strand)
        f1.write(read_name + "/1\n" + read1 + "\n+\n" + quality + "\n")
        f2.write(read_name + "/2\n" + read2 + "\n+\n" + quality + "\n")
    f1.close()
    f2.close()

    total_bases = n_pairs * 2 * args.read_len
    print("genome:", name, " length:", len(seq))
    print("read pairs:", n_pairs)
    print("total read bases:", total_bases)
    print("depth achieved: %.2fx" % (total_bases / len(seq)))


if __name__ == "__main__":
    main()
