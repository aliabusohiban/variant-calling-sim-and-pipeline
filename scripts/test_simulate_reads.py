"""Tests for simulate_reads.py. Run with: python scripts/test_simulate_reads.py"""
import random
from simulate_reads import reverse_complement, number_of_pairs, make_pair


def test_reverse_complement():
    assert reverse_complement("AACG") == "CGTT"
    assert reverse_complement(reverse_complement("ACGTTGCA")) == "ACGTTGCA"


def test_number_of_pairs():
    # 1000 bp genome, 30x, 100 bp reads -> 30000 bases -> 150 pairs
    assert number_of_pairs(1000, 30, 100) == 150


def test_reads_come_from_genome():
    rng = random.Random(3)
    seq = ""
    for i in range(20000):
        seq = seq + rng.choice("ACGT")
    for i in range(500):
        read1, read2, start, frag_len, strand = make_pair(seq, 100, 300, 30, rng)
        assert len(read1) == 100 and len(read2) == 100
        fragment = seq[start:start + frag_len]
        if strand == "+":
            assert fragment.startswith(read1)
            assert fragment.endswith(reverse_complement(read2))
        else:
            assert fragment.endswith(reverse_complement(read1))
            assert fragment.startswith(read2)


if __name__ == "__main__":
    test_reverse_complement()
    print("test_reverse_complement: PASS")
    test_number_of_pairs()
    print("test_number_of_pairs: PASS")
    test_reads_come_from_genome()
    print("test_reads_come_from_genome: PASS")
