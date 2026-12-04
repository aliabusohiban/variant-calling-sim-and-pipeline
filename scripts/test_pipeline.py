"""Tests for the scoring and merging helpers in pipeline.py.
Run with: python scripts/test_pipeline.py"""
import os
from pipeline import depth_ok, score_record, allele_fraction, read_vcf


def test_depth_ok():
    assert depth_ok(30, 30) == 1.0      # normal depth
    assert depth_ok(12, 30) == 0.5      # somewhat low
    assert depth_ok(75, 30) == 0.5      # somewhat high
    assert depth_ok(3, 30) == 0.0       # far too low
    assert depth_ok(200, 30) == 0.0     # far too high: probably a repeat
    assert depth_ok(10, 0) == 0.0       # no coverage at all in the genome


def test_score_record():
    # both callers, every read supports ALT, normal depth, perfect MQ -> 1.0
    assert score_record(2, 1.0, 1.0, 60) == (1.0, "HIGH")
    # one caller only but perfect evidence -> MEDIUM
    assert score_record(1, 1.0, 1.0, 60) == (0.65, "MEDIUM")
    # both callers but every read has mapping quality 0 (repeat) -> MEDIUM, not HIGH
    assert score_record(2, 1.0, 1.0, 0) == (0.75, "MEDIUM")
    # one caller, repeat -> LOW
    assert score_record(1, 1.0, 1.0, 0)[1] == "LOW"


def test_allele_fraction():
    bcf = {"fmt": {"AD": "2,8"}, "info": {}}
    snp = {"fmt": {}, "info": {"AO": "9", "RO": "1"}}
    assert allele_fraction(bcf, "bcftools") == 0.8
    assert allele_fraction(snp, "snippy") == 0.9
    assert allele_fraction({"fmt": {}, "info": {}}, "bcftools") is None


def test_read_vcf():
    path = "tmp.test_read_vcf.vcf"
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write("chr1\t5\t.\tA\tG\t50\tPASS\tDP=10;AO=9\n")
        f.write("chr1\t9\t.\tA\t<*>\t0\tPASS\tDP=10\n")
    recs = read_vcf(path)
    os.unlink(path)
    assert list(recs) == [("chr1", 5, "A", "G")]    # the <*> line is not a variant
    assert recs[("chr1", 5, "A", "G")]["info"]["AO"] == "9"


if __name__ == "__main__":
    for test in [test_depth_ok, test_score_record, test_allele_fraction, test_read_vcf]:
        test()
        print(test.__name__ + ": PASS")
