"""Map paired reads to a reference and call SNPs/indels with bcftools.

Steps (same commands as in the SNP-calling lectures):
  1. minimap2 | samtools view | samtools sort   -> sorted BAM
  2. samtools index                             -> BAM index (needed by tview)
  3. bcftools mpileup | bcftools call | norm    -> normalised VCF

Example:
    python scripts/call_variants.py --ref data/EcoliK12-MG1655.fasta \
        --r1 sim/ecoli_1.fastq.gz --r2 sim/ecoli_2.fastq.gz \
        --outdir results/ecoli_sim --name ecoli_sim
"""
import logging
import os
from argparse import ArgumentParser

from utils import syscall, check_programs, check_files


def map_and_call_bcftools(ref, r1, r2, outdir, name, threads=4):
    """Map reads with minimap2 and call variants with bcftools.

    Returns (bam_path, vcf_path). The VCF is bgzipped, indexed, and
    normalised (indels left-aligned, multi-allelic records split).
    """
    check_programs(["minimap2", "samtools", "bcftools"])
    check_files([ref, r1, r2])
    os.makedirs(outdir, exist_ok=True)
    bam = os.path.join(outdir, name + ".bam")
    vcf = os.path.join(outdir, name + ".bcftools.vcf.gz")

    syscall("samtools faidx %s" % ref)

    # map and sort. -F 0x900 removes secondary and supplementary alignments
    logging.info("Mapping reads with minimap2...")
    syscall("minimap2 -t %d -a -x sr %s %s %s | samtools view -h -F 0x900 - "
            "| samtools sort -@ %d -O bam -o %s"
            % (threads, ref, r1, r2, threads, bam))
    syscall("samtools index %s" % bam)

    # call variants
    #   mpileup -a AD,DP : record allele depths and total depth
    #   call -m          : multiallelic caller;  -v : variant sites only
    #   --ploidy 1       : haploid genome (bacteria; P. falciparum in blood stage)
    #   norm -f ref -m -any : left-align indels and split multi-allelic records
    logging.info("Calling variants with bcftools...")
    syscall("bcftools mpileup -Ou -a AD,DP -f %s %s "
            "| bcftools call -mv --ploidy 1 -Ou "
            "| bcftools norm -f %s -m -any -Oz -o %s"
            % (ref, bam, ref, vcf))
    syscall("bcftools index -f %s" % vcf)
    return bam, vcf


def main():
    parser = ArgumentParser(description="Map reads and call variants with bcftools")
    parser.add_argument("--ref", required=True, help="reference genome FASTA")
    parser.add_argument("--r1", required=True, help="read 1 FASTQ (can be .gz)")
    parser.add_argument("--r2", required=True, help="read 2 FASTQ (can be .gz)")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--name", required=True, help="sample name used in file names")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    logging.basicConfig(format="%(asctime)s [%(levelname)s]: %(message)s", level=logging.INFO)

    bam, vcf = map_and_call_bcftools(args.ref, args.r1, args.r2, args.outdir, args.name, args.threads)

    stats = syscall("samtools flagstat %s" % bam).stdout.splitlines()
    n_records = syscall("bcftools view -H %s | wc -l" % vcf).stdout.strip()
    print("BAM:", bam)
    for line in stats:
        if "mapped (" in line and "primary" in line:
            print("   ", line)
    print("VCF:", vcf)
    print("    variant records:", n_records)


if __name__ == "__main__":
    main()
