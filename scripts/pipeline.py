"""Part 2 pipeline: two variant callers, one combined and scored VCF.

Input : a reference genome and one pair of Illumina reads.
Steps :
  1. bcftools branch : minimap2 -> samtools -> bcftools call      (call_variants.py)
  2. snippy branch   : snippy (bwa mem -> freebayes)
  3. normalise both VCFs the same way (bcftools norm -a -m -any)
  4. merge them into one VCF, one record per CHROM/POS/REF/ALT
  5. score every record for how much we trust it (0 to 1) and give it a tier

The score uses four kinds of evidence, all written into the VCF so it can
be checked by hand:
  NCALLERS : did both callers find it?                       (weight 0.35)
  AF       : fraction of reads at the site that carry ALT    (weight 0.25)
  DEPTH_OK : is the depth close to the genome median?        (weight 0.15)
             Too low = weak evidence. Too high = reads from several copies
             of a repeat piling onto one place.
  MQ       : mean mapping quality of reads at the site       (weight 0.25)
             Low MQ means minimap2 was unsure where the reads belong (repeats).
  TIER     : HIGH (score >= 0.85), MEDIUM (0.6 to 0.85), LOW (< 0.6)

Example:
    python scripts/pipeline.py --ref data/EcoliK12-MG1655.fasta \
        --r1 sim/ecoli_1.fastq.gz --r2 sim/ecoli_2.fastq.gz \
        --outdir results/ecoli_sim_pipeline --cpus 4
"""
import datetime
import gzip
import json
import logging
import os
import shutil
import statistics
import sys
from argparse import ArgumentParser

from utils import syscall, check_programs, check_files
from call_variants import map_and_call_bcftools

WEIGHTS = {"agree": 0.35, "af": 0.25, "depth": 0.15, "mq": 0.25}
HIGH, MEDIUM = 0.85, 0.6


def run_snippy(ref, r1, r2, outdir, cpus):
    """Run snippy. Returns the path of its final VCF (snps.vcf)."""
    logging.info("Running snippy...")
    syscall("snippy --cpus %d --force --outdir %s --ref %s --R1 %s --R2 %s"
            % (cpus, outdir, ref, r1, r2))
    return os.path.join(outdir, "snps.vcf")


def normalise(vcf_in, ref, vcf_out):
    """Same normalisation for both callers, so the same event is written the same way.

    -a      : split complex/MNP records into single SNPs and indels (snippy makes these)
    -m -any : split records with several ALT alleles
    -f ref  : left-align indels
    """
    syscall("bcftools norm -f %s -a -m -any %s | bcftools norm -f %s -d exact -Oz -o %s"
            % (ref, vcf_in, ref, vcf_out))
    syscall("bcftools index -f %s" % vcf_out)


def read_vcf(path):
    """Return {(chrom, pos, ref, alt): {"qual":..., "info":{...}, "fmt":{...}}}. POS is 1-based."""
    records = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if c[4] in (".", "*", "<*>"):
                continue
            info = {}
            for item in c[7].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v
            fmt = {}
            if len(c) > 9:
                fmt = dict(zip(c[8].split(":"), c[9].split(":")))
            records[(c[0], int(c[1]), c[3], c[4])] = {"qual": c[5], "info": info, "fmt": fmt}
    return records


def allele_fraction(rec, caller):
    """Fraction of reads carrying ALT, from the caller's own read counts."""
    try:
        if caller == "bcftools":
            ad = [int(x) for x in rec["fmt"]["AD"].split(",")]
            return ad[1] / sum(ad) if sum(ad) > 0 else 0.0
        ao = int(rec["info"]["AO"].split(",")[0])
        ro = int(rec["info"]["RO"])
        return ao / (ao + ro) if ao + ro > 0 else 0.0
    except (KeyError, ValueError, IndexError):
        return None


def site_depth_and_mq(bam, ref, sites, outdir):
    """Depth and mean mapping quality at each site, from the minimap2 BAM.

    One samtools mpileup call over all sites. -q 0 -Q 0 keeps every read,
    so reads with mapping quality 0 (repeats) are counted, not hidden.
    Returns {(chrom, pos): (depth, mean_mq)}.
    """
    bed = os.path.join(outdir, "sites.bed")
    with open(bed, "w") as f:
        for chrom, pos in sorted(sites):
            f.write("%s\t%d\t%d\n" % (chrom, pos - 1, pos))
    out = syscall("samtools mpileup -a -l %s -f %s -q 0 -Q 0 -d 0 --output-MQ %s"
                  % (bed, ref, bam)).stdout
    result = {}
    for line in out.splitlines():
        c = line.split("\t")
        depth = int(c[3])
        mqs = [ord(ch) - 33 for ch in c[6]] if depth > 0 and len(c) > 6 else []
        result[(c[0], int(c[1]))] = (depth, statistics.mean(mqs) if mqs else 0.0)
    return result


def median_depth(bam):
    """Median depth over every position of the genome (positions with 0 included)."""
    out = syscall("samtools depth -a %s | cut -f 3 | sort -n | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}'" % bam)
    return float(out.stdout.strip() or 0)


def depth_ok(depth, median):
    """1 = depth looks normal; 0.5 = somewhat off; 0 = far too low or too high."""
    if median <= 0:
        return 0.0
    ratio = depth / median
    if 0.5 <= ratio <= 2:
        return 1.0
    if 0.25 <= ratio < 0.5 or 2 < ratio <= 3:
        return 0.5
    return 0.0


def score_record(n_callers, af, d_ok, mq):
    agree = 1.0 if n_callers == 2 else 0.0
    score = (WEIGHTS["agree"] * agree + WEIGHTS["af"] * (af or 0.0)
             + WEIGHTS["depth"] * d_ok + WEIGHTS["mq"] * min(mq / 60.0, 1.0))
    tier = "HIGH" if score >= HIGH else ("MEDIUM" if score >= MEDIUM else "LOW")
    return round(score, 3), tier


def write_combined_vcf(rows, ref_fai, path):
    with open(ref_fai) as f:
        contigs = [line.split("\t")[:2] for line in f]
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##source=variant-calling-sim-and-pipeline/pipeline.py\n")
        for name, length in contigs:
            f.write("##contig=<ID=%s,length=%s>\n" % (name, length))
        f.write('##INFO=<ID=CALLERS,Number=1,Type=String,Description="Callers that found this variant">\n')
        f.write('##INFO=<ID=NCALLERS,Number=1,Type=Integer,Description="Number of callers (1 or 2)">\n')
        f.write('##INFO=<ID=AF,Number=1,Type=Float,Description="Fraction of reads carrying ALT (caller read counts)">\n')
        f.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth at the site in the minimap2 BAM">\n')
        f.write('##INFO=<ID=MQ,Number=1,Type=Float,Description="Mean mapping quality at the site">\n')
        f.write('##INFO=<ID=DEPTH_OK,Number=1,Type=Float,Description="1 normal depth, 0.5 somewhat off, 0 far off the genome median">\n')
        f.write('##INFO=<ID=SCORE,Number=1,Type=Float,Description="Trust score 0-1 (see pipeline.py)">\n')
        f.write('##INFO=<ID=TIER,Number=1,Type=String,Description="HIGH >=0.85, MEDIUM >=0.6, LOW <0.6">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in rows:
            info = "CALLERS=%s;NCALLERS=%d;AF=%.3f;DP=%d;MQ=%.1f;DEPTH_OK=%.1f;SCORE=%.3f;TIER=%s" % (
                r["callers"], r["ncallers"], r["af"], r["dp"], r["mq"], r["depth_ok"], r["score"], r["tier"])
            f.write("%s\t%d\t.\t%s\t%s\t%.1f\tPASS\t%s\n"
                    % (r["chrom"], r["pos"], r["ref"], r["alt"], r["score"] * 100, info))


def tool_version(cmd):
    out = syscall(cmd + " 2>&1 | head -1", allow_fail=True).stdout.strip()
    return out


def main():
    parser = ArgumentParser(description="Run bcftools and snippy, combine and score their calls")
    parser.add_argument("--ref", required=True, help="reference genome FASTA")
    parser.add_argument("--r1", required=True, help="read 1 FASTQ (can be .gz)")
    parser.add_argument("--r2", required=True, help="read 2 FASTQ (can be .gz)")
    parser.add_argument("--outdir", required=True, help="output directory")
    parser.add_argument("--cpus", type=int, default=4, help="threads [%(default)s]")
    parser.add_argument("--force", action="store_true", help="overwrite outdir if it exists")
    args = parser.parse_args()
    logging.basicConfig(format="%(asctime)s [%(levelname)s]: %(message)s", level=logging.INFO)
    start = datetime.datetime.now()
    logging.info("Command run: %s", " ".join(sys.argv))

    check_programs(["minimap2", "samtools", "bcftools", "snippy"])
    check_files([args.ref, args.r1, args.r2])
    if os.path.exists(args.outdir):
        if not args.force:
            raise Exception("Output directory %s exists. Use --force to overwrite. Cannot continue" % args.outdir)
        shutil.rmtree(args.outdir)
    os.makedirs(args.outdir)
    ref = os.path.join(args.outdir, "ref.fa")
    shutil.copy(args.ref, ref)
    syscall("samtools faidx %s" % ref)

    # 1 and 2: the two callers
    bam, bcf_raw = map_and_call_bcftools(ref, args.r1, args.r2,
                                         os.path.join(args.outdir, "bcftools"), "sample", args.cpus)
    snippy_raw = run_snippy(ref, args.r1, args.r2, os.path.join(args.outdir, "snippy"), args.cpus)

    # 3: normalise both the same way
    bcf_vcf = os.path.join(args.outdir, "bcftools.norm.vcf.gz")
    snp_vcf = os.path.join(args.outdir, "snippy.norm.vcf.gz")
    normalise(bcf_raw, ref, bcf_vcf)
    normalise(snippy_raw, ref, snp_vcf)
    calls = {"bcftools": read_vcf(bcf_vcf), "snippy": read_vcf(snp_vcf)}
    for caller, recs in calls.items():
        logging.info("%s: %d records after normalisation", caller, len(recs))
        if len(recs) == 0:
            logging.warning("%s VCF HAS ZERO VARIANTS. Continuing with the other caller only.", caller)

    # 4: merge
    keys = sorted(set(calls["bcftools"]) | set(calls["snippy"]), key=lambda k: (k[0], k[1], k[2], k[3]))
    logging.info("Measuring depth and mapping quality at %d sites...", len(keys))
    evidence = site_depth_and_mq(bam, ref, {(k[0], k[1]) for k in keys}, args.outdir)
    med = median_depth(bam)
    logging.info("Median genome depth: %.1f", med)

    # 5: score
    rows = []
    for key in keys:
        found = [c for c in ("bcftools", "snippy") if key in calls[c]]
        afs = [allele_fraction(calls[c][key], c) for c in found]
        afs = [a for a in afs if a is not None]
        af = max(afs) if afs else 0.0
        dp, mq = evidence.get((key[0], key[1]), (0, 0.0))
        d_ok = depth_ok(dp, med)
        score, tier = score_record(len(found), af, d_ok, mq)
        rows.append({"chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
                     "type": "SNP" if len(key[2]) == len(key[3]) == 1 else "INDEL",
                     "callers": ",".join(found), "ncallers": len(found), "af": af,
                     "dp": dp, "mq": mq, "depth_ok": d_ok, "score": score, "tier": tier})

    combined = os.path.join(args.outdir, "combined.vcf")
    write_combined_vcf(rows, ref + ".fai", combined)
    syscall("bcftools view -Oz -o %s.gz %s && bcftools index -f %s.gz && rm %s"
            % (combined, combined, combined, combined))

    with open(os.path.join(args.outdir, "combined.tsv"), "w") as f:
        cols = ["chrom", "pos", "ref", "alt", "type", "callers", "ncallers", "af", "dp", "mq", "depth_ok", "score", "tier"]
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(round(r[c], 3)) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

    summary = {
        "command": " ".join(sys.argv),
        "start": start.isoformat(timespec="seconds"),
        "run_time_seconds": round((datetime.datetime.now() - start).total_seconds()),
        "versions": {t: tool_version(t + " --version") for t in ["minimap2", "samtools", "bcftools", "snippy"]},
        "median_depth": med,
        "records": {"bcftools": len(calls["bcftools"]), "snippy": len(calls["snippy"]), "combined": len(rows)},
        "found_by": {k: sum(1 for r in rows if r["callers"] == k) for k in ["bcftools,snippy", "bcftools", "snippy"]},
        "tiers": {t: sum(1 for r in rows if r["tier"] == t) for t in ["HIGH", "MEDIUM", "LOW"]},
        "weights": WEIGHTS, "tier_cutoffs": {"HIGH": HIGH, "MEDIUM": MEDIUM},
    }
    with open(os.path.join(args.outdir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(json.dumps({k: summary[k] for k in ["median_depth", "records", "found_by", "tiers"]}, indent=2))
    logging.info("Finished. Combined VCF: %s.gz", combined)


if __name__ == "__main__":
    main()
