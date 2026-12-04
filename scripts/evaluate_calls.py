"""Compare a VCF of calls against the truth VCF: precision and recall.

Both VCFs are first normalised with bcftools norm (left-align indels,
split multi-allelic records). A call is a true positive only if CHROM,
POS, REF and ALT all match a true mutation exactly.

    precision = TP / (TP + FP)   of everything called, how much is real?
    recall    = TP / (TP + FN)   of everything real, how much was found?

Example:
    python scripts/evaluate_calls.py --ref data/EcoliK12-MG1655.fasta \
        --truth sim/ecoli_truth.vcf --calls results/ecoli_sim/ecoli_sim.bcftools.vcf.gz \
        --out_prefix results/ecoli_sim/ecoli_sim.bcftools
"""
import gzip
import subprocess
from argparse import ArgumentParser


def normalise(vcf_in, ref, vcf_out, include=None):
    """Normalise a VCF. If include is given (a bcftools -i expression, e.g.
    'INFO/TIER="HIGH"'), keep only the records that match it first."""
    select = "bcftools view -i '%s' %s | " % (include, vcf_in) if include else "cat %s | " % vcf_in
    if not include and vcf_in.endswith(".gz"):
        select = "bcftools view %s | " % vcf_in
    cmd = select + "bcftools norm -f %s -m -any -Ov -o %s" % (ref, vcf_out)
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True, executable="/bin/bash")
    if result.returncode != 0:
        print(result.stderr)
        raise SystemExit("ERROR: bcftools norm failed on " + vcf_in)


def variant_type(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) == len(alt):
        return "MNP"          # several bases changed at once (no indel)
    return "INDEL"


def read_vcf(path):
    """Return a dict: (chrom, pos, ref, alt) -> QUAL."""
    variants = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            key = (cols[0], int(cols[1]), cols[3], cols[4])
            variants[key] = cols[5]
    return variants


def evaluate(ref, truth, calls_vcf, out_prefix, include=None, verbose=True):
    """Compare calls to truth. Writes <out_prefix>.summary.tsv and .errors.tsv.
    Returns {"SNP": {...}, "INDEL": {...}, "ALL": {...}} with TP, FP, FN,
    precision and recall."""
    truth_norm = out_prefix + ".truth.norm.vcf"
    calls_norm = out_prefix + ".calls.norm.vcf"
    normalise(truth, ref, truth_norm)
    normalise(calls_vcf, ref, calls_norm, include)
    truth = read_vcf(truth_norm)
    calls = read_vcf(calls_norm)

    rows = []
    counts = {}
    for vtype in ["SNP", "INDEL", "ALL"]:
        counts[vtype] = {"TP": 0, "FP": 0, "FN": 0}

    for key in calls:
        vtype = variant_type(key[2], key[3])
        status = "TP" if key in truth else "FP"
        rows.append((status, vtype) + key + (calls[key],))
        if vtype in counts:
            counts[vtype][status] += 1
        counts["ALL"][status] += 1

    for key in truth:
        if key not in calls:
            vtype = variant_type(key[2], key[3])
            rows.append(("FN", vtype) + key + (".",))
            counts[vtype]["FN"] += 1
            counts["ALL"]["FN"] += 1

    with open(out_prefix + ".errors.tsv", "w") as f:
        f.write("status\ttype\tchrom\tpos\tref\talt\tqual\n")
        for row in sorted(rows, key=lambda r: r[3]):
            if row[0] != "TP":
                f.write("\t".join(str(x) for x in row) + "\n")

    with open(out_prefix + ".summary.tsv", "w") as f:
        f.write("type\tTP\tFP\tFN\tprecision\trecall\n")
        if verbose:
            print("type     TP   FP   FN   precision  recall")
        for vtype in ["SNP", "INDEL", "ALL"]:
            c = counts[vtype]
            c["precision"] = c["TP"] / (c["TP"] + c["FP"]) if c["TP"] + c["FP"] > 0 else 0
            c["recall"] = c["TP"] / (c["TP"] + c["FN"]) if c["TP"] + c["FN"] > 0 else 0
            f.write("%s\t%d\t%d\t%d\t%.4f\t%.4f\n"
                    % (vtype, c["TP"], c["FP"], c["FN"], c["precision"], c["recall"]))
            if verbose:
                print("%-6s %4d %4d %4d   %.4f     %.4f"
                      % (vtype, c["TP"], c["FP"], c["FN"], c["precision"], c["recall"]))
    return counts


def main():
    parser = ArgumentParser(description="Precision and recall of a VCF vs a truth VCF")
    parser.add_argument("--ref", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--calls", required=True)
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--include", help="only evaluate records matching this bcftools -i expression")
    args = parser.parse_args()
    evaluate(args.ref, args.truth, args.calls, args.out_prefix, args.include)


if __name__ == "__main__":
    main()
