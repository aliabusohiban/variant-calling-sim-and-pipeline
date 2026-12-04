"""Is the combined VCF better than either caller alone? (Part 2, simulated data)

Runs evaluate_calls.evaluate() on five call sets from one pipeline output
directory, against the truth VCF, and prints one table:
  bcftools only, snippy only,
  combined (all records = union of both callers),
  combined, found by both callers (intersection),
  combined, TIER HIGH or MEDIUM (score >= 0.6).

Example:
    python scripts/compare_callers.py --ref data/EcoliK12-MG1655.fasta \
        --truth sim/ecoli_truth.vcf --pipeline_dir results/ecoli_sim_pipeline
"""
import os
from argparse import ArgumentParser

from evaluate_calls import evaluate


def main():
    parser = ArgumentParser(description="Compare single callers with the combined VCF")
    parser.add_argument("--ref", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--pipeline_dir", required=True)
    args = parser.parse_args()

    d = args.pipeline_dir
    outdir = os.path.join(d, "evaluation")
    os.makedirs(outdir, exist_ok=True)
    call_sets = [
        ("bcftools", os.path.join(d, "bcftools.norm.vcf.gz"), None),
        ("snippy", os.path.join(d, "snippy.norm.vcf.gz"), None),
        ("combined_all", os.path.join(d, "combined.vcf.gz"), None),
        ("combined_both_callers", os.path.join(d, "combined.vcf.gz"), "INFO/NCALLERS=2"),
        ("combined_score_ge_0.6", os.path.join(d, "combined.vcf.gz"), 'INFO/TIER="HIGH" || INFO/TIER="MEDIUM"'),
    ]
    lines = ["call_set\ttype\tTP\tFP\tFN\tprecision\trecall"]
    print("%-24s %-6s %5s %5s %5s %10s %8s" % ("call set", "type", "TP", "FP", "FN", "precision", "recall"))
    for name, vcf, include in call_sets:
        counts = evaluate(args.ref, args.truth, vcf, os.path.join(outdir, name), include, verbose=False)
        for vtype in ["SNP", "INDEL"]:
            c = counts[vtype]
            print("%-24s %-6s %5d %5d %5d %10.4f %8.4f"
                  % (name, vtype, c["TP"], c["FP"], c["FN"], c["precision"], c["recall"]))
            lines.append("%s\t%s\t%d\t%d\t%d\t%.4f\t%.4f"
                         % (name, vtype, c["TP"], c["FP"], c["FN"], c["precision"], c["recall"]))
    with open(os.path.join(outdir, "comparison.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("Table written to", os.path.join(outdir, "comparison.tsv"))


if __name__ == "__main__":
    main()
