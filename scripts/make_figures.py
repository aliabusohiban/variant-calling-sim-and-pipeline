"""Make the figures used in the README from the output files on CLIMB.

Run from the repository root after Parts 1 and 2 have finished:
    python scripts/make_figures.py

It reads (default paths, the same as in the README):
    Part 1   : sim/*_truth.vcf, results/*_sim/*.bam, results/*_sim/*.errors.tsv
    Part 2   : results/*_sim_pipeline/evaluation/comparison.tsv
    Real data: results/ecoli_real_pipeline/combined.tsv and bcftools/sample.bam
and writes PNG files into figures/. A figure whose input files are missing is
skipped with a warning, so the script can be run before everything has finished.

Needs matplotlib and samtools (both in the task2 environment).
"""
import csv
import logging
import math
import os
import subprocess
import tempfile
from argparse import ArgumentParser

import matplotlib
matplotlib.use("Agg")                      # draw to files, no screen needed
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.patches

from pipeline import site_depth_and_mq, WEIGHTS, HIGH, MEDIUM

# One colour per thing, used the same way in every figure (Okabe-Ito palette,
# readable with colour blindness).
COLOURS = {
    "bcftools,snippy": "#0072B2",   # found by both callers
    "bcftools": "#E69F00",          # bcftools only
    "snippy": "#009E73",            # snippy only
    "found": "#9AA1AD",             # a true SNP that was called
    "missed": "#D55E00",            # a true SNP that was missed (alarm colour)
}
GROUP_NAMES = {"bcftools,snippy": "both callers", "bcftools": "bcftools only", "snippy": "snippy only"}
GROUPS = ["bcftools,snippy", "bcftools", "snippy"]

# The four records checked by eye with samtools tview (see README).
TVIEW_SITES = [
    (1329652, "T>C SNP", "tview: real variant"),
    (19796, "G>T SNP", "tview: weak, edge of missing region"),
    (25714, "20 bp deletion", "tview: messy, reads disagree"),
    (34756, "part of a complex change", "tview: real, score too low"),
]


def style():
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
        "legend.fontsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "legend.frameon": False,
        "savefig.dpi": 200, "savefig.bbox": "tight",
    })


def have(*paths):
    missing = [p for p in paths if not os.path.exists(p)]
    for p in missing:
        logging.warning("missing %s, skipping this figure", p)
    return not missing


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def binom_cdf(k, n, p):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))


def clopper_pearson(k, n, alpha=0.05):
    """Exact 95% confidence interval for a proportion k/n (found by bisection)."""
    def solve(f):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if f(mid):
                lo = mid
            else:
                hi = mid
        return lo
    lower = 0.0 if k == 0 else solve(lambda p: 1 - binom_cdf(k - 1, n, p) < alpha / 2)
    upper = 1.0 if k == n else solve(lambda p: binom_cdf(k, n, p) > alpha / 2)
    return lower, upper


def save(fig, outdir, name):
    path = os.path.join(outdir, name)
    fig.savefig(path)
    plt.close(fig)
    print("wrote", path)


# ---------------------------------------------------------------- figure 1
def fig_part1_missed(genomes, outdir):
    """Depth and mean mapping quality at every true SNP; missed SNPs highlighted."""
    for g in genomes:
        if not have(g["ref"], g["truth"], g["bam"], g["errors"]):
            return
    fig, axes = plt.subplots(1, len(genomes), figsize=(7.2, 3.0), sharey=True)
    for ax, g in zip(axes, genomes):
        snps = []
        with open(g["truth"]) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                c = line.split("\t")
                if len(c[3]) == 1 and len(c[4]) == 1:
                    snps.append((c[0], int(c[1])))
        missed = {(r["chrom"], int(r["pos"])) for r in read_tsv(g["errors"])
                  if r["status"] == "FN" and r["type"] == "SNP"}
        with tempfile.TemporaryDirectory() as tmp:
            ev = site_depth_and_mq(g["bam"], g["ref"], set(snps), tmp)
        found_pts = [ev.get(s, (0, 0.0)) for s in snps if s not in missed]
        miss_pts = [(s, ev.get(s, (0, 0.0))) for s in snps if s in missed]
        ax.scatter([p[1] for p in found_pts], [p[0] for p in found_pts], s=9,
                   color=COLOURS["found"], alpha=0.6, linewidths=0,
                   label="called (%d)" % len(found_pts))
        ax.scatter([p[1][1] for p in miss_pts], [p[1][0] for p in miss_pts], s=60,
                   marker="X", color=COLOURS["missed"], label="missed (%d)" % len(miss_pts))
        for (chrom, pos), (dp, mq) in miss_pts:
            ax.annotate("{:,}".format(pos), (mq, dp), xytext=(6, 4), textcoords="offset points",
                        fontsize=8.5, color=COLOURS["missed"])
        ax.set_title(g["label"])
        ax.set_xlabel("mean mapping quality at the site")
        ax.set_xlim(-4, 66)
        ax.legend(loc="lower center", handletextpad=0.2)
    axes[0].set_ylabel("read depth at the site")
    axes[0].set_ylim(bottom=0)
    fig.suptitle("Part 1: the missed SNPs sit where reads map ambiguously (mapping quality near 0),\n"
                 "not where depth is low. Each point is one of the 300 true SNPs; 30x perfect reads.",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, outdir, "fig1_part1_missed_snps.png")


# ---------------------------------------------------------------- figure 2
def fig_recall(comparisons, outdir):
    """SNP recall of each call set with exact 95% confidence intervals."""
    for path in comparisons.values():
        if not have(path):
            return
    names = [("bcftools", "bcftools alone"), ("snippy", "snippy alone"),
             ("combined_all", "combined: all records"),
             ("combined_both_callers", "combined: both callers"),
             ("combined_score_ge_0.6", "combined: score ≥ 0.6")]
    fig, axes = plt.subplots(1, len(comparisons), figsize=(7.2, 2.6), sharey=True)
    for ax, (label, path) in zip(axes, comparisons.items()):
        rows = {r["call_set"]: r for r in read_tsv(path) if r["type"] == "SNP"}
        fps = 0
        for y, (key, _) in enumerate(names):
            r = rows[key]
            tp, fn, fps = int(r["TP"]), int(r["FN"]), fps + int(r["FP"])
            lo, hi = clopper_pearson(tp, tp + fn)
            ax.plot([lo, hi], [y, y], color="#333333", lw=1.2)
            ax.plot(tp / (tp + fn), y, "o", color="#333333", ms=5)
            ax.text(1.002, y, "%d/%d" % (tp, tp + fn), va="center", fontsize=8.5)
        ax.set_title(label, style="italic")
        ax.set_xlim(0.95, 1.0)
        ax.set_xlabel("SNP recall (95% CI)")
        ax.text(0.952, -0.9, "false positives: %d" % fps, fontsize=8.5, color="#555555")
    axes[0].set_yticks(range(len(names)))
    axes[0].set_yticklabels([n[1] for n in names])
    axes[0].set_ylim(len(names) - 0.5, -1.4)
    fig.suptitle("Part 2 on simulated data: the five call sets overlap within their confidence intervals",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, outdir, "fig2_sim_recall_by_callset.png")


# ---------------------------------------------------------------- figure 3
def fig_score_by_caller(rows, outdir):
    """Distribution of the trust score, one panel per caller group."""
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 5.0), sharex=True)
    bins = [i / 50 for i in range(51)]
    for ax, grp in zip(axes, GROUPS):
        scores = [float(r["score"]) for r in rows if r["callers"] == grp]
        ax.hist(scores, bins=bins, color=COLOURS[grp])
        ax.set_ylabel("records")
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
            lambda v, _: "%dk" % (v / 1000) if v >= 1000 else "%d" % v))
        ax.set_title("%s (n = %s)" % (GROUP_NAMES[grp], "{:,}".format(len(scores))),
                     color=COLOURS[grp], fontsize=10, pad=2)
        for cut in (MEDIUM, HIGH):
            ax.axvline(cut, color="#555555", ls="--", lw=0.8)
    for x, t in ((0.3, "LOW"), (0.725, "MEDIUM"), (0.925, "HIGH")):
        axes[0].text(x, 1.18, t, transform=axes[0].get_xaxis_transform(), ha="center",
                     fontsize=8.5, color="#555555")
    axes[-1].set_xlabel("trust score")
    axes[-1].set_xlim(0, 1)
    fig.suptitle(r"Real $\it{E.\ coli}$ isolate: a record found by one caller scores at most 0.65, so it is never HIGH",
                 x=0.01, ha="left", fontsize=10, y=1.02)
    fig.tight_layout()
    save(fig, outdir, "fig3_real_score_by_caller.png")


# ---------------------------------------------------------------- figure 4
def fig_af_mq(rows, outdir):
    """Allele fraction against mean mapping quality, one panel per caller group."""
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), sharex=True, sharey=True)
    for ax, grp in zip(axes, GROUPS):
        sub = [r for r in rows if r["callers"] == grp]
        ax.scatter([float(r["mq"]) for r in sub], [float(r["af"]) for r in sub], s=3,
                   alpha=0.15 if len(sub) > 5000 else 0.4, color=COLOURS[grp], linewidths=0,
                   rasterized=True)
        ax.set_title("%s (n = %s)" % (GROUP_NAMES[grp], "{:,}".format(len(sub))), color=COLOURS[grp])
        ax.set_xlabel("mean mapping quality")
        ax.set_xlim(-3, 63)
        ax.set_ylim(-0.03, 1.05)
    axes[0].set_ylabel("allele fraction (AF)")
    fig.suptitle(r"Real $\it{E.\ coli}$ isolate: read evidence behind each record (one point per record)",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, outdir, "fig4_real_af_vs_mq.png")


# ---------------------------------------------------------------- figure 5
def fig_genome(rows, bam, fai, outdir, window=10000):
    """Variants and read depth along the genome, in windows."""
    if not have(bam, fai):
        return
    with open(fai) as f:
        chrom, length = f.readline().split("\t")[:2]
    n_win = int(length) // window + 1
    depth_sum = [0] * n_win
    zero = [0] * n_win
    proc = subprocess.Popen(["samtools", "depth", "-a", "-r", chrom, bam],
                            stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        c = line.split("\t")
        w = (int(c[1]) - 1) // window
        d = int(c[2])
        depth_sum[w] += d
        if d == 0:
            zero[w] += 1
    proc.wait()
    good = [0] * n_win
    doubtful = [0] * n_win
    for r in rows:
        if r["chrom"] != chrom:
            continue
        w = (int(r["pos"]) - 1) // window
        if r["tier"] == "HIGH":
            good[w] += 1
        else:
            doubtful[w] += 1
    x = [(i + 0.5) * window / 1e6 for i in range(n_win)]
    size = [min(window, int(length) - i * window) for i in range(n_win)]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.2, 3.8), sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    high_kb = [g / window * 1000 for g in good]
    all_kb = [(g + d) / window * 1000 for g, d in zip(good, doubtful)]
    a1.fill_between(x, high_kb, step="mid", color=COLOURS["bcftools,snippy"], lw=0, label="HIGH")
    a1.fill_between(x, high_kb, all_kb, step="mid", color=COLOURS["missed"], lw=0,
                    label="MEDIUM or LOW")
    a1.set_ylabel("variants per kb")
    a2.plot(x, [depth_sum[i] / size[i] for i in range(n_win)], color="#333333", lw=0.6)
    for i in range(n_win):
        if zero[i] / size[i] > 0.5:
            a2.axvspan(i * window / 1e6, (i + 1) * window / 1e6, color="#D9D9D9", lw=0)
            a1.axvspan(i * window / 1e6, (i + 1) * window / 1e6, color="#D9D9D9", lw=0, zorder=0)
    a2.set_ylabel("mean depth")
    a2.set_ylim(bottom=0)
    a2.set_xlabel("position on K-12 (Mb), %d kb windows" % (window // 1000))
    handles, labels = a1.get_legend_handles_labels()
    handles.append(matplotlib.patches.Patch(color="#D9D9D9"))
    labels.append("no reads in most of the window")
    a1.legend(handles, labels, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, handlelength=1.2)
    a2.set_xlim(0, int(length) / 1e6)
    fig.suptitle(r"Real $\it{E.\ coli}$ isolate against K-12: variant density and read depth",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, outdir, "fig5_real_along_genome.png")


# ---------------------------------------------------------------- figure 6
def fig_tview_scores(rows, outdir):
    """The score of each record checked in tview, split into its four parts."""
    picked = []
    for pos, desc, verdict in TVIEW_SITES:
        match = [r for r in rows if int(r["pos"]) == pos]
        if not match:
            logging.warning("tview site %d not in combined.tsv, skipping it", pos)
            continue
        picked.append((pos, desc, verdict, match[0]))
    if not picked:
        return
    parts = [("agreement", "#0072B2"), ("allele fraction", "#56B4E9"),
             ("depth", "#CC79A7"), ("mapping quality", "#7F7F7F")]
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    for y, (pos, desc, verdict, r) in enumerate(picked):
        vals = [WEIGHTS["agree"] * (1.0 if int(r["ncallers"]) == 2 else 0.0),
                WEIGHTS["af"] * float(r["af"]),
                WEIGHTS["depth"] * float(r["depth_ok"]),
                WEIGHTS["mq"] * min(float(r["mq"]) / 60.0, 1.0)]
        left = 0.0
        for v, (name, col) in zip(vals, parts):
            ax.barh(y, v, left=left, color=col, height=0.6, label=name if y == 0 else None)
            left += v
        ax.text(1.02, y, "%.2f  %s" % (float(r["score"]), verdict), va="center", fontsize=8.5,
                transform=ax.get_yaxis_transform())
    for cut in (MEDIUM, HIGH):
        ax.axvline(cut, color="#555555", ls="--", lw=0.8, zorder=0)
    ax.set_yticks(range(len(picked)))
    ax.set_yticklabels(["{:,}  {}".format(p[0], p[1]) for p in picked])
    ax.invert_yaxis()
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("trust score (dashed lines: MEDIUM 0.6, HIGH 0.85)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, handlelength=1, columnspacing=1)
    ax.set_title(r"Real $\it{E.\ coli}$ isolate: the four records checked in tview, score split into its parts",
                 pad=24)
    fig.tight_layout()
    save(fig, outdir, "fig6_tview_records.png")


def main():
    parser = ArgumentParser(description="Make the README figures from the results on CLIMB")
    parser.add_argument("--outdir", default="figures", help="where to write the PNGs [%(default)s]")
    parser.add_argument("--real_dir", default="results/ecoli_real_pipeline",
                        help="pipeline output folder for the real isolate [%(default)s]")
    args = parser.parse_args()
    logging.basicConfig(format="%(asctime)s [%(levelname)s]: %(message)s", level=logging.INFO)
    os.makedirs(args.outdir, exist_ok=True)
    style()

    genomes = [
        {"label": r"$\it{E.\ coli}$ K-12", "ref": "data/EcoliK12-MG1655.fasta", "truth": "sim/ecoli_truth.vcf",
         "bam": "results/ecoli_sim/ecoli_sim.bam", "errors": "results/ecoli_sim/ecoli_sim.bcftools.errors.tsv"},
        {"label": r"$\it{P.\ falciparum}$ chromosome 11", "ref": "data/NC_037282.1.fasta", "truth": "sim/pf_truth.vcf",
         "bam": "results/pf_sim/pf_sim.bam", "errors": "results/pf_sim/pf_sim.bcftools.errors.tsv"},
    ]
    fig_part1_missed(genomes, args.outdir)
    fig_recall({"E. coli": "results/ecoli_sim_pipeline/evaluation/comparison.tsv",
                "P. falciparum": "results/pf_sim_pipeline/evaluation/comparison.tsv"}, args.outdir)

    tsv = os.path.join(args.real_dir, "combined.tsv")
    if have(tsv):
        rows = read_tsv(tsv)
        fig_score_by_caller(rows, args.outdir)
        fig_af_mq(rows, args.outdir)
        fig_genome(rows, os.path.join(args.real_dir, "bcftools", "sample.bam"),
                   os.path.join(args.real_dir, "ref.fa.fai"), args.outdir)
        fig_tview_scores(rows, args.outdir)


if __name__ == "__main__":
    main()
