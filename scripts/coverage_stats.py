#!/usr/bin/env python3
"""Mean, quartiles and median target depth from mosdepth output, before and after UMI collapsing.

Reads <prefix>.mosdepth.summary.txt (mean, 'total_region' row) and <prefix>.mosdepth.region.dist.txt.
Each 'total' line of region.dist.txt is: total <depth> <fraction of target bases with depth >= that value>.
The median (Q2) is the highest depth at which at least 50% of target bases are still covered;
Q1 uses 75% and Q3 uses 25%. mosdepth rounds the fractions to 2 decimals, so quartiles are
approximate (about 1% resolution).
"""
import argparse


def read_mean(prefix):
    with open(f"{prefix}.mosdepth.summary.txt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "total_region":
                return float(f[3])
    raise SystemExit(f"no total_region row in {prefix}.mosdepth.summary.txt (was mosdepth run with --by?)")


def read_dist(prefix):
    dist = {}
    with open(f"{prefix}.mosdepth.region.dist.txt") as fh:
        for line in fh:
            contig, depth, frac = line.rstrip("\n").split("\t")
            if contig == "total":
                dist[int(depth)] = float(frac)
    if not dist:
        raise SystemExit(f"no 'total' lines in {prefix}.mosdepth.region.dist.txt")
    return dist


def depth_at(dist, frac):
    """Highest depth whose cumulative fraction is still >= frac (independent of line order)."""
    return max(d for d, f in dist.items() if f >= frac)


def fold(a, b):
    return f"{a / b:.2f}" if b else "NA"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--library", default="NA")
    ap.add_argument("--targets", default="NA", help="label for the target set (e.g. BED file name)")
    ap.add_argument("--before", required=True, metavar="PREFIX", help="mosdepth prefix, reads before UMI collapsing")
    ap.add_argument("--after", required=True, metavar="PREFIX", help="mosdepth prefix, consensus reads")
    ap.add_argument("--thresholds", default="1,10,20,50,100,500")
    ap.add_argument("--out", required=True, help="long table: one row per sample and kind")
    ap.add_argument("--out-wide", required=True, help="wide table: one row per sample, before vs after")
    a = ap.parse_args()
    thr = [int(t) for t in a.thresholds.split(",")]

    stats = {}
    long_rows = ["\t".join(["sample", "kind", "mean", "q1", "median", "q3"] + [f"pct_ge_{t}x" for t in thr])]
    for kind, prefix in (("before_umi", a.before), ("after_umi", a.after)):
        mean, dist = read_mean(prefix), read_dist(prefix)
        q1, med, q3 = depth_at(dist, 0.75), depth_at(dist, 0.50), depth_at(dist, 0.25)
        stats[kind] = (mean, med)
        row = [a.sample, kind, f"{mean:.2f}", q1, med, q3] + [f"{100 * dist.get(t, 0.0):.1f}" for t in thr]
        long_rows.append("\t".join(str(x) for x in row))
    with open(a.out, "w") as fh:
        fh.write("\n".join(long_rows) + "\n")

    (mb, medb), (ma, meda) = stats["before_umi"], stats["after_umi"]
    wide_header = ["sample", "library", "targets", "mean_before", "mean_after", "median_before",
                   "median_after", "mean_fold", "median_fold"]
    wide_row = [a.sample, a.library, a.targets, f"{mb:.2f}", f"{ma:.2f}", medb, meda, fold(mb, ma), fold(medb, meda)]
    with open(a.out_wide, "w") as fh:
        fh.write("\t".join(wide_header) + "\n" + "\t".join(str(x) for x in wide_row) + "\n")


if __name__ == "__main__":
    main()
