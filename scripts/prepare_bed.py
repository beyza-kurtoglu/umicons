#!/usr/bin/env python3
"""Make a BED whose contig names match the reference, or a whole-genome BED if no BED is given.

Contig names are resolved in this order:
  1. exact match with a contig in the reference .fai
  2. with/without a 'chr' prefix (chr1 <-> 1), and M/MT/chrM/chrMT for the mitochondrion
  3. an optional two-column map (bed_name <TAB> reference_name)
Lines whose contig cannot be resolved are dropped and reported.
"""
import argparse
import sys

MITO = ["chrM", "chrMT", "M", "MT"]
SKIP = ("#", "track", "browser")


def load_fai(path):
    contigs = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                contigs[f[0]] = int(f[1])
    return contigs


def load_map(path):
    cmap = {}
    if path:
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and not line.startswith("#"):
                    cmap[f[0]] = f[1]
    return cmap


def resolve(name, contigs, cmap):
    cands = [name, name[3:] if name.startswith("chr") else "chr" + name]
    if name in MITO:
        cands += MITO
    for c in cands:
        if c in contigs:
            return c
    for key in (name, "chr" + name if not name.startswith("chr") else name[3:]):
        mapped = cmap.get(key)
        if mapped in contigs:
            return mapped
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fai", required=True, help="reference .fai")
    ap.add_argument("--bed", help="target BED; if omitted a whole-genome BED is written")
    ap.add_argument("--map", help="optional contig name map (bed_name<TAB>reference_name)")
    ap.add_argument("--min-contig-length", type=int, default=5_000_000,
                    help="whole-genome mode: only contigs at least this long")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    contigs = load_fai(a.fai)

    if not a.bed:
        keep = [(c, n) for c, n in contigs.items() if n >= a.min_contig_length]
        if not keep:
            sys.exit(f"no contig >= {a.min_contig_length} bp in {a.fai}")
        with open(a.out, "w") as out:
            for c, n in keep:
                out.write(f"{c}\t0\t{n}\n")
        print(f"whole-genome mode: {len(keep)} contigs", file=sys.stderr)
        return

    cmap = load_map(a.map)
    cache, dropped = {}, {}
    kept = past_end = 0
    with open(a.bed) as fh, open(a.out, "w") as out:
        for line in fh:
            if not line.strip() or line.startswith(SKIP):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                f = line.split()
            if len(f) < 3:
                continue
            name = f[0]
            if name not in cache:
                cache[name] = resolve(name, contigs, cmap)
            new = cache[name]
            if new is None:
                dropped[name] = dropped.get(name, 0) + 1
                continue
            f[0] = new
            try:
                if int(f[2]) > contigs[new]:
                    past_end += 1
            except ValueError:
                pass
            out.write("\t".join(f) + "\n")
            kept += 1

    ndrop = sum(dropped.values())
    print(f"{a.bed}: kept {kept} regions, dropped {ndrop}", file=sys.stderr)
    if dropped:
        shown = ", ".join(sorted(dropped)[:10])
        print(f"  contigs not found in the reference: {shown}", file=sys.stderr)
    if past_end:
        print(f"  WARNING: {past_end} regions end beyond their contig length; "
              f"is the BED from the same genome build as the reference?", file=sys.stderr)
    if kept == 0:
        ex_bed = ", ".join(sorted(dropped)[:3])
        ex_ref = ", ".join(list(contigs)[:3])
        sys.exit(f"no BED region matched the reference. BED contigs look like: {ex_bed}; "
                 f"reference contigs look like: {ex_ref}. Provide --map / contig_map.")


if __name__ == "__main__":
    main()
