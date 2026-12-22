#!/usr/bin/env python3
"""Build a .emapper.annotations.gz from an `emapper.py --no_annot` seed_orthologs file.

The annotation is a pure function of the seed id, so it is joined from a
precompute of every eggNOG 7.0.0 protein, made with emapper's default annotation
options.
"""
import argparse
import glob
import gzip
import os
import sys

ANNOT_EVALUE = 0.001
PRECOMPUTE_SPAN = 500000


def parse_args(args):
    parser = argparse.ArgumentParser()
    parser.add_argument("seed_orthologs", help="<sample>.emapper.seed_orthologs.gz")
    parser.add_argument("--precompute-dir", required=True,
                        help="Directory of chunk_*.annotations.gz.")
    parser.add_argument("-o", "--output", required=True,
                        help="Output path, gzipped if it ends in .gz.")
    return parser.parse_args(args)


def read_seed_orthologs(path):
    kept = []
    dropped = {"error_seed": 0, "non_integer_seed_id": 0, "evalue_above_threshold": 0}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            spl = line.rstrip("\n").split("\t")
            if spl[1] in ("-", "ERROR"):
                dropped["error_seed"] += 1
                continue
            try:
                seed_id = int(spl[1])
            except ValueError:
                dropped["non_integer_seed_id"] += 1
                continue
            if float(spl[2]) > ANNOT_EVALUE:
                dropped["evalue_above_threshold"] += 1
                continue
            kept.append((seed_id, spl[0], spl[2], spl[3]))
    kept.sort(key=lambda r: (r[0], r[1]))
    return kept, dropped


def header_lines(chunk_path, seeds_path):
    out = []
    with gzip.open(chunk_path, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                break
            if line.startswith("## ") and "emapper.py" in line:
                out.append(f"## built by emapper_annotations_from_seeds.py "
                           f"from {os.path.basename(seeds_path)}\n")
            out.append(line)
    return out


def main():
    args = parse_args(sys.argv[1:])
    chunks = sorted(glob.glob(os.path.join(args.precompute_dir,
                                           "chunk_*.annotations.gz")))
    if not chunks:
        sys.exit(f"[ERROR] no chunk_*.annotations.gz under {args.precompute_dir}")

    kept, dropped = read_seed_orthologs(args.seed_orthologs)
    wanted = {seed_id for seed_id, _, _, _ in kept}
    print(f"[INFO] {len(kept):,d} seeds kept, dropped {dropped}", file=sys.stderr)

    by_seed = {}
    for chunk in chunks:
        lo = int(os.path.basename(chunk)[6:10]) * PRECOMPUTE_SPAN
        if not any(lo <= s < lo + PRECOMPUTE_SPAN for s in wanted):
            continue
        with gzip.open(chunk, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                spl = line.rstrip("\n").split("\t")
                seed_id = int(spl[0][1:])
                if seed_id in wanted:
                    by_seed[seed_id] = (spl[1], spl[4:22])

    opener = gzip.open if args.output.endswith(".gz") else open
    written = unannotated = 0
    with opener(args.output, "wt") as out:
        out.writelines(header_lines(chunks[0], args.seed_orthologs))
        for seed_id, query, evalue, score in kept:
            if seed_id not in by_seed:
                unannotated += 1
                continue
            seed, cells = by_seed[seed_id]
            out.write("\t".join([query, seed, evalue, score] + cells) + "\n")
            written += 1
        out.write(f"## {written} queries annotated, {unannotated} with no "
                  f"annotated seed\n")

    print(f"[INFO] wrote {written:,d} rows to {args.output} "
          f"({unannotated:,d} seeds had no annotation)", file=sys.stderr)


if __name__ == "__main__":
    main()
