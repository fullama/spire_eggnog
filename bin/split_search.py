#!/usr/bin/env python3
"""Split a batch's DIAMOND hits into per-sample hits and seed_orthologs files.

Hits tied for best resolve to the lowest eggNOG protein id, so a seed does not
depend on which samples were searched together.
"""
import argparse
import gzip
import os
import shutil

SEPARATOR = "::"
SEED_COLUMNS = (0, 1, 10, 11, 6, 7, 8, 9, 2, 12, 13)
FLOAT_COLUMNS = {2, 10, 11, 12, 13}


def read_header(path):
    with gzip.open(path, "rt") as f:
        lines = []
        for line in f:
            if not line.startswith("#"):
                break
            lines.append(line)
    return lines


def scatter(hits, samples, tmp):
    current, out = None, None
    with gzip.open(hits, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            sample, rest = line.split(SEPARATOR, 1)
            if sample != current:
                if sample not in samples:
                    raise SystemExit(f"[ERROR] hit for unknown sample {sample}")
                if out:
                    out.close()
                out = open(os.path.join(tmp, sample), "a")
                current = sample
            out.write(rest)
    if out:
        out.close()


def write_sample(sample, tmp, outdir, header):
    dest = os.path.join(outdir, sample, "eggnog_mapper")
    os.makedirs(dest)
    prefix = os.path.join(dest, f"{sample}.emapper")
    scattered = os.path.join(tmp, sample)
    best = {}
    with gzip.open(f"{prefix}.hits.gz", "wt") as out:
        if os.path.exists(scattered):
            with open(scattered) as f:
                for line in f:
                    out.write(line)
                    row = line.rstrip("\n").split("\t")
                    rank = (-float(row[11]), int(row[1]))
                    if row[0] not in best or rank < best[row[0]][0]:
                        best[row[0]] = (rank, row)
            os.remove(scattered)
    rows = sorted((row for _, row in best.values()), key=lambda r: (int(r[1]), r[0]))
    with gzip.open(f"{prefix}.seed_orthologs.gz", "wt") as out:
        out.writelines(header)
        for row in rows:
            out.write("\t".join(str(float(row[i])) if i in FLOAT_COLUMNS else row[i]
                                for i in SEED_COLUMNS) + "\n")
        out.write(f"## {len(rows)} queries scanned\n")
    return len(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--hits", required=True)
    parser.add_argument("--seeds", required=True)
    parser.add_argument("--samples", required=True, nargs="+")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    tmp = "scatter_tmp"
    os.makedirs(tmp)
    header = read_header(args.seeds)
    scatter(args.hits, set(args.samples), tmp)
    total = 0
    for sample in args.samples:
        n = write_sample(sample, tmp, args.outdir, header)
        total += n
        print(f"{sample}\t{n}")
    shutil.rmtree(tmp)

    with gzip.open(args.seeds, "rt") as f:
        expected = sum(1 for line in f if not line.startswith("#"))
    if total != expected:
        raise SystemExit(f"[ERROR] {total} seeds written, emapper reported {expected}")


if __name__ == "__main__":
    main()
