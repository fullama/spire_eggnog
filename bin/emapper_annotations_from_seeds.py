#!/usr/bin/env python3
"""Build .emapper.annotations.gz files from `emapper.py --no_annot` seed_orthologs files.

The annotation is a pure function of the seed id, so it is joined from a
precompute of every eggNOG 7.0.0 protein, made with emapper's default annotation
options. Both sides are sorted by seed id, so the join is streamed.
"""
import argparse
import glob
import gzip
import os
import sys

ANNOT_EVALUE = 0.001
PRECOMPUTE_SPAN = 500000
SEEDS_SUFFIX = ".emapper.seed_orthologs.gz"
MAX_OPEN = 200


class Sample:
    def __init__(self, seeds_path, outdir, header):
        name = os.path.basename(seeds_path)
        if not name.endswith(SEEDS_SUFFIX):
            raise SystemExit(f"[ERROR] expected a *{SEEDS_SUFFIX} file: {seeds_path}")
        self.name = name[:-len(SEEDS_SUFFIX)]
        dest = os.path.join(outdir, self.name, "eggnog_mapper")
        os.makedirs(dest, exist_ok=True)
        self.seeds = gzip.open(seeds_path, "rt")
        self.out = gzip.open(os.path.join(dest, f"{self.name}.emapper.annotations.gz"), "wt")
        for line in header:
            if line.startswith("## ") and "emapper.py" in line:
                self.out.write(f"## built by emapper_annotations_from_seeds.py from {name}\n")
            self.out.write(line)
        self.last = -1
        self.written = self.unannotated = self.dropped = 0
        self.advance()

    def advance(self):
        for line in self.seeds:
            if line.startswith("#"):
                continue
            query, seed, evalue, score = line.rstrip("\n").split("\t")[:4]
            if seed in ("-", "ERROR") or float(evalue) > ANNOT_EVALUE:
                self.dropped += 1
                continue
            seed = int(seed)
            if seed < self.last:
                raise SystemExit(f"[ERROR] {self.name}: seeds are not sorted by id")
            self.last = seed
            self.next = (seed, query, evalue, score)
            return
        self.next = None

    def take_below(self, limit):
        rows = []
        while self.next and self.next[0] < limit:
            rows.append(self.next)
            self.advance()
        return rows

    def write(self, rows, by_seed):
        for seed, query, evalue, score in rows:
            if seed not in by_seed:
                self.unannotated += 1
                continue
            name, cells = by_seed[seed]
            self.out.write(f"{query}\t{name}\t{evalue}\t{score}\t{cells}\n")
            self.written += 1

    def close(self):
        if self.next:
            raise SystemExit(f"[ERROR] {self.name}: seed {self.next[0]} is beyond the precompute")
        self.out.write(f"## {self.written} queries annotated, {self.unannotated} with no "
                       f"annotated seed\n")
        self.out.close()
        self.seeds.close()
        print(f"[INFO] {self.name}: {self.written:,d} annotated, {self.unannotated:,d} "
              f"without annotation, {self.dropped:,d} dropped", file=sys.stderr)


def header_lines(chunk_path):
    with gzip.open(chunk_path, "rt") as f:
        lines = []
        for line in f:
            if not line.startswith("#"):
                break
            lines.append(line)
    return lines


def load_chunk(path, wanted):
    by_seed = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            query, name, _, _, cells = line.rstrip("\n").split("\t", 4)
            seed = int(query[1:])
            if seed in wanted:
                by_seed[seed] = (name, cells)
    return by_seed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("seed_orthologs", nargs="+", help=f"<sample>{SEEDS_SUFFIX}")
    parser.add_argument("--precompute-dir", required=True,
                        help="Directory of chunk_*.annotations.gz.")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    chunks = sorted(glob.glob(os.path.join(args.precompute_dir, "chunk_*.annotations.gz")))
    if not chunks:
        raise SystemExit(f"[ERROR] no chunk_*.annotations.gz under {args.precompute_dir}")
    numbers = [int(os.path.basename(c)[6:10]) for c in chunks]
    if numbers != list(range(len(chunks))):
        raise SystemExit(f"[ERROR] missing chunks under {args.precompute_dir}")
    header = header_lines(chunks[0])

    for i in range(0, len(args.seed_orthologs), MAX_OPEN):
        samples = [Sample(p, args.outdir, header) for p in args.seed_orthologs[i:i + MAX_OPEN]]
        for number, chunk in enumerate(chunks):
            rows = [s.take_below((number + 1) * PRECOMPUTE_SPAN) for s in samples]
            wanted = {r[0] for sample_rows in rows for r in sample_rows}
            if not wanted:
                continue
            by_seed = load_chunk(chunk, wanted)
            for sample, sample_rows in zip(samples, rows):
                sample.write(sample_rows, by_seed)
        for sample in samples:
            sample.close()


if __name__ == "__main__":
    main()
