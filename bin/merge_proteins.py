#!/usr/bin/env python3
"""Concatenate protein FASTAs, prefixing each id with its sample."""
import argparse
import gzip

SEPARATOR = "::"


def open_text(path):
    with open(path, "rb") as f:
        magic = f.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("proteins", nargs="+", help="<sample>=<fasta>")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()

    seen = set()
    with open(args.output, "w") as out:
        for item in args.proteins:
            sample, path = item.split("=", 1)
            if sample in seen or SEPARATOR in sample:
                raise SystemExit(f"[ERROR] duplicate or invalid sample name: {sample}")
            seen.add(sample)
            n = 0
            with open_text(path) as f:
                for line in f:
                    if line.startswith(">"):
                        out.write(f">{sample}{SEPARATOR}{line[1:]}")
                        n += 1
                    else:
                        out.write(line if line.endswith("\n") else line + "\n")
            print(f"{sample}\t{n}")


if __name__ == "__main__":
    main()
