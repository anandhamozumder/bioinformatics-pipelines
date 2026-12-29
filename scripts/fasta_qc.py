#!/usr/bin/env python3
"""Report length, GC content and ambiguity for DNA FASTA sequences."""
import argparse
import csv
import sys
from pathlib import Path

DNA = set("ACGTRYSWKMBDHVN-")
CANONICAL = set("ACGT")


def read_fasta(path):
    """Return (identifier, sequence) records; reject malformed FASTA."""
    records = []
    seen = set()
    name = None
    parts = []

    def finish():
        if name is None:
            return
        seq = "".join(parts).upper()
        if not seq:
            raise ValueError(f"Empty sequence: {name}")
        invalid = set(seq) - DNA
        if invalid:
            raise ValueError(f"Invalid DNA symbols in {name}: {''.join(sorted(invalid))}")
        records.append((name, seq))

    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                header = line[1:].split()
                if not header:
                    raise ValueError(f"Empty FASTA header on line {number}")
                name = header[0]
                if name in seen:
                    raise ValueError(f"Duplicate FASTA ID: {name}")
                seen.add(name)
                parts = []
            elif name is None:
                raise ValueError(f"Sequence before first header on line {number}")
            else:
                parts.append("".join(line.split()))
        finish()
    if not records:
        raise ValueError("No FASTA records found")
    return records


def summarize(name, seq):
    ungapped = len(seq) - seq.count("-")
    canonical = sum(base in CANONICAL for base in seq)
    gc = seq.count("G") + seq.count("C")
    # GC denominator excludes gaps and IUPAC ambiguous symbols.
    return (
        name, len(seq), ungapped, canonical,
        ungapped - canonical, seq.count("-"),
        round(100 * gc / canonical, 4) if canonical else "NA",
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", help="DNA FASTA input (aligned or unaligned)")
    args = parser.parse_args(argv)
    try:
        records = read_fasta(args.fasta)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "alignment_length", "ungapped_length", "canonical_bases",
                     "ambiguous_bases", "gap_bases", "gc_percent"])
    writer.writerows(summarize(name, seq) for name, seq in records)


if __name__ == "__main__":
    main()
