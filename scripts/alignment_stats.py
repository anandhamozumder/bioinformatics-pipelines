#!/usr/bin/env python3
"""Summarize site variation and pairwise uncorrected p-distance in a DNA alignment."""
import argparse
import csv
import itertools
import sys

from fasta_qc import CANONICAL, read_fasta


def site_counts(records):
    if len(records) < 2:
        raise ValueError("At least two sequences are necessary")
    lengths = {len(seq) for _, seq in records}
    if len(lengths) != 1:
        raise ValueError("Aligned sequences must have identical lengths")
    counts = dict(invariant=0, variable=0, uninformative_missing=0,
                  parsimony_informative=0)
    for column in zip(*(seq for _, seq in records)):
        observed = [base for base in column if base in CANONICAL]
        if len(observed) < 2:
            counts["uninformative_missing"] += 1
        elif len(set(observed)) == 1:
            counts["invariant"] += 1
        else:
            counts["variable"] += 1
            if sum(observed.count(base) >= 2 for base in set(observed)) >= 2:
                counts["parsimony_informative"] += 1
    return counts


def distances(records):
    """Pairwise deletion: exclude sites with a gap or ambiguity in either sequence."""
    for (a, x), (b, y) in itertools.combinations(records, 2):
        paired = [(i, j) for i, j in zip(x, y) if i in CANONICAL and j in CANONICAL]
        n = len(paired)
        differences = sum(i != j for i, j in paired)
        yield a, b, n, differences, round(differences / n, 8) if n else "NA"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignment", help="Aligned DNA FASTA")
    parser.add_argument("--mode", choices=["sites", "pairs"], default="sites")
    args = parser.parse_args(argv)
    try:
        records = read_fasta(args.alignment)
        counts = site_counts(records)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if args.mode == "sites":
        writer.writerow(["metric", "value"])
        writer.writerow(["sequences", len(records)])
        writer.writerow(["alignment_length", len(records[0][1])])
        writer.writerows(counts.items())
    else:
        writer.writerow(["id_a", "id_b", "comparable_sites", "differences", "p_distance"])
        writer.writerows(distances(records))


if __name__ == "__main__":
    main()
