#!/usr/bin/env bash
# Run FastQC on one or more FASTQ inputs in a new output directory.
set -euo pipefail
if [[ $# -lt 2 ]]; then
    echo "Usage: bash workflows/read_qc.sh NEW_OUTPUT_DIRECTORY READ1.fastq.gz [READ2.fastq.gz ...]" >&2
    exit 2
fi
command -v fastqc >/dev/null || { echo "Missing required tool: fastqc" >&2; exit 2; }
out=$1
shift
for input in "$@"; do
    [[ -f "$input" ]] || { echo "Input not found: $input" >&2; exit 2; }
done
mkdir -- "$out"
fastqc --threads 1 --outdir "$out" -- "$@"
