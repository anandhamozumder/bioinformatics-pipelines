#!/usr/bin/env bash
# Align nucleotide FASTA using MAFFT and infer an ML tree with IQ-TREE 2.
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: bash workflows/phylogeny.sh INPUT.fasta NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
input=$1
out=$2
[[ -f "$input" ]] || { echo "Input not found: $input" >&2; exit 2; }
for tool in mafft iqtree2 python3; do
    command -v "$tool" >/dev/null || { echo "Missing required tool: $tool" >&2; exit 2; }
done
# Resolve absolute paths to avoid option-like names and changing directories.
input=$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$input")
out=$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$out")
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -- "$out"
python3 "$root/scripts/fasta_qc.py" "$input" > "$out/input_qc.csv"
mafft --auto --thread 1 "$input" > "$out/alignment.fasta" 2> "$out/mafft.log"
python3 "$root/scripts/alignment_stats.py" "$out/alignment.fasta" --mode sites > "$out/site_stats.csv"
iqtree2 -s "$out/alignment.fasta" -st DNA -m MFP -B 1000 -T 1 -seed 42 -pre "$out/tree"
echo "Results: $out"
