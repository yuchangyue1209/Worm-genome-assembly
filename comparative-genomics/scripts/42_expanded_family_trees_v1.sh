#!/usr/bin/env bash
# Gene trees for the Fig. 3a families from the per-family FASTA files written by
# 41_audit_expanded_families_v1.py (<audit_dir>/trees/<OG>.faa).
# MAFFT alignment -> trimAl (-automated1, skipped if trimal is not installed)
# -> IQ-TREE (ModelFinder, 1000 UFBoot). Outputs go next to the FASTA files.
# Usage: bash 42_expanded_family_trees_v1.sh <audit_dir>/trees [threads]
set -euo pipefail
dir=${1:?give the trees/ folder}
threads=${2:-8}
IQ=$(command -v iqtree2 || command -v iqtree || true)
[ -n "$IQ" ] || { echo "IQ-TREE not found"; exit 1; }
command -v mafft >/dev/null || { echo "mafft not found"; exit 1; }

for fa in "$dir"/OG*.faa; do
  og=$(basename "$fa" .faa)
  n=$(grep -c '>' "$fa")
  if [ "$n" -lt 4 ]; then echo "$og: $n sequences, skipped"; continue; fi
  [ -s "$dir/$og.aln" ] || mafft --auto --thread "$threads" --quiet "$fa" > "$dir/$og.aln"
  aln="$dir/$og.aln"
  if command -v trimal >/dev/null; then
    [ -s "$dir/$og.trim.aln" ] || trimal -in "$aln" -out "$dir/$og.trim.aln" -automated1
    aln="$dir/$og.trim.aln"
  fi
  if [ ! -s "$dir/$og.treefile" ]; then
    if "$IQ" --version 2>/dev/null | grep -q 'version 1\.'; then
      "$IQ" -s "$aln" -m MFP -bb 1000 -nt "$threads" -pre "$dir/$og" -quiet
    else
      "$IQ" -s "$aln" -m MFP -B 1000 -T "$threads" --prefix "$dir/$og" --quiet
    fi
  fi
  echo "$og: $n sequences -> $dir/$og.treefile"
done
