#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"; IN=$PWD/input/all_receptors.fasta; OUT=${1:-tree}; mkdir -p "$OUT"; cd "$OUT"
mafft --localpair --maxiterate 1000 --thread 7 --threadit 0 --quiet "$IN" > aln.fasta
trimal -in aln.fasta -out aln_trim.fasta -gappyout
iqtree -s aln_trim.fasta -m MFP -B 1000 -alrt 1000 -T 7 --seed 7 --prefix all -redo > /dev/null
