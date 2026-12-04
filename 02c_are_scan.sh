#!/bin/bash
#SBATCH --job-name=AR_ARE_scan
#SBATCH --output=/home/gling/CR01_vs_Monocyte_AR/logs/02c_are_scan_%j.out
#SBATCH --error=/home/gling/CR01_vs_Monocyte_AR/logs/02c_are_scan_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=compute

set -eo pipefail

WORKDIR=/home/gling/CR01_vs_Monocyte_AR
cd "$WORKDIR"

set +u
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/bin/activate" /home/gling/work/conda/env-homer
set -u

OUTDIR=02_homer_motif
mkdir -p "$OUTDIR"

CUSTOM_MOTIF_FILE="$OUTDIR/AR_related_motifs.motif"

if [ ! -s "$CUSTOM_MOTIF_FILE" ]; then
  echo "ERROR: $CUSTOM_MOTIF_FILE not found or empty."
  exit 1
fi

echo "=== Using pre-extracted AR motif file ==="
grep ">" "$CUSTOM_MOTIF_FILE"

annotatePeaks.pl PBMC_AR_consensus.bed hg38 -mask -m "$CUSTOM_MOTIF_FILE" -mbed "$OUTDIR/PBMC_ARE_motif_positions.bed" > "$OUTDIR/PBMC_ARE_annotated_peaks.txt" 2> "$OUTDIR/PBMC_annotatePeaks.log"

echo "PBMC scan complete."

annotatePeaks.pl Monocyte_AR_consensus.bed hg38 -mask -m "$CUSTOM_MOTIF_FILE" -mbed "$OUTDIR/Monocyte_ARE_motif_positions.bed" > "$OUTDIR/Monocyte_ARE_annotated_peaks.txt" 2> "$OUTDIR/Monocyte_annotatePeaks.log"

echo "Monocyte scan complete."
echo "Calculating detection percentages..."

python3 /home/gling/CR01_vs_Monocyte_AR/calc_are_pct.py

echo "ARE scan complete."