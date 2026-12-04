#!/bin/bash
#SBATCH --job-name=AR_homer_subsets
#SBATCH --output=/home/gling/CR01_vs_Monocyte_AR/logs/02b_homer_subsets_%j.out
#SBATCH --error=/home/gling/CR01_vs_Monocyte_AR/logs/02b_homer_subsets_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=compute

# Optional follow-up: run this AFTER 01_overlap_concordance.sh completes, since it
# depends on PBMC_specific.bed / Monocyte_specific.bed / PBMC_peaks_overlapping_Monocyte.bed
# Useful to see whether ARE enrichment is stronger in shared vs condition-specific peaks.

set -euo pipefail

WORKDIR=/home/gling/CR01_vs_Monocyte_AR
cd "$WORKDIR"

source $(conda info --json | awk '/conda_prefix/ { gsub(/"|,/, "", $2); print $2 }')/bin/activate \
  /home/gling/work/conda/env-homer

GENOME=hg38
THREADS=8

mkdir -p 02_homer_motif/PBMC_specific 02_homer_motif/Monocyte_specific 02_homer_motif/Shared

findMotifsGenome.pl 01_overlap/PBMC_specific.bed $GENOME 02_homer_motif/PBMC_specific \
  -size given -mask -p $THREADS

findMotifsGenome.pl 01_overlap/Monocyte_specific.bed $GENOME 02_homer_motif/Monocyte_specific \
  -size given -mask -p $THREADS

findMotifsGenome.pl 01_overlap/PBMC_peaks_overlapping_Monocyte.bed $GENOME 02_homer_motif/Shared \
  -size given -mask -p $THREADS

echo "HOMER subset motif analysis complete: PBMC-specific, Monocyte-specific, and Shared peak sets."
