#!/bin/bash
#SBATCH --job-name=AR_homer_motif
#SBATCH --output=/home/gling/CR01_vs_Monocyte_AR/logs/02_homer_%j.out
#SBATCH --error=/home/gling/CR01_vs_Monocyte_AR/logs/02_homer_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=compute

set -eo pipefail

WORKDIR=/home/gling/CR01_vs_Monocyte_AR
cd "$WORKDIR"

set +u
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/bin/activate" /home/gling/work/conda/env-homer
set -u

GENOME=hg38
THREADS=8

findMotifsGenome.pl PBMC_AR_consensus.bed $GENOME 02_homer_motif/PBMC -size given -mask -p $THREADS
findMotifsGenome.pl Monocyte_AR_consensus.bed $GENOME 02_homer_motif/Monocyte -size given -mask -p $THREADS

echo "HOMER motif analysis complete for PBMC and Monocyte full consensus sets."
echo "Check knownResults.html in each output dir for ARE (Androgen Response Element) enrichment/rank/p-value."