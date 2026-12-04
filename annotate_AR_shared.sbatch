#!/bin/bash
#SBATCH --job-name=AR_shared_genes
#SBATCH --output=AR_shared_%j.out
#SBATCH --error=AR_shared_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2

cd /home/gling/histone/motif_analysis

R_BIN=/home/gling/work/conda/env-r-chipseeker/bin/Rscript

echo "Node: $(hostname)"
date

"$R_BIN" --vanilla annotate_AR_shared.R

echo "Annotation finished"
date