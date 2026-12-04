#!/bin/bash
#SBATCH --job-name=hPBMC_fig
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/fig_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/fig_annotation.R
