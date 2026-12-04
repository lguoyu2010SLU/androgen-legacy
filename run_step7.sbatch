#!/bin/bash
#SBATCH --job-name=hPBMC_fig
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step7_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/07_pub_figures.R
