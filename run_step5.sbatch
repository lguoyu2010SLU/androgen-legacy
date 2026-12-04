#!/bin/bash
#SBATCH --job-name=hPBMC_s5
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step5_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/05_DE.R
