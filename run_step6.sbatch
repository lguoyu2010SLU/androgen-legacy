#!/bin/bash
#SBATCH --job-name=hPBMC_s6
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step6_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/06_final_DE_GSEA.R
