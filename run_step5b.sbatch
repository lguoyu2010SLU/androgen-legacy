#!/bin/bash
#SBATCH --job-name=hPBMC_s5b
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step5b_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/05b_soupx_DE.R
