#!/bin/bash
#SBATCH --job-name=hPBMC_s8
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step8_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/08_eugonadal_contrast.R
