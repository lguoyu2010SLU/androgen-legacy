#!/bin/bash
#SBATCH --job-name=hPBMC_s3
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/home/gling/scRNA_h_Claude/logs/step3_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript scripts/03_cluster.R
