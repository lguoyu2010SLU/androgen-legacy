#!/bin/bash
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH -o /home/gling/scRNA_h_Claude/logs/step10v2_%j.log
export PATH=$HOME/.conda/envs/scrna/bin:$PATH
cd /home/gling/scRNA_h_Claude
Rscript /home/gling/scRNA_h_Claude/scripts/10_response_classes_v2.R
