#!/bin/bash
#SBATCH --job-name=Mono_SEACR
#SBATCH --output=/home/gling/CR01_vs_Monocyte_AR/logs/seacr_monocyte_%j.out
#SBATCH --error=/home/gling/CR01_vs_Monocyte_AR/logs/seacr_monocyte_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --partition=compute

set -eo pipefail

WORKDIR=/home/gling/AR_Monocyte/OUTDIR_AR_Monocyte/03_peak_calling/01_bam_to_bedgraph
OUTDIR=/home/gling/CR01_vs_Monocyte_AR/03_seacr_monocyte
mkdir -p "$OUTDIR"

set +u
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/bin/activate" /home/gling/work/conda/env-e978bebf288708a606a2e98bd44d43b1
set -u

cd "$WORKDIR"

echo "=== Calling SEACR: AR_R1 vs igg_cr2 ==="
SEACR_1.3.sh AR_R1.sorted.bedGraph igg_cr2_R1.sorted.bedGraph norm stringent "$OUTDIR/AR_R1.seacr"

echo "=== Calling SEACR: AR_R2 vs igg_cr4 ==="
SEACR_1.3.sh AR_R2.sorted.bedGraph igg_cr4_R1.sorted.bedGraph norm stringent "$OUTDIR/AR_R2.seacr"

echo "=== Calling SEACR: AR_R3 vs igg_cr4 ==="
SEACR_1.3.sh AR_R3.sorted.bedGraph igg_cr4_R1.sorted.bedGraph norm stringent "$OUTDIR/AR_R3.seacr"

echo ""
echo "SEACR peak calling complete for all 3 Monocyte replicates."
echo "Peak counts:"
wc -l "$OUTDIR"/AR_R1.seacr.auc.threshold.merge.bed "$OUTDIR"/AR_R2.seacr.auc.threshold.merge.bed "$OUTDIR"/AR_R3.seacr.auc.threshold.merge.bed