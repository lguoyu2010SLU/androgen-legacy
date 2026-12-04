#!/bin/bash
#SBATCH --job-name=AR_overlap_PBMC_Mono
#SBATCH --output=/home/gling/CR01_vs_Monocyte_AR/logs/01_overlap_%j.out
#SBATCH --error=/home/gling/CR01_vs_Monocyte_AR/logs/01_overlap_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=compute

set -eo pipefail

WORKDIR=/home/gling/CR01_vs_Monocyte_AR
cd "$WORKDIR"

set +u
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/bin/activate" /home/gling/work/conda/env-e978bebf288708a606a2e98bd44d43b1
set -u

PBMC=PBMC_AR_consensus.bed
MONO=Monocyte_AR_consensus.bed
OUTDIR=01_overlap
mkdir -p "$OUTDIR"

cut -f1-3 "$PBMC" | sort -k1,1 -k2,2n > "$OUTDIR/PBMC.sorted.bed"
cut -f1-3 "$MONO" | sort -k1,1 -k2,2n > "$OUTDIR/Monocyte.sorted.bed"

N_PBMC=$(wc -l < "$OUTDIR/PBMC.sorted.bed")
N_MONO=$(wc -l < "$OUTDIR/Monocyte.sorted.bed")

bedtools intersect -u -a "$OUTDIR/PBMC.sorted.bed" -b "$OUTDIR/Monocyte.sorted.bed" > "$OUTDIR/PBMC_peaks_overlapping_Monocyte.bed"
bedtools intersect -u -a "$OUTDIR/Monocyte.sorted.bed" -b "$OUTDIR/PBMC.sorted.bed" > "$OUTDIR/Monocyte_peaks_overlapping_PBMC.bed"
bedtools intersect -v -a "$OUTDIR/PBMC.sorted.bed" -b "$OUTDIR/Monocyte.sorted.bed" > "$OUTDIR/PBMC_specific.bed"
bedtools intersect -v -a "$OUTDIR/Monocyte.sorted.bed" -b "$OUTDIR/PBMC.sorted.bed" > "$OUTDIR/Monocyte_specific.bed"

cat "$OUTDIR/PBMC.sorted.bed" "$OUTDIR/Monocyte.sorted.bed" | sort -k1,1 -k2,2n | bedtools merge -i - > "$OUTDIR/AR_union_merged.bed"

bedtools jaccard -a "$OUTDIR/PBMC.sorted.bed" -b "$OUTDIR/Monocyte.sorted.bed" > "$OUTDIR/jaccard_stats.txt"

N_SHARED_PBMC=$(wc -l < "$OUTDIR/PBMC_peaks_overlapping_Monocyte.bed")
N_SHARED_MONO=$(wc -l < "$OUTDIR/Monocyte_peaks_overlapping_PBMC.bed")
N_PBMC_SPEC=$(wc -l < "$OUTDIR/PBMC_specific.bed")
N_MONO_SPEC=$(wc -l < "$OUTDIR/Monocyte_specific.bed")
N_UNION=$(wc -l < "$OUTDIR/AR_union_merged.bed")

{
  echo "=== AR Peak Overlap Summary: PBMC vs Monocyte ==="
  echo "PBMC total consensus peaks:      $N_PBMC"
  echo "Monocyte total consensus peaks:  $N_MONO"
  echo ""
  echo "PBMC peaks overlapping Monocyte:    $N_SHARED_PBMC ($(awk -v a=$N_SHARED_PBMC -v b=$N_PBMC 'BEGIN{printf "%.1f%%", 100*a/b}'))"
  echo "Monocyte peaks overlapping PBMC:    $N_SHARED_MONO ($(awk -v a=$N_SHARED_MONO -v b=$N_MONO 'BEGIN{printf "%.1f%%", 100*a/b}'))"
  echo "PBMC-specific (no Monocyte overlap): $N_PBMC_SPEC"
  echo "Monocyte-specific (no PBMC overlap): $N_MONO_SPEC"
  echo "Union (merged, non-redundant):       $N_UNION"
  echo ""
  echo "--- bedtools jaccard ---"
  cat "$OUTDIR/jaccard_stats.txt"
} | tee "$OUTDIR/overlap_summary.txt"

echo "Overlap analysis complete. See $OUTDIR/overlap_summary.txt"