#!/bin/bash
set -eo pipefail

set +u
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/bin/activate" /home/gling/work/conda/env-e978bebf288708a606a2e98bd44d43b1
set -u

PEAKDIR=/home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/04_called_peaks/macs2
OUTFILE=/home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/05_consensus_peaks_macs2/AR.macs2.consensus.reproducible.bed

TMPDIR=$(mktemp -d)

awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"AR_R1.macs2.peaks.cut.bed"}' "$PEAKDIR/AR_R1.macs2.peaks.cut.bed" > "$TMPDIR/R1.tagged.bed"
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"AR_R2.macs2.peaks.cut.bed"}' "$PEAKDIR/AR_R2.macs2.peaks.cut.bed" > "$TMPDIR/R2.tagged.bed"

cat "$TMPDIR/R1.tagged.bed" "$TMPDIR/R2.tagged.bed" | sort -k1,1 -k2,2n > "$TMPDIR/combined.sorted.bed"

bedtools merge -i "$TMPDIR/combined.sorted.bed" -c 4 -o distinct,count_distinct > "$TMPDIR/merged.bed"

awk 'BEGIN{OFS="\t"} $5 >= 2 {print $1,$2,$3,$4,$5}' "$TMPDIR/merged.bed" > "$OUTFILE"

N_PEAKS=$(wc -l < "$OUTFILE")
echo "Reconstructed consensus file written to: $OUTFILE"
echo "Peak count: $N_PEAKS (expected: 34406)"

if [ "$N_PEAKS" -eq 34406 ]; then
  echo "MATCH: reconstructed peak count matches original exactly."
else
  echo "WARNING: peak count does not match original (34406). Review merge logic before trusting this file."
fi

rm -rf "$TMPDIR"