#!/bin/bash
## Step 13c (CUT&RUN): peak overlaps (Fig 4C, 4F), cross-mark correlation (Supp Fig 5), signal tracks (Fig 4D-E, bivalent loci),
## and collection of existing CUT&RUN result files (Fig 6A per-site ratios, HOMER, ChIPseeker/GO/KEGG for the 958-site set).
## Submit with:  sbatch --mem=32G --cpus-per-task=8 --time=03:00:00 -o logs/step13c_%j.log scripts/13c_cutrun_signal.sh
set -u
OUT=/home/gling/scRNA_h_Claude/results/13_cutrun; mkdir -p $OUT/existing $OUT/tmp
cd $OUT
DT=/home/gling/work/conda/env-0d01150023c68e439ebff3eb959d98bf/bin
BT=$(ls /home/gling/work/conda/*/bin/bedtools 2>/dev/null | head -1)
echo "deeptools: $DT"; echo "bedtools: $BT"
pick() { for g in "$@"; do for f in $g; do [ -s "$f" ] && { echo "$f"; return; }; done; done; echo ""; }
STD='^chr([0-9]+|X|Y)\b'

## ---------------- inputs ----------------
FRESH_AR=/home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/05_consensus_peaks_macs2/AR.macs2.consensus.reproducible.bed
H=/home/gling/histone/CR3v1_H3K4me3
K4_PK=$(pick "$H/OUTDIR_EU_H3K4me3_IgG2only/03_peak_calling/05_consensus_peaks/*.bed" "$H/OUTDIR_EU_H3K4me3/03_peak_calling/05_consensus_peaks/*.bed" "$H/OUTDIR_EU_H3K4me3*/03_peak_calling/04_called_peaks/*/*.bed")
K27_PK=$(pick "$H/OUTDIR_EU_H3K27me3/03_peak_calling/05_consensus_peaks/*.bed" "$H/OUTDIR_EU_H3K27me3/03_peak_calling/04_called_peaks/*/*.bed")
MONO=$(pick "/home/gling/histone/monocyte/*AR*consensus*.bed" "/home/gling/scRNA_h_Claude/ref/monocyte_AR_consensus_from_SuppTable7.bed")
BW_AR=$(ls /home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/03_bed_to_bigwig/AR*.bigWig 2>/dev/null)
BW_IGG=$(ls /home/gling/CR01/OUTDIR_CR01_AR/03_peak_calling/03_bed_to_bigwig/IgG*.bigWig 2>/dev/null | head -1)
BW_K4=$(ls $H/OUTDIR_EU_H3K4me3/03_peak_calling/03_bed_to_bigwig/H3K4me3_R*.bigWig 2>/dev/null)
BW_K27=$(ls $H/OUTDIR_EU_H3K27me3/03_peak_calling/03_bed_to_bigwig/H3K27me3_R*.bigWig 2>/dev/null)
{ echo "FRESH_AR=$FRESH_AR"; echo "K4_PK=$K4_PK"; echo "K27_PK=$K27_PK"; echo "MONO=$MONO"
  echo "BW_AR=$BW_AR"; echo "BW_IGG=$BW_IGG"; echo "BW_K4=$BW_K4"; echo "BW_K27=$BW_K27"; } | tee inputs_used.txt

## ---------------- Figure 4C: AR peaks with H3K4me3 and/or H3K27me3 (fresh eugonadal PBMCs) ----------------
grep -E "$STD" $FRESH_AR | cut -f1-3 | sort -k1,1 -k2,2n > tmp/ar.bed
grep -E "$STD" $K4_PK | cut -f1-3 | sort -k1,1 -k2,2n > tmp/k4.bed
grep -E "$STD" $K27_PK | cut -f1-3 | sort -k1,1 -k2,2n > tmp/k27.bed
$BT intersect -u -a tmp/ar.bed -b tmp/k4.bed > tmp/ar_k4.bed
$BT intersect -u -a tmp/ar.bed -b tmp/k27.bed > tmp/ar_k27.bed
both=$($BT intersect -u -a tmp/ar_k4.bed -b tmp/k27.bed | wc -l)
k4=$(wc -l < tmp/ar_k4.bed); k27=$(wc -l < tmp/ar_k27.bed); ar=$(wc -l < tmp/ar.bed)
{ echo "category,n_AR_peaks"; echo "AR total,$ar"; echo "H3K4me3 only,$((k4-both))"; echo "H3K27me3 only,$((k27-both))"; echo "H3K4me3 and H3K27me3,$both"; echo "neither,$((ar-k4-k27+both))"
  echo "H3K4me3 peaks total,$(wc -l < tmp/k4.bed)"; echo "H3K27me3 peaks total,$(wc -l < tmp/k27.bed)"; } > Fig4C_AR_histone_overlap.csv
cat Fig4C_AR_histone_overlap.csv

## ---------------- Figure 4F: monocyte vs PBMC AR peaks ----------------
grep -E "$STD" $MONO | cut -f1-3 | sort -k1,1 -k2,2n > tmp/mono.bed
m=$(wc -l < tmp/mono.bed); mi=$($BT intersect -u -a tmp/mono.bed -b tmp/ar.bed | wc -l)
{ echo "metric,value"; echo "monocyte AR peaks,$m"; echo "monocyte peaks within fresh PBMC AR peaks,$mi"; echo "fresh PBMC AR peaks,$ar"; } > Fig4F_monocyte_PBMC_overlap.csv
cat Fig4F_monocyte_PBMC_overlap.csv

## ---------------- Supplemental Figure 5: cross-mark genome-wide correlation ----------------
$DT/multiBigwigSummary bins -b $BW_AR $BW_K4 $BW_K27 $BW_IGG --binSize 10000 -p 8 -o tmp/crossmark.npz --outRawCounts SuppFig5_crossmark_bins_10kb.tab
$DT/plotCorrelation -in tmp/crossmark.npz -c pearson -p heatmap --skipZeros --removeOutliers --plotNumbers \
  -o SuppFig5_crossmark_pearson.pdf --outFileCorMatrix SuppFig5_crossmark_pearson.tab
$DT/plotCorrelation -in tmp/crossmark.npz -c spearman -p heatmap --skipZeros --plotNumbers \
  -o SuppFig5_crossmark_spearman.pdf --outFileCorMatrix SuppFig5_crossmark_spearman.tab

## ---------------- signal tracks (Figure 4D-E and bivalent loci) ----------------
cat > tmp/tracks.py <<'PY'
import pyBigWig, csv, sys
genes=list(csv.DictReader(open('track_gene_coordinates.csv')))
bws=sys.argv[1:]; flank=20000; nb=200
w=open('Fig4DE_tracks_binned_signal.tsv','w'); w.write('gene\tchrom\tbin_start\tbin_end\ttrack\tmean_signal\n')
for g in genes:
    s=max(0,int(g['start'])-flank); e=int(g['end'])+flank; step=(e-s)//nb
    for b in bws:
        bw=pyBigWig.open(b); name=b.split('/')[-1].replace('.bigWig','')+'|'+b.split('/')[-4]
        vals=bw.stats(g['chrom'],s,s+step*nb,type='mean',nBins=nb)
        for i,v in enumerate(vals): w.write(f"{g['gene']}\t{g['chrom']}\t{s+i*step}\t{s+(i+1)*step}\t{name}\t{0 if v is None else round(v,4)}\n")
w.close()
PY
$DT/python tmp/tracks.py $BW_AR $BW_K4 $BW_K27 $BW_IGG && echo "tracks written"
for f in ar k4 k27; do cp tmp/$f.bed track_peaks_$f.bed; done

## ---------------- collect existing results ----------------
E=/home/gling/histone/motif_analysis/Eugo_Reprod_MACS2confirm
cp -v $E/AR_peaks_ratio_of_ratios.tsv $E/AR_peaks_histone_signal_EUvsLO.tab $E/violin_*.pdf $E/AR_Eugona_reproducible_MACS2confirmed.bed existing/ 2>&1 | tail -5
cp -v $E/homer_output_sizegiven/knownResults.txt existing/homer_958_sizegiven_knownResults.txt 2>&1 | tail -1
cp -rv $E/chipseeker_go_kegg existing/ 2>&1 | tail -2
cp -v $E/chipseeker_go_kegg_analysis.R existing/ 2>&1 | tail -1

## ---------------- Figure 4B (scRNA environment, msigdbr) ----------------
if [ -s Fig4A_fresh_PBMC_AR_peaks_annotated.csv ]; then
  $HOME/.conda/envs/scrna/bin/Rscript /home/gling/scRNA_h_Claude/scripts/13b_hallmark_overlap.R
else echo "Run 13a first for Figure 4A/4B annotation"; fi

rm -rf tmp
cd /home/gling/scRNA_h_Claude && tar czf step13_cutrun.tgz results/13_cutrun && ls -lh step13_cutrun.tgz
echo "Done 13c."
