#!/bin/bash
# ============================================================================
# FRiP-based active/repressive comparison, PBMC (CR3v1 batch)
#
# FRiP = reads in peaks / total reads, computed WITHIN each library.
# Any scale factor and sequencing depth cancels in the ratio, so this is
# fully independent of spike-in normalization -- but unlike peak counts it
# responds to how strongly loci are marked, not just how many pass threshold.
#
# Reports two versions:
#   (1) self-peak FRiP   - each library against its own peak calls
#   (2) common-peak FRiP - both conditions against the union peak set per mark
# Version (2) is the fairer comparison: it isolates "how much signal at the
# same loci" from differences in the peak sets themselves.
#
# Also reports peak-bp-normalized density enrichment, which corrects for the
# fact that a mark covering more genome will have higher FRiP regardless.
# ============================================================================
set -u
BASE=/home/gling/histone/CR3v1_H3K4me3
OUT=$BASE/FRiP_analysis
mkdir -p "$OUT"
# genome size (hg38 primary assembly, approximate effective size)
GENOME=3099750718
bam_of () { ls $1/02_alignment/bowtie2/target/markdup/${2}*.target.markdup.sorted.bam 2>/dev/null | head -1; }
bed_of () { ls $1/03_peak_calling/04_called_peaks/seacr/${2}*stringent.bed 2>/dev/null | head -1; }
echo "=================================================================="
echo "PART 1 - self-peak FRiP"
echo "=================================================================="
printf "%-34s %14s %14s %8s %12s\n" "library" "total" "in_peaks" "FRiP" "peak_bp"
declare -A FRIP
declare -A PKBP
for spec in \
  "OUTDIR_EU_H3K4me3_IgG2only:H3K4me3_R1:EU_K4_R1" \
  "OUTDIR_EU_H3K4me3_IgG2only:H3K4me3_R2:EU_K4_R2" \
  "OUTDIR_LO_H3K4me3:H3K4me3_R1:LO_K4_R1" \
  "OUTDIR_EU_H3K27me3:H3K27me3_R1:EU_K27_R1" \
  "OUTDIR_EU_H3K27me3:H3K27me3_R2:EU_K27_R2" \
  "OUTDIR_LO_H3K27me3:H3K27me3_R1:LO_K27_R1" ; do
    d=${spec%%:*}; rest=${spec#*:}; s=${rest%%:*}; tag=${rest##*:}
    bam=$(bam_of "$BASE/$d" "$s"); bed=$(bed_of "$BASE/$d" "$s")
    if [ -z "$bam" ] || [ -z "$bed" ]; then
        printf "%-34s  MISSING (bam=%s bed=%s)\n" "$tag" "${bam:-none}" "${bed:-none}"
        continue
    fi
    tot=$(samtools view -c -F 1284 "$bam")
    inp=$(samtools view -c -F 1284 -L "$bed" "$bam")
    frip=$(echo "scale=5; $inp/$tot" | bc)
    pkbp=$(awk '{s+=$3-$2} END{print s}' "$bed")
    FRIP[$tag]=$frip
    PKBP[$tag]=$pkbp
    printf "%-34s %14d %14d %8.4f %12d\n" "$tag" "$tot" "$inp" "$frip" "$pkbp"
done
echo
echo "=================================================================="
echo "PART 2 - common (union) peak set per mark"
echo "=================================================================="
command -v bedtools >/dev/null 2>&1 || { echo "bedtools not found - skipping Part 2"; exit 0; }
cat $(bed_of "$BASE/OUTDIR_EU_H3K4me3_IgG2only" H3K4me3_R1) \
    $(bed_of "$BASE/OUTDIR_EU_H3K4me3_IgG2only" H3K4me3_R2) \
    $(bed_of "$BASE/OUTDIR_LO_H3K4me3" H3K4me3_R1) \
    | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge -i - > "$OUT/union_H3K4me3.bed"
cat $(bed_of "$BASE/OUTDIR_EU_H3K27me3" H3K27me3_R1) \
    $(bed_of "$BASE/OUTDIR_EU_H3K27me3" H3K27me3_R2) \
    $(bed_of "$BASE/OUTDIR_LO_H3K27me3" H3K27me3_R1) \
    | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge -i - > "$OUT/union_H3K27me3.bed"
echo "union H3K4me3  : $(wc -l < "$OUT/union_H3K4me3.bed") regions, $(awk '{s+=$3-$2} END{print s}' "$OUT/union_H3K4me3.bed") bp"
echo "union H3K27me3 : $(wc -l < "$OUT/union_H3K27me3.bed") regions, $(awk '{s+=$3-$2} END{print s}' "$OUT/union_H3K27me3.bed") bp"
echo
printf "%-34s %14s %14s %8s %10s\n" "library" "total" "in_union" "FRiP" "density"
for spec in \
  "OUTDIR_EU_H3K4me3_IgG2only:H3K4me3_R1:EU_K4_R1:H3K4me3" \
  "OUTDIR_EU_H3K4me3_IgG2only:H3K4me3_R2:EU_K4_R2:H3K4me3" \
  "OUTDIR_LO_H3K4me3:H3K4me3_R1:LO_K4_R1:H3K4me3" \
  "OUTDIR_EU_H3K27me3:H3K27me3_R1:EU_K27_R1:H3K27me3" \
  "OUTDIR_EU_H3K27me3:H3K27me3_R2:EU_K27_R2:H3K27me3" \
  "OUTDIR_LO_H3K27me3:H3K27me3_R1:LO_K27_R1:H3K27me3" ; do
    d=$(echo "$spec" | cut -d: -f1); s=$(echo "$spec" | cut -d: -f2)
    tag=$(echo "$spec" | cut -d: -f3); mark=$(echo "$spec" | cut -d: -f4)
    bam=$(bam_of "$BASE/$d" "$s")
    [ -z "$bam" ] && continue
    U="$OUT/union_${mark}.bed"
    ubp=$(awk '{s+=$3-$2} END{print s}' "$U")
    tot=$(samtools view -c -F 1284 "$bam")
    inp=$(samtools view -c -F 1284 -L "$U" "$bam")
    frip=$(echo "scale=5; $inp/$tot" | bc)
    dens=$(echo "scale=4; ($inp/$ubp)/($tot/$GENOME)" | bc)
    printf "%-34s %14d %14d %8.4f %10.3f\n" "$tag" "$tot" "$inp" "$frip" "$dens"
    echo "$tag $frip $dens" >> "$OUT/common_frip.txt"
done
echo
echo "Raw values written to $OUT/common_frip.txt"
echo "Send the two tables and I will compute the active/repressive ratios."
