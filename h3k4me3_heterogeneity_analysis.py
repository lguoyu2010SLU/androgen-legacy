#!/usr/bin/env python3
"""
CR5 H3K4me3 per-peak heterogeneity and width analysis
========================================================
Purpose:
  Test whether the genome-wide H3K4me3 signal difference between
  Eugona and Hypogon (CR5 dataset) reflects a UNIFORM technical
  scaling factor, or a HETEROGENEOUS biological difference that
  varies by locus.

Logic:
  - If technical/uniform: per-peak log2FC(Eugona/Hypogon) should be
    narrowly distributed around the global mean, with no biological
    pattern among outliers.
  - If biological: per-peak log2FC should show a wide distribution,
    and outlier (most-different) peaks should be enriched for
    immune/T-cell genes already implicated by the AR analysis.

  Peak width is analyzed in parallel as a structurally distinct
  property of the same shared peaks; width is expected to be
  largely unchanged if the difference is purely a signal-intensity
  effect at the same genomic loci (mirroring the AR result, which
  showed width DID differ 1.4x, vs the earlier global H3K4me3 width
  ratio of ~1.0x).

  CAVEAT: SEACR peak width can itself be influenced by signal
  magnitude (stronger signal -> more of the peak shoulder clears
  threshold -> apparent width increase), so width and signal log2FC
  are not fully independent. This script explicitly tests for that
  by checking the correlation between per-peak width ratio and
  per-peak signal log2FC.

Inputs (edit paths in CONFIG section below if they differ):
  - Eugona H3K4me3 R1 peak file (SEACR .bed, with signal in col 4)
  - Hypogon H3K4me3 R1 peak file (SEACR .bed, with signal in col 4)
  - Eugona H3K4me3 R1 bedgraph (for summing signal at matched regions)
  - Hypogon H3K4me3 R1 bedgraph

Outputs (written to OUTDIR):
  - shared_peaks_matched.tsv         : per-peak matched table, all metrics
  - signal_log2FC_distribution.pdf   : histogram of per-peak signal log2FC
  - width_ratio_distribution.pdf     : histogram of per-peak width ratio
  - width_vs_signal_scatter.pdf      : EU vs HY width scatter (log-log)
  - signal_vs_width_correlation.pdf  : log2FC(signal) vs log2(width ratio)
  - outlier_peaks_high_log2fc.bed    : top 5% most Eugona-divergent peaks
  - outlier_peaks_low_log2fc.bed     : bottom 5% (least divergent / HY-leaning)
  - summary_stats.txt                : key numbers for manuscript text
"""

import os
import numpy as np

# ============================================================
# CONFIG -- edit these paths if your file locations differ
# ============================================================
EU_PEAKS = "/home/gling/OUTDIR_EU_H3K4me3/03_peak_calling/04_called_peaks/seacr/H3K4me3_R1.seacr.peaks.stringent.bed"
HY_PEAKS = "/home/gling/OUTDIR_LO_H3K4me3/03_peak_calling/04_called_peaks/seacr/H3K4me3_R1.seacr.peaks.stringent.bed"
EU_BEDGRAPH = "/home/gling/OUTDIR_EU_H3K4me3/03_peak_calling/01_bam_to_bedgraph/H3K4me3_R1.sorted.bedGraph"
HY_BEDGRAPH = "/home/gling/OUTDIR_LO_H3K4me3/03_peak_calling/01_bam_to_bedgraph/H3K4me3_R1.sorted.bedGraph"

OUTDIR = "/home/gling/histone/CR5_H3K4me3_heterogeneity"

# ============================================================
# Helper functions
# ============================================================

def load_seacr_peaks(filepath):
    """Load SEACR peak file: chrom, start, end, signal(AUC), max, max_region"""
    peaks = []
    with open(filepath) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            signal = float(parts[3])
            peaks.append({'chrom': chrom, 'start': start, 'end': end,
                          'signal': signal, 'width': end - start})
    return peaks


def load_bedgraph(filepath):
    """Load bedgraph as dict of chrom -> list of (start, end, signal)"""
    regions = {}
    with open(filepath) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom, start, end, signal = parts[0], int(parts[1]), int(parts[2]), float(parts[3])
            regions.setdefault(chrom, []).append((start, end, signal))
    return regions


def get_peak_signal_from_bedgraph(chrom, start, end, bedgraph):
    """Sum bedgraph signal (AUC) within a given region"""
    if chrom not in bedgraph:
        return 0.0
    total = 0.0
    for (bstart, bend, sig) in bedgraph[chrom]:
        overlap_start = max(start, bstart)
        overlap_end = min(end, bend)
        if overlap_end > overlap_start:
            total += sig * (overlap_end - overlap_start)
    return total


def find_matched_shared_peaks(eu_peaks, hy_peaks):
    """
    For each Eugona peak, find an overlapping Hypogon peak.
    Returns list of matched pairs (eu_peak, hy_peak) for peaks
    present in BOTH conditions (the 'shared' peak set).
    Uses the union of the overlapping region as the common
    coordinate window for fair bedgraph signal re-summation.
    """
    hy_by_chrom = {}
    for p in hy_peaks:
        hy_by_chrom.setdefault(p['chrom'], []).append(p)

    matched = []
    for eu in eu_peaks:
        if eu['chrom'] not in hy_by_chrom:
            continue
        best_overlap = None
        best_overlap_len = 0
        for hy in hy_by_chrom[eu['chrom']]:
            ostart = max(eu['start'], hy['start'])
            oend = min(eu['end'], hy['end'])
            if oend > ostart:
                olen = oend - ostart
                if olen > best_overlap_len:
                    best_overlap_len = olen
                    best_overlap = hy
        if best_overlap is not None:
            common_start = min(eu['start'], best_overlap['start'])
            common_end = max(eu['end'], best_overlap['end'])
            matched.append({
                'chrom': eu['chrom'],
                'common_start': common_start,
                'common_end': common_end,
                'eu_start': eu['start'], 'eu_end': eu['end'],
                'hy_start': best_overlap['start'], 'hy_end': best_overlap['end'],
                'eu_width': eu['width'], 'hy_width': best_overlap['width'],
            })
    return matched


def write_bed(records, filepath, label_field=None):
    with open(filepath, 'w') as f:
        for i, r in enumerate(records):
            name = label_field(r) if label_field else "peak_" + str(i+1)
            f.write(r['chrom'] + "\t" + str(r['common_start']) + "\t" + str(r['common_end']) + "\t" + name + "\n")


# ============================================================
# Main analysis
# ============================================================

def main():
    os.makedirs(OUTDIR, exist_ok=True)

    print("Loading peak files...")
    eu_peaks = load_seacr_peaks(EU_PEAKS)
    hy_peaks = load_seacr_peaks(HY_PEAKS)
    print("  Eugona peaks: " + str(len(eu_peaks)))
    print("  Hypogon peaks: " + str(len(hy_peaks)))

    print("Finding matched shared peaks (present in both conditions)...")
    matched = find_matched_shared_peaks(eu_peaks, hy_peaks)
    print("  Matched shared peaks: " + str(len(matched)))

    print("Loading bedgraphs (this may take a minute)...")
    eu_bg = load_bedgraph(EU_BEDGRAPH)
    hy_bg = load_bedgraph(HY_BEDGRAPH)

    print("Calculating per-peak signal at common (union) coordinates...")
    results = []
    for m in matched:
        eu_sig = get_peak_signal_from_bedgraph(m['chrom'], m['common_start'], m['common_end'], eu_bg)
        hy_sig = get_peak_signal_from_bedgraph(m['chrom'], m['common_start'], m['common_end'], hy_bg)
        if eu_sig <= 0 or hy_sig <= 0:
            continue
        log2fc_signal = np.log2(eu_sig / hy_sig)
        width_ratio = m['eu_width'] / m['hy_width'] if m['hy_width'] > 0 else np.nan
        log2_width_ratio = np.log2(width_ratio) if width_ratio > 0 else np.nan
        merged = dict(m)
        merged['eu_signal'] = eu_sig
        merged['hy_signal'] = hy_sig
        merged['log2fc_signal'] = log2fc_signal
        merged['width_ratio'] = width_ratio
        merged['log2_width_ratio'] = log2_width_ratio
        results.append(merged)

    print("  Peaks with valid signal in both conditions: " + str(len(results)))

    table_path = os.path.join(OUTDIR, "shared_peaks_matched.tsv")
    with open(table_path, 'w') as f:
        f.write("chrom\tcommon_start\tcommon_end\teu_width\thy_width\twidth_ratio\t"
                "log2_width_ratio\teu_signal\thy_signal\tlog2fc_signal\n")
        for r in results:
            f.write(r['chrom'] + "\t" + str(r['common_start']) + "\t" + str(r['common_end']) + "\t" +
                     str(r['eu_width']) + "\t" + str(r['hy_width']) + "\t" +
                     "{:.4f}".format(r['width_ratio']) + "\t" +
                     "{:.4f}".format(r['log2_width_ratio']) + "\t" +
                     "{:.2f}".format(r['eu_signal']) + "\t" +
                     "{:.2f}".format(r['hy_signal']) + "\t" +
                     "{:.4f}".format(r['log2fc_signal']) + "\n")
    print("  Saved: " + table_path)

    log2fc_vals = np.array([r['log2fc_signal'] for r in results])
    width_ratio_vals = np.array([r['width_ratio'] for r in results])
    log2_width_vals = np.array([r['log2_width_ratio'] for r in results])

    global_mean_fc = np.mean(log2fc_vals)
    global_fc_linear = 2 ** global_mean_fc
    cv_log2fc = np.std(log2fc_vals) / abs(np.mean(log2fc_vals)) if np.mean(log2fc_vals) != 0 else np.nan

    corr_matrix = np.corrcoef(log2fc_vals, log2_width_vals)
    corr_signal_width = corr_matrix[0, 1]

    summary_path = os.path.join(OUTDIR, "summary_stats.txt")
    with open(summary_path, 'w') as f:
        f.write("CR5 H3K4me3 Per-Peak Heterogeneity Analysis -- Summary\n")
        f.write("=" * 60 + "\n\n")
        f.write("Matched shared peaks analyzed: " + str(len(results)) + "\n\n")

        f.write("--- Signal log2FC (Eugona/Hypogon) ---\n")
        f.write("Mean log2FC:    {:.3f}  (linear fold = {:.2f}x)\n".format(np.mean(log2fc_vals), 2**np.mean(log2fc_vals)))
        f.write("Median log2FC:  {:.3f}  (linear fold = {:.2f}x)\n".format(np.median(log2fc_vals), 2**np.median(log2fc_vals)))
        f.write("SD log2FC:      {:.3f}\n".format(np.std(log2fc_vals)))
        f.write("Min log2FC:     {:.3f}\n".format(np.min(log2fc_vals)))
        f.write("Max log2FC:     {:.3f}\n".format(np.max(log2fc_vals)))
        f.write("Coefficient of variation (SD/|mean|): {:.3f}\n".format(cv_log2fc))
        pct_within_2fold_of_mean = np.mean(np.abs(log2fc_vals - global_mean_fc) <= 1) * 100
        f.write("%% of peaks within 2-fold of the global mean ratio: {:.1f}%%\n\n".format(pct_within_2fold_of_mean))

        f.write("--- Peak width ratio (Eugona/Hypogon) ---\n")
        f.write("Mean width ratio:    {:.3f}\n".format(np.mean(width_ratio_vals)))
        f.write("Median width ratio:  {:.3f}\n".format(np.median(width_ratio_vals)))
        f.write("SD width ratio:      {:.3f}\n\n".format(np.std(width_ratio_vals)))

        f.write("--- Correlation between signal log2FC and width log2 ratio ---\n")
        f.write("Pearson r: {:.3f}\n".format(corr_signal_width))
        f.write("(A strong positive correlation would suggest peak width differences\n")
        f.write(" are partly an artifact of SEACR's signal-dependent threshold calling,\n")
        f.write(" rather than independent evidence of biological domain broadening.)\n\n")

        f.write("--- Interpretation guide ---\n")
        f.write("LOW coefficient of variation + narrow log2FC distribution\n")
        f.write("  -> consistent with a global/technical scaling difference\n")
        f.write("HIGH coefficient of variation + wide log2FC distribution\n")
        f.write("  -> consistent with locus-specific biological heterogeneity\n")
        f.write("  -> check outlier peak gene annotation for immune/T-cell enrichment\n")
    print("  Saved: " + summary_path)

    sorted_by_fc = sorted(results, key=lambda r: r['log2fc_signal'])
    n = len(sorted_by_fc)
    n_outlier = max(1, int(n * 0.05))

    low_fc_peaks = sorted_by_fc[:n_outlier]
    high_fc_peaks = sorted_by_fc[-n_outlier:]

    write_bed(high_fc_peaks, os.path.join(OUTDIR, "outlier_peaks_high_log2fc.bed"),
              label_field=lambda r: "log2fc_{:.2f}".format(r['log2fc_signal']))
    write_bed(low_fc_peaks, os.path.join(OUTDIR, "outlier_peaks_low_log2fc.bed"),
              label_field=lambda r: "log2fc_{:.2f}".format(r['log2fc_signal']))
    print("  Saved outlier BED files (top/bottom " + str(n_outlier) + " peaks each, ~5%)")

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8, 6))
        ax.hist(log2fc_vals, bins=80, color='#4C72B0', edgecolor='none', alpha=0.85)
        ax.axvline(global_mean_fc, color='red', linestyle='--', linewidth=2,
                   label="Mean log2FC = {:.2f} ({:.2f}x)".format(global_mean_fc, global_fc_linear))
        ax.axvline(0, color='black', linestyle='-', linewidth=0.8, alpha=0.5)
        ax.set_xlabel('log2(Eugona signal / Hypogon signal) per shared peak')
        ax.set_ylabel('Number of peaks')
        ax.set_title("CR5 H3K4me3: per-peak signal log2FC distribution\n(n=" + str(len(results)) + " matched shared peaks; CV=" + "{:.2f}".format(cv_log2fc) + ")")
        ax.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(OUTDIR, 'signal_log2FC_distribution.pdf'), dpi=150)
        plt.close()

        fig, ax = plt.subplots(figsize=(8, 6))
        ax.hist(log2_width_vals, bins=80, color='#55A868', edgecolor='none', alpha=0.85)
        ax.axvline(np.mean(log2_width_vals), color='red', linestyle='--', linewidth=2,
                   label="Mean log2(width ratio) = {:.3f}".format(np.mean(log2_width_vals)))
        ax.axvline(0, color='black', linestyle='-', linewidth=0.8, alpha=0.5)
        ax.set_xlabel('log2(Eugona width / Hypogon width) per shared peak')
        ax.set_ylabel('Number of peaks')
        ax.set_title("CR5 H3K4me3: per-peak width ratio distribution\n(n=" + str(len(results)) + ")")
        ax.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(OUTDIR, 'width_ratio_distribution.pdf'), dpi=150)
        plt.close()

        eu_widths = np.array([r['eu_width'] for r in results])
        hy_widths = np.array([r['hy_width'] for r in results])
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(hy_widths, eu_widths, s=4, alpha=0.3, color='#4C72B0', rasterized=True)
        max_val = max(eu_widths.max(), hy_widths.max())
        ax.plot([1, max_val], [1, max_val], color='red', linestyle='--', linewidth=1.5, label='y = x (no difference)')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Hypogon peak width (bp)')
        ax.set_ylabel('Eugona peak width (bp)')
        ax.set_title('CR5 H3K4me3: peak width comparison\n(shared peaks, common coordinates)')
        ax.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(OUTDIR, 'width_vs_signal_scatter.pdf'), dpi=150)
        plt.close()

        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(log2_width_vals, log2fc_vals, s=4, alpha=0.3, color='#C44E52', rasterized=True)
        ax.axhline(0, color='gray', linewidth=0.5)
        ax.axvline(0, color='gray', linewidth=0.5)
        ax.set_xlabel('log2(width ratio, Eugona/Hypogon)')
        ax.set_ylabel('log2(signal ratio, Eugona/Hypogon)')
        ax.set_title("CR5 H3K4me3: does width difference track signal difference?\nPearson r = " + "{:.3f}".format(corr_signal_width))
        plt.tight_layout()
        plt.savefig(os.path.join(OUTDIR, 'signal_vs_width_correlation.pdf'), dpi=150)
        plt.close()

        print("\nAll plots saved to: " + OUTDIR)

    except ImportError:
        print("\nmatplotlib not available -- skipping plots.")
        print("Install with: mamba install -c conda-forge matplotlib -y")
        print("Then re-run this script to generate plots from the saved table.")

    print("\n" + "=" * 60)
    print("DONE. Key files in: " + OUTDIR)
    print("  shared_peaks_matched.tsv       (full per-peak data table)")
    print("  summary_stats.txt              (key numbers for manuscript)")
    print("  outlier_peaks_high_log2fc.bed  (most Eugona-divergent 5%% -- annotate these)")
    print("  outlier_peaks_low_log2fc.bed   (least divergent 5%% -- annotate these)")
    print("  *.pdf                          (4 diagnostic plots)")
    print("=" * 60)


if __name__ == "__main__":
    main()

