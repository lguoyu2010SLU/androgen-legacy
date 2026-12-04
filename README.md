# Androgen legacy in human immune cells: analysis code

Code for: Ling G, Brennan M, Siddiqui S, Dhindsa S. *Androgen deprivation history reshapes immune cell responses to testosterone in hypogonadal men.* Metabolism: Clinical and Experimental (submitted).

## Data availability
This repository contains code only; no participant data are included. Study participants did not consent to public release of their genomic data. Raw and processed data are available from the corresponding author on reasonable request, subject to a data use agreement and institutional approval. Summary-level results are provided in the article's Supplementary Tables S1–S7 and Supplementary Data file.

## Layout
```
scrna/                 single-cell RNA-seq (10x Genomics Flex), steps 00–12, run in order
scrna/slurm/           SLURM submission scripts for each step
cutrun/                CUT&RUN downstream analyses used in the figures (steps 13a–14)
cutrun/nfcore_runs/    nf-core/cutandrun 3.2.1 launch scripts and config, one per data set
cutrun/samplesheets/   nf-core samplesheets (library-to-FASTQ mapping)
cutrun/peaks_motifs/   consensus and condition-specific peak sets, overlap, HOMER motifs, ARE scan, GO/KEGG
cutrun/chromatin/      FRiP and H3K4me3 peak-level analyses
figures/               Python scripts that draw the published figures from exported result tables
```
Scripts were run on the Saint Louis University Libra cluster (SLURM). Absolute paths point to the original project folders and must be edited for another system. Sample codes: S01, S02 and S05, hypogonadal donors (scRNA-seq; `_1`/`_A` untreated, `_3`/`_C` testosterone); S99, eugonadal donor; "EU"/"Eugona" and "LO"/"Hypogon" mark eugonadal and hypogonadal CUT&RUN samples.

## Single-cell RNA-seq (`scrna/`)
Input: Cell Ranger 8.0.1 per-sample filtered matrices listed in `sample_sheet.csv` (columns `file`, `sample`, `subject`, `condition`); SingleR references in `ref/` (Monaco and Human Primary Cell Atlas, from celldex).

| Script | What it does | Output | Article |
|---|---|---|---|
| `00_check.R` | Package and reference check | console | – |
| `01_load_qc.R` | Load matrices, QC metrics | `results/01_qc` | Supplementary Fig. S1A |
| `02_filter_doublets.R` | Filtering, scDblFinder | `results/02_filter` | Methods |
| `03_cluster.R` | Normalization, Harmony integration, clustering | `results/03_cluster` | Fig. 1A–C |
| `04_singler.R` | SingleR annotation | `results/04_annot` | Fig. 1A, Supplementary Fig. S1B |
| `05_DE.R` | Initial pseudobulk edgeR (before ambient correction; superseded by 05b/06) | `results/05_DE` | – |
| `05b_soupx_DE.R` | SoupX ambient-RNA estimation and ambient flags | `results/05b_soupx` | Supplementary Figs. S1C, S2 |
| `06_final_DE_GSEA.R` | Final paired pseudobulk edgeR (~ donor + treatment) and fgsea | `results/05c_DE_final`, `results/06_GSEA` | Figs. 1E–F, 2; Supplementary Tables S1–S2 |
| `07_pub_figures.R`, `fig_annotation.R` | Figure panels | `pub_PDF` | Figs. 1–2, Supplementary Figs. S1–S3 |
| `08_eugonadal_contrast.R` | S99 QC, reference mapping, per-donor log2FC and GSEA | `results/08_eugonadal` | Fig. 3, Supplementary Fig. S4A–E |
| `09_baseline_levels.R` | Expression across all eight samples (exploratory) | console | – |
| `10_response_classes.R` | Original response classes; read by step 11 | `results/10_classes` | – |
| `10_response_classes_v2.R` | Four classes relative to testosterone-treated eugonadal cells; AR occupancy by class (Fisher, Cochran-Mantel-Haenszel) | `results/10_classes_v2` | Fig. 4, Table 1, Supplementary Fig. S7, Supplementary Table S1 |
| `11_conditional_vs_shared.R` | Response of genes near conditional vs constitutive AR sites | `results/11_cond_vs_shared` | Results 3.7 |
| `12_export_supporting_values.R` | Values for all plotted data | `results/12_supporting_values` | Supplementary Data |

Steps 10–11 also read `ref/AR_shared_genes.txt` and `ref/AR_conditional_genes.txt` (genes annotated to constitutive and conditional AR peaks; `cutrun/peaks_motifs/annotate_AR_shared.R`).

## CUT&RUN (`cutrun/`)
| Data set | Launch script (`nfcore_runs/`) |
|---|---|
| Fresh PBMC AR, eugonadal | `submit_cutandrun_AR_CR1.slurm` |
| Fresh PBMC H3K4me3 / H3K27me3, eugonadal and hypogonadal | `run_CR3v1_{EU,LO}_{H3K4me3,H3K27me3}_hpc.sh` |
| Monocyte H3K27ac / H3K9me3, eugonadal and hypogonadal | `run_{Eugona,Hypogon}_Monoc_{H3K27ac,H3K9me3}_hpc.sh` |
| Cultured PBMC AR (MACS2 calls) | `submit_cutandrun_CR5_MACS2.slurm` |

| Script | What it does | Article |
|---|---|---|
| `peaks_motifs/reconstruct_pbmc_consensus.sh`, `01_overlap_concordance.sh`, `01b_venn_diagram.R` | Consensus and condition-specific peak sets; overlaps | Figs. 5F, 6A |
| `peaks_motifs/03_seacr_monocyte.sh`, `03b_seacr_relaxed.sh` | Monocyte AR peak calling | Fig. 5F |
| `peaks_motifs/02_homer_motif.sh`, `02b_homer_motif_subsets.sh`, `02c_are_scan.sh`, `calc_are_pct.py` | HOMER motifs and ARE scan | Results 3.7 |
| `peaks_motifs/annotate_AR_shared.R`, `03_go_kegg_comparison.R`, `extract_pathway_genes.R`, `go_cc_recover.R` | Peak-to-gene annotation and enrichment | Fig. 6, Supplementary Tables S3–S7 |
| `13a_cutrun_annotation.R` | ChIPseeker annotation of fresh PBMC and monocyte AR peaks | Fig. 5A, F |
| `13b_hallmark_overlap.R` | Hallmark genes with AR peaks | Fig. 5B |
| `13c_cutrun_signal.sh` | Signal extraction (deepTools) and histone overlaps | Fig. 5C–E, Supplementary Fig. S5G–H |
| `14_conditional_sites_go_kegg.R` | GO/KEGG of the 958 high-confidence conditional sites | Fig. 6C–E, Supplementary Table S5 |
| `chromatin/frip_pbmc.sh` | Fraction of reads in peaks | Supplementary Table S9 |
| `chromatin/h3k4me3_heterogeneity_analysis.py` | Cultured-cell H3K4me3 peak comparison | Supplementary Fig. S6B |

## Software
R 4.3.3 (Seurat 5.3.0, SingleR 2.4.0, edgeR 4.0.16, scDblFinder, harmony, SoupX, fgsea, msigdbr, ChIPseeker, clusterProfiler); Cell Ranger 8.0.1; nf-core/cutandrun 3.2.1 (Nextflow 23.10.1; Bowtie 2, SEACR, MACS2); BEDTools; HOMER; deepTools; Python 3 (pandas, numpy, matplotlib, matplotlib-venn).

## License
MIT (see `LICENSE`).

## Contact
Guoyu Ling, Division of Endocrinology, Diabetes and Metabolism, Saint Louis University School of Medicine (guoyu.ling@health.slu.edu).
