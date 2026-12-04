#!/bin/bash

#SBATCH --job-name=cutandrun_Hypogon_Monoc_H3K9me3

#SBATCH --output=/home/gling/histone/monocyte/OUTDIR_Hypogon_Monoc_H3K9me3/logs/cutandrun_%j.out

#SBATCH --error=/home/gling/histone/monocyte/OUTDIR_Hypogon_Monoc_H3K9me3/logs/cutandrun_%j.err

#SBATCH --time=infinite

#SBATCH --mem=128G

#SBATCH --cpus-per-task=32

#SBATCH --partition=compute



set -euo pipefail



BASEDIR="/home/gling/histone/monocyte"

OUTDIR="${BASEDIR}/OUTDIR_Hypogon_Monoc_H3K9me3"

SAMPLESHEET="${BASEDIR}/Hypogon_Monoc_H3K9me3_samplesheet.csv"

PIPELINE="/home/gling/cutandrun"



mkdir -p "${OUTDIR}/logs"

mkdir -p "${OUTDIR}/pipeline_info"



echo "========================================================"

echo " nf-core/cutandrun - SLU Libra HPC"

echo " Sample:    Eugona PBMC H3K27me3 CR3v1 (2 replicates + 2 IgG)"

echo " Job ID:    ${SLURM_JOB_ID:-manual}"

echo " Node:      $(hostname)"

echo " Started:   $(date)"

echo " Output:    ${OUTDIR}"

echo "========================================================"



source /home/gling/miniconda3/etc/profile.d/conda.sh

conda activate nextflow_env

ln -sf /home/gling/miniconda_nf/bin/mamba /home/gling/bin/conda 2>/dev/null || true

export PATH="/home/gling/miniconda_nf/bin:/home/gling/bin:${PATH}"

unset -f conda



export NXF_VER=23.10.1

export NXF_WORK="/home/gling/work"

export NXF_TEMP="/home/gling/tmp"

export CONDA_EXE=/home/gling/miniconda_nf/bin/mamba



echo "Conda:    $(conda --version)"

echo "Nextflow: $(nextflow -version 2>&1 | grep version | head -1)"

echo "Mamba:    $(mamba --version 2>&1 | head -1)"

echo "[OK] Pipeline: ${PIPELINE}"

echo "Samplesheet:"

cat "${SAMPLESHEET}"



echo "========================================================"

echo " Launching pipeline - Eugona PBMC H3K27me3 CR3v1 (2 replicates + 2 IgG)"

echo "========================================================"



nextflow run "${PIPELINE}/main.nf" \

    -profile conda \

    -c "/home/gling/nextflow_hpc.config" \

    --input "${SAMPLESHEET}" \

    --outdir "${OUTDIR}" \

    --peakcaller seacr \

    --normalisation_mode Spikein \

    --aligner bowtie2 \

    --minimum_alignment_q_score 20 \

    --seacr_peak_threshold 0.05 \

    --seacr_norm non \

    --spikein_fasta "/home/gling/ecoli_k12_MG1655.fa" \

    --spikein_bowtie2 "/home/gling/ecoli_bowtie2_index/" \
    --use_control false \

    2>&1 | tee "${OUTDIR}/pipeline_info/nextflow_run.log"



EXIT_CODE=$?

echo "========================================================"

if [ ${EXIT_CODE} -eq 0 ]; then

    echo " Pipeline COMPLETED SUCCESSFULLY: $(date)"

    echo " Peak files:"

    find "${OUTDIR}" -name "*.bed" 2>/dev/null | while read f; do

        printf "  %-60s %d peaks\n" "$(basename $f)" "$(wc -l < $f)"

    done

else

    echo " Pipeline FAILED (exit code ${EXIT_CODE}): $(date)"

fi

echo "========================================================"

exit ${EXIT_CODE}

