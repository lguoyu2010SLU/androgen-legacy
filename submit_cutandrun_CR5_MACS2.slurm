#!/bin/bash
#SBATCH --job-name=cutandrun_CR5_MACS2
#SBATCH --output=/home/gling/CR5_MACS2/OUTDIR_CR5_MACS2/logs/cutandrun_%j.out
#SBATCH --error=/home/gling/CR5_MACS2/OUTDIR_CR5_MACS2/logs/cutandrun_%j.err
#SBATCH --time=infinite
#SBATCH --mem=128G
#SBATCH --cpus-per-task=32
#SBATCH --partition=compute
set -uo pipefail
WORKDIR="/home/gling/CR5_MACS2"
OUTDIR="${WORKDIR}/OUTDIR_CR5_MACS2"
SAMPLESHEET="${WORKDIR}/CR5_AR_samplesheet.csv"
PIPELINE="/home/gling/cutandrun"
CONFIG="${WORKDIR}/ignore_peak_qc.config"
mkdir -p "${OUTDIR}/logs"
mkdir -p "${OUTDIR}/pipeline_info"
echo "========================================================"
echo " nf-core/cutandrun - SLU Libra HPC"
echo " Sample:    CR5 Eugona AR (AR1, AR2, single IgG control) - MACS2 only"
echo " Job ID:    ${SLURM_JOB_ID:-manual}"
echo " Node:      $(hostname)"
echo " Started:   $(date)"
echo " Output:    ${OUTDIR}"
echo "========================================================"
source /home/gling/miniconda3/etc/profile.d/conda.sh
conda activate nextflow_env
ln -sf /home/gling/miniconda_nf/bin/mamba /home/gling/bin/conda 2>/dev/null || true
export PATH="/home/gling/miniconda_nf/bin:/home/gling/bin:${PATH}"
unset -f conda 2>/dev/null || true
export NXF_VER=23.10.1
export NXF_WORK="${WORKDIR}/work"
export NXF_TEMP="/home/gling/tmp"
export CONDA_EXE=/home/gling/miniconda_nf/bin/mamba
export NXF_CONDA_CACHEDIR=/home/gling/work/conda
echo "Conda:    $(conda --version)"
echo "Nextflow: $(nextflow -version 2>&1 | grep version | head -1)"
echo "Mamba:    $(mamba --version 2>&1 | head -1)"
if [ ! -f "${PIPELINE}/main.nf" ]; then
    echo "ERROR: pipeline not found at ${PIPELINE}/main.nf"
    exit 1
fi
echo "[OK] Pipeline: ${PIPELINE}"
echo "Samplesheet:"
cat "${SAMPLESHEET}"
echo "========================================================"
echo " Launching pipeline - CR5 Eugona AR, MACS2 only, CPM normalisation (no spike-in)"
echo "========================================================"
nextflow run "${PIPELINE}/main.nf" \
    -profile conda \
    -c "${CONFIG}" \
    --input "${SAMPLESHEET}" \
    --outdir "${OUTDIR}" \
    --peakcaller macs2 \
    --normalisation_mode CPM \
    --normalisation_binsize 1 \
    --use_control true \
    --replicate_threshold 2 \
    --aligner bowtie2 \
    --minimum_alignment_q_score 20 \
    --genome GRCh38 \
    -resume \
    2>&1 | tee "${OUTDIR}/pipeline_info/nextflow_run.log"
EXIT_CODE=${PIPESTATUS[0]}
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
