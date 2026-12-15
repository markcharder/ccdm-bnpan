#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --array=0-397
#SBATCH --output=logs/bgzip_%a.out
#SBATCH --error=logs/bgzip_%a.err
#SBATCH --cpus-per-task=32
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=64G

export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR"

# Run this before to improve efficiency:
# singularity pull "docker://stephenturner/bgzip:latest"

WF_DIR="$MYSCRATCH"/workflows/ccdm-bnpan/
VCF_PATH="$WF_DIR"/data/vcfbub/out # vcfbub output path.
BGZIP="docker://stephenturner/bgzip:latest" # At time of run was version 1.9.
VCFS=($(ls $VCF_PATH/*-vb.vcf))
VCF=${VCFS[$SLURM_ARRAY_TASK_ID]}
SLURM_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:-8}"

singularity \
    exec \
        --bind "$MYSCRATCH" \
        "$BGZIP" \
        bgzip \
            --threads "$SLURM_CPUS_PER_TASK" \
            $VCF
