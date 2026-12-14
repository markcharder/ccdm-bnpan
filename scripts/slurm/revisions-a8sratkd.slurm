#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --error=logs/a8sratkd_%j_%a.err
#SBATCH --output=logs/a8sratkd_%j_%a.out
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks=1

WF_DIR="$MYSCRATCH/workflows/ccdm-bnpan/"
ENV_DIR="$WF_DIR"/envs/containers/
DATA_DIR="$WF_DIR"/data/
mapfile -t ACCESSIONS < "$WF_DIR"/doc/info/a8-carriers-accessions.txt
SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"

accession="${ACCESSIONS[$SLURM_ARRAY_TASK_ID]}"
SRA_DIR="$DATA_DIR"/sra/
mkdir -p "$SRA_DIR"

# Set up singularity.
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR"

# Prefetch the accession. The default maximum size is 20G, so raise it.
echo "Prefetching $accession"
singularity \
    exec \
        --bind "$MYSCRATCH" \
        "$ENV_DIR"/varus.sif \
        prefetch \
            --max-size 100G \
            --output-directory "$SRA_DIR" \
            "$accession"
