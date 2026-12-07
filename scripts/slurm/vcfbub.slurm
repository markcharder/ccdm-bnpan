#!/bin/bash --login

#SBATCH --time=05:00:00
#SBATCH --array=0-397
#SBATCH --output=logs/vcfbub-%a.out
#SBATCH --error=logs/vcfbub-%a.err
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks=1

###############################################################################

# MODULES

module load singularity/4.3.5-slurm # Make sure this is correct.

###############################################################################

# ENVIRONMENT VARIABLES

if [[ ! -s "$MYSCRATCH" ]]; then
    echo "Set MYSCRATCH environment variable."
    exit 1
fi

REFSAMPLE="${REFSAMPLE:-X5A_ref#0#}" # Using X5A as the reference.
WF_DIR="${WF_DIR:-"$MYSCRATCH"/workflows/ccdm-bnpan/}" # Should be here, normally. Set otherwise.
OUT_PATH="${OUT_PATH:-"$WF_DIR"/data/vcfbub/out/}" # This path matches conf/graphcall.config
VCF_PATH="${VCF_PATH:-"$WF_DIR"/data/graphcall/out/vg_call/}" # Path to VCFs before running vcfbub.
VCFBUB="${VCFBUB:-"$WF_DIR"/envs/containers/vcfbub.sif}" # Path to vcfbub container. Build from .def.

VCFS=($(ls "$VCF_PATH")) # VCFs from graphcall should be in here.
VCF="${VCFS[$SLURM_ARRAY_TASK_ID]}" # This gets the array index from slurm.
VCF_PREFIX="${VCF%.*}" # Output prefix.
VCF_REFORMAT="$OUT_PATH"/"${VCF_PREFIX}"-rf.vcf # One for reformatting.
VCF_FILTERED="$OUT_PATH"/"${VCF_PREFIX}"-vb.vcf # One for vcfbub.

mkdir -p "$OUT_PATH"

sed "s/$REFSAMPLE//g" "$VCF_PATH"/"$VCF" > "$VCF_REFORMAT" # Reformat to remove panSN spec ref names/

###############################################################################

# WORKFLOW

# Singularity should be available - make sure module is loaded.
singularity \
    exec \
        "$VCFBUB" \
        vcfbub \
        --max-level 0 \
        --input "$VCF_REFORMAT" \
        > "$VCF_FILTERED"

###############################################################################
