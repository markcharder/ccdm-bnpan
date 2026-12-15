#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --output=logs/a8lrcall-%j-%a.out
#SBATCH --error=logs/a8lrcall-%j-%a.err
#SBATCH --nodes=1
#SBATCH --job-name=a8lrcall
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --array=0-69

set -eo pipefail

# Get inputs / outputs.
WF_DIR="$MYSCRATCH"/workflows/ccdm-bnpan
DATA_DIR="$WF_DIR"/data
OUT_DIR="$WF_DIR"/results/revisions/a8haps
SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"
READS_DIR="$DATA_DIR"/longreads
READS_INPUT=("$READS_DIR"/*q.gz)
READS=${READS_INPUT[$SLURM_ARRAY_TASK_ID]} # The number of array tasks is set 0 to n accessions - 1.
READS_FILE="$READS"
READS_BASE="$(basename "${READS}")"
READS_BASE="${READS_BASE%%.*}"
LOGS_DIR="$WF_DIR"/logs

# Exit of reads not found.
[[ -s "$READS" ]] || { echo "No reads for task"; exit 1; }

mkdir -p "$OUT_DIR" "$LOGS_DIR"

SV_SAM="$OUT_DIR"/"$READS_BASE".sam
SV_BAM="$OUT_DIR"/"$READS_BASE".bam
SV_SBAM="$OUT_DIR"/"$READS_BASE"_sorted.bam
SV_SNF="$OUT_DIR"/"$READS_BASE".snf

# Set up singularity.
echo -e "\nSetting up singularity.\n"
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity" # Singularity cache on scratch.
module load singularity/4.3.5-slurm # Load singularity module.
unset SBATCH_EXPORT # Unset this as per Pawsey advice.
mkdir -p "$SINGULARITY_CACHEDIR" # Make the cache directory.
SINGULARITY_ENV="$WF_DIR"/envs/containers/ # The sifs are in here.

# Ref sample genome for mapping.
REF_GENOME="$WF_DIR"/data/pedigree/inputs/x5a-genome-renamed.fasta

# Simple CPUs variable name.
CPUS="$SLURM_CPUS_PER_TASK"

# Run minimap2 to map the reads to the reference genome.
echo "Running minimap2 for $READS.\n"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"


if [[ "$READS_BASE" =~ simplex ]]; then
    preset="map-ont"

elif [[ "$READS_BASE" =~ (duplex|hifi) ]]; then
    preset="map-hifi"

elif [[ "$(basename "$READS_BASE")" == SRR* ]]; then
    preset="map-ont"

else
    echo "No preset found for $READS"
    echo "Skipping"
    exit 0

fi

singularity \
    exec \
        "$SINGULARITY_ENV"/svs.sif \
        minimap2 \
            -t "$CPUS" \
            -a \
            -o "$SV_SAM" \
            -ax "$preset" \
            "$REF_GENOME" \
            "$READS_FILE"

# Convert sam to bam and sort.
echo "Running samtools view for $READS.\n"

singularity \
    exec \
        $SINGULARITY_ENV/varus.sif \
        samtools view \
            --threads $CPUS \
            -b \
            -o $SV_BAM \
            $SV_SAM

echo "Running samtools sort for $READS.\n"
singularity \
    exec \
        $SINGULARITY_ENV/varus.sif \
        samtools sort \
            --threads $CPUS \
            -o $SV_SBAM \
            $SV_BAM

rm "$SV_SAM" "$SV_BAM"

singularity \
    exec \
        $SINGULARITY_ENV/varus.sif \
        samtools index \
            $SV_SBAM

# Run sniffles.
singularity \
    exec \
        $SINGULARITY_ENV/svs.sif \
        sniffles \
            --input $SV_SBAM \
            --reference $REF_GENOME \
            --snf $SV_SNF \
            --threads $CPUS
