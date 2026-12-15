#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --error=logs/a8sratke_%j_%a.err
#SBATCH --output=logs/a8sratke_%j_%a.out
#SBATCH --cpus-per-task=8
#SBATCH --nodes=1
#SBATCH --ntasks=1

# Convert prefetched .sra files (see revisions-a8sratkd.slurm) to gzipped
# FASTQ in data/longreads. One array task per accession, in the same order
# as doc/info/a8-carriers-accessions.txt.
#
# Submit with: sbatch --array=0-N%3 scripts/slurm/revisions-a8sratke.slurm
# Set REMOVE_SRA=True in the environment to delete each .sra file after a
# successful conversion.

WF_DIR="$MYSCRATCH/workflows/ccdm-bnpan/"
ENV_DIR="$WF_DIR"/envs/containers/
DATA_DIR="$WF_DIR"/data/
SRA_DIR="$DATA_DIR"/sra/
OUT_DIR="$DATA_DIR"/longreads/
REMOVE_SRA="${REMOVE_SRA:-False}"
OVERWRITE="${OVERWRITE:-False}"
CPUS="$SLURM_CPUS_PER_TASK"

mapfile -t ACCESSIONS < "$WF_DIR"/doc/info/a8-carriers-accessions.txt
SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"
accession="${ACCESSIONS[$SLURM_ARRAY_TASK_ID]}"

mkdir -p "$OUT_DIR"

# Set up singularity.
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR"

set -eo pipefail

if [[ -z "$accession" ]]; then
    echo "No accession for array task $SLURM_ARRAY_TASK_ID"
    exit 1

fi

# The final file name matches the ENA downloads (SRR*_1.fastq.gz).
final="$OUT_DIR"/"$accession"_1.fastq.gz

if [[ -s "$final" && "$OVERWRITE" == "False" ]]; then
    echo "$final exists, skipping"
    exit 0

fi

# prefetch puts the file in a directory named for the accession.
sra_file="$SRA_DIR"/"$accession"/"$accession".sra

if [[ ! -s "$sra_file" ]]; then
    echo "Not found: $sra_file"
    exit 1

fi

# Temporary directory for fasterq-dump, which needs 2-3 times the output size.
tmp_dir="$DATA_DIR"/sra_tmp/"$accession"
rm -rf "$tmp_dir"
mkdir -p "$tmp_dir"/work "$tmp_dir"/out
trap 'rm -rf "$tmp_dir"' EXIT

echo "Running fasterq-dump for $accession"
singularity \
    exec \
        --bind "$MYSCRATCH" \
        "$ENV_DIR"/varus.sif \
        fasterq-dump \
            --threads "$CPUS" \
            --temp "$tmp_dir"/work \
            --outdir "$tmp_dir"/out \
            "$sra_file"

# Single-end reads are written as <accession>.fastq. If the run turns out to
# be paired, stop rather than guess.
fq="$tmp_dir"/out/"$accession".fastq

if [[ ! -s "$fq" ]]; then
    echo "Expected single-end output $fq not found. Files written:"
    ls -l "$tmp_dir"/out
    exit 1

fi

# Compress, then move into place only when complete.
echo "Compressing $fq"
if command -v pigz > /dev/null; then
    pigz -p "$CPUS" "$fq"

else
    gzip "$fq"

fi

mv "$fq".gz "$final".partial
mv "$final".partial "$final"

echo "Wrote $final"

if [[ "$REMOVE_SRA" == "True" ]]; then
    rm -rf "$SRA_DIR"/"$accession"
    echo "Removed $SRA_DIR/$accession"

fi
