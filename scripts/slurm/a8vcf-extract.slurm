#!/bin/bash --login

# Step 1 of 3. One array task per variety: stream the whole-genome vg call VCF once, keep the header and the A08 records only, bgzip and index.
# The VCFs are plain text (or bgzipped); a single pass with awk is faster than indexing a multi-GB text file first. Settings: a8vcf-config.sh.
# Normally submitted through scripts/slurm/a8vcf-submit.sh, which sets the array size and the dependencies for steps 2 and 3.
#   Test one first:  sbatch --array=0 scripts/slurm/a8vcf-extract.slurm

#SBATCH --time=02:00:00
#SBATCH --output=logs/a8vcf-extract-%a.out
#SBATCH --error=logs/a8vcf-extract-%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --job-name=a8vcf-x
#SBATCH --array=0-397%24

set -eo pipefail
source "$MYSCRATCH"/workflows/ccdm-bnpan/scripts/slurm/a8vcf-config.sh
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR" "$OUT_DIR"/samples "$WF_DIR"/logs

mapfile -t INPUTS < <(list_inputs)
VCF="${INPUTS[$SLURM_ARRAY_TASK_ID]}"
[[ -s "$VCF" ]] || { echo "No input for task $SLURM_ARRAY_TASK_ID (found ${#INPUTS[@]} $KIND files in $IN_DIR)"; exit 1; }
SAMPLE="$(basename "$VCF")"; SAMPLE="${SAMPLE%%-${KIND}.vcf*}"
OUT="$OUT_DIR"/samples/"$SAMPLE".a8.vcf.gz
echo "Task $SLURM_ARRAY_TASK_ID: $SAMPLE ($VCF) -> $OUT"
if [[ -s "$OUT.csi" ]]; then echo "Already done."; exit 0; fi

if [[ "$VCF" == *.gz ]]; then READ=(zcat "$VCF"); else READ=(cat "$VCF"); fi
if [[ "$SLIM" == 1 ]]; then
    FIX=($BCFTOOLS annotate -x FORMAT/GL,FORMAT/GP,FORMAT/XD,FORMAT/MAD --threads "$SLURM_CPUS_PER_TASK" -Oz -o "$OUT".tmp -)
else
    FIX=($BCFTOOLS view --threads "$SLURM_CPUS_PER_TASK" -Oz -o "$OUT".tmp -)
fi
# Header lines are kept, except ##contig lines of other chromosomes; records are kept when CHROM is A08. The panSN prefix (X5A_ref#0#) is removed from
# the contig name in the header and in the records, so the header and records always agree (a vg call VCF can have a prefixed header and plain records).
"${READ[@]}" \
  | awk -F'\t' -v OFS='\t' -v c="$CONTIG" '
      /^##contig/ { if (index($0, c ",") > 0) { sub(/ID=[^,>]*#/, "ID="); print }; next }
      /^#/        { print; next }
      { chrom = $1; sub(/^.*#/, "", chrom); if (chrom == c) { $1 = chrom; print } }' \
  | "${FIX[@]}"
mv "$OUT".tmp "$OUT"
$BCFTOOLS index --threads "$SLURM_CPUS_PER_TASK" "$OUT"
echo "Records: $($BCFTOOLS index -n "$OUT"); samples: $($BCFTOOLS query -l "$OUT" | tr '\n' ' ')"
