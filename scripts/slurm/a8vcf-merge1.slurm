#!/bin/bash --login

# Step 2 of 3. Hierarchical merge, first level: array task k merges samples [k*CHUNK, (k+1)*CHUNK) of the A08 files into one chunk VCF.
# bcftools merge with default settings, as in workflows/graphcall.nf (bcftools_merge). Submitted by a8vcf-submit.sh with the right array size.

#SBATCH --time=06:00:00
#SBATCH --output=logs/a8vcf-merge1-%a.out
#SBATCH --error=logs/a8vcf-merge1-%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --job-name=a8vcf-m1
#SBATCH --array=0-19

set -eo pipefail
source "$MYSCRATCH"/workflows/ccdm-bnpan/scripts/slurm/a8vcf-config.sh
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$OUT_DIR"/chunks

mapfile -t FILES < <(ls "$OUT_DIR"/samples/*.a8.vcf.gz | sort)
START=$(( SLURM_ARRAY_TASK_ID * CHUNK ))
SEL=("${FILES[@]:START:CHUNK}")
[[ ${#SEL[@]} -gt 0 ]] || { echo "No files for chunk $SLURM_ARRAY_TASK_ID (have ${#FILES[@]} samples)"; exit 1; }
OUT="$OUT_DIR"/chunks/chunk_$(printf '%02d' "$SLURM_ARRAY_TASK_ID").vcf.gz
echo "Chunk $SLURM_ARRAY_TASK_ID: ${#SEL[@]} of ${#FILES[@]} samples -> $OUT"
for f in "${SEL[@]}"; do [[ -s "$f.csi" ]] || { echo "Missing index for $f"; exit 1; }; done

$BCFTOOLS merge --threads "$SLURM_CPUS_PER_TASK" --output-type z --output "$OUT".tmp "${SEL[@]}"
mv "$OUT".tmp "$OUT"
$BCFTOOLS index --threads "$SLURM_CPUS_PER_TASK" "$OUT"
echo "Records: $($BCFTOOLS index -n "$OUT"); samples: $($BCFTOOLS query -l "$OUT" | wc -l)"
