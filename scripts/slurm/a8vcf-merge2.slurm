#!/bin/bash --login

# Step 3 of 3. Final merge of the chunk VCFs into one A08 VCF with all varieties (workflows/graphcall.nf bcftools_merge_final).
# Output: data/vcfbub/a8/a8-merged-<KIND>.vcf.gz (+ .csi). Also writes the sample list and a per-sample record-count check.

#SBATCH --time=12:00:00
#SBATCH --output=logs/a8vcf-merge2.out
#SBATCH --error=logs/a8vcf-merge2.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --job-name=a8vcf-m2

set -eo pipefail
source "$MYSCRATCH"/workflows/ccdm-bnpan/scripts/slurm/a8vcf-config.sh
export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT

mapfile -t CHUNKS < <(ls "$OUT_DIR"/chunks/chunk_*.vcf.gz | sort)
OUT="$OUT_DIR"/a8-merged-"$KIND".vcf.gz
echo "Merging ${#CHUNKS[@]} chunks -> $OUT"
for f in "${CHUNKS[@]}"; do [[ -s "$f.csi" ]] || { echo "Missing index for $f"; exit 1; }; done

if [[ ${#CHUNKS[@]} -gt 1 ]]; then
    $BCFTOOLS merge --threads "$SLURM_CPUS_PER_TASK" --output-type z --output "$OUT".tmp "${CHUNKS[@]}"
    mv "$OUT".tmp "$OUT"
else
    cp "${CHUNKS[0]}" "$OUT"
fi
$BCFTOOLS index --threads "$SLURM_CPUS_PER_TASK" "$OUT"
$BCFTOOLS query -l "$OUT" > "$OUT_DIR"/a8-merged-"$KIND".samples.txt
NS=$(wc -l < "$OUT_DIR"/a8-merged-"$KIND".samples.txt); NU=$(sort -u "$OUT_DIR"/a8-merged-"$KIND".samples.txt | wc -l)
echo "Records: $($BCFTOOLS index -n "$OUT"); samples: $NS (unique: $NU)"
N_IN=$(list_inputs | wc -l)
[[ "$NS" == "$N_IN" ]] || echo "WARNING: $NS samples in the merge but $N_IN input VCFs"
