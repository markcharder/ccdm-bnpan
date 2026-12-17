#!/bin/bash --login

# Call SNPs with Clair3 from the existing long-read BAMs (mapped to X5A by
# revisions-a8lrcall.slurm), A08 region only, one array task per BAM. Every
# variety is called the same way, so SNPs from different varieties are
# directly comparable.
#
# Outputs per sample, in results/revisions/a8clair3/<sample>/:
#   <sample>.snps.vcf.gz      PASS SNPs, QUAL >= MIN_QUAL
#   <sample>.callable.bed     regions with depth >= MIN_DP (from the gVCF), so
#                             a later comparison can tell "same as reference"
#                             from "not covered"
#
# One-time setup on the HPC (check the model names with the ls below):
#   cd $MYSCRATCH/workflows/ccdm-bnpan
#   module load singularity/4.3.5-slurm
#   singularity pull envs/containers/clair3.sif docker://hkubal/clair3:v1.0.10
#   singularity exec envs/containers/clair3.sif ls /opt/models
#   ls results/revisions/a8haps/*_sorted.bam | wc -l      # set --array=0-(N-1)
#   sbatch scripts/slurm/revisions-a8clair3.slurm
#
# Set the models for your chemistry before running (defaults are guesses):
#   MODEL_HIFI, MODEL_ONT_LOCAL (simplex/duplex), MODEL_ONT_SRA (SRR* runs).

#SBATCH --time=12:00:00
#SBATCH --output=logs/a8clair3-%j-%a.out
#SBATCH --error=logs/a8clair3-%j-%a.err
#SBATCH --nodes=1
#SBATCH --job-name=a8clair3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --array=0-69

set -eo pipefail

WF_DIR="$MYSCRATCH"/workflows/ccdm-bnpan
BAM_DIR="$WF_DIR"/results/revisions/a8haps
OUT_ROOT="$WF_DIR"/results/revisions/a8clair3
LOGS_DIR="$WF_DIR"/logs
REF="$WF_DIR"/data/pedigree/inputs/x5a-genome-renamed.fasta
SIF="$WF_DIR"/envs/containers
SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"
CPUS="$SLURM_CPUS_PER_TASK"

CHR=A08
START=7278201          # block start - 2 Mb
END=28504860           # block end + 2 Mb
MIN_MQ=20
MIN_QUAL=20
MIN_DP=10
MODEL_HIFI="${MODEL_HIFI:-hifi_revio}"
MODEL_ONT_LOCAL="${MODEL_ONT_LOCAL:-r1041_e82_400bps_sup_v500}"
MODEL_ONT_SRA="${MODEL_ONT_SRA:-r941_prom_sup_g5014}"

export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR" "$OUT_ROOT" "$LOGS_DIR"

BAMS=("$BAM_DIR"/*_sorted.bam)
BAM="${BAMS[$SLURM_ARRAY_TASK_ID]}"
[[ -s "$BAM" ]] || { echo "No BAM for task $SLURM_ARRAY_TASK_ID"; exit 1; }
SAMPLE="$(basename "$BAM" _sorted.bam)"
OUT="$OUT_ROOT/$SAMPLE"
mkdir -p "$OUT"
echo "Sample: $SAMPLE ($BAM)"

# Model and platform from the sample name.
case "$SAMPLE" in
    *_hifi) PLATFORM=hifi; MODEL="$MODEL_HIFI" ;;
    SRR*)   PLATFORM=ont;  MODEL="$MODEL_ONT_SRA" ;;
    *)      PLATFORM=ont;  MODEL="$MODEL_ONT_LOCAL" ;;
esac
echo "Platform $PLATFORM, model $MODEL"

SAMTOOLS="singularity exec $SIF/varus.sif samtools"
BCFTOOLS="singularity exec $SIF/varus.sif bcftools"

[[ -s "$REF.fai" ]] || $SAMTOOLS faidx "$REF" || true

# A08 region only; drop unmapped, secondary and supplementary alignments, and low mapq.
REGION_BAM="$OUT/$SAMPLE.$CHR.bam"
$SAMTOOLS view --threads "$CPUS" -b -F 2308 -q "$MIN_MQ" -o "$REGION_BAM" "$BAM" "$CHR:$START-$END"
$SAMTOOLS index "$REGION_BAM"
printf "%s\t%d\t%d\n" "$CHR" $((START - 1)) "$END" > "$OUT/region.bed"

# Clair3. Inbred lines, so haploid-precise mode (only 1/1 is a variant); this also
# removes the false heterozygotes that come from mismapped homeologous reads.
singularity exec -B "$WF_DIR" "$SIF"/clair3.sif /opt/bin/run_clair3.sh \
    --bam_fn="$REGION_BAM" \
    --ref_fn="$REF" \
    --threads="$CPUS" \
    --platform="$PLATFORM" \
    --model_path="/opt/models/$MODEL" \
    --output="$OUT/clair3" \
    --sample_name="$SAMPLE" \
    --ctg_name="$CHR" \
    --bed_fn="$OUT/region.bed" \
    --gvcf \
    --haploid_precise \
    --min_mq="$MIN_MQ" \
    --no_phasing_for_fa \
    --remove_intermediate_dir

# High-quality SNPs.
$BCFTOOLS view -f PASS -i "TYPE=\"snp\" && QUAL>=$MIN_QUAL" "$OUT/clair3/merge_output.vcf.gz" \
    -Oz -o "$OUT/$SAMPLE.snps.vcf.gz"
$BCFTOOLS index -t "$OUT/$SAMPLE.snps.vcf.gz"

# Callable regions from the gVCF (reference blocks have INFO/END).
GVCF="$OUT/clair3/merge_output.gvcf.gz"
DPTAG=DP
$BCFTOOLS view -h "$GVCF" | grep -q 'ID=MIN_DP' && DPTAG=MIN_DP
echo "gVCF depth tag: $DPTAG"
$BCFTOOLS query -f "%POS\t%INFO/END\t%REF\t[%$DPTAG]\n" "$GVCF" \
    | awk -v d="$MIN_DP" -v c="$CHR" 'BEGIN{OFS="\t"} $4 != "." && $4 >= d { e = ($2 == "." ? $1 + length($3) - 1 : $2); print c, $1 - 1, e }' \
    | sort -k2,2n \
    | awk 'BEGIN{OFS="\t"} NR==1{c=$1; s=$2; e=$3; next} $2 <= e { if ($3 > e) e = $3; next } { print c, s, e; s=$2; e=$3 } END{ if (NR > 0) print c, s, e }' \
    > "$OUT/$SAMPLE.callable.bed"

echo "SNPs: $($BCFTOOLS view -H "$OUT/$SAMPLE.snps.vcf.gz" | wc -l)"
echo "Callable Mb: $(awk '{s += $3 - $2} END{print s / 1e6}' "$OUT/$SAMPLE.callable.bed")"

# Tidy up large intermediates; keep the VCFs and BED.
rm -f "$REGION_BAM" "$REGION_BAM.bai"
