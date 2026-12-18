#!/bin/bash --login

# Force-genotype each long-read BAM at a fixed list of A08 block SNP sites (one array task per BAM). For every site it reports
# depth, reference reads, ALT reads and the ALT fraction, regardless of whether a variant caller called the site. This puts the
# SRA R9.4.1 and local R10.4.1 / HiFi runs on one metric and turns "not called" into a measurement.
#
# Same read filters as revisions-a8clair3.slurm: no unmapped, secondary or supplementary alignments, MAPQ >= 20; no base-quality
# filter (nanopore base qualities are not well calibrated) and no BAQ.
#
# Sites file (CHROM POS REF ALT, tab-separated, no header), written locally by R/analysis/revisions-a8svs-tiers.R:
#   R/outputs/revisions-a8svs-tiers-sites.tsv
# Copy it to the same path in the workflow directory on the HPC before submitting:
#   rsync -avP R/outputs/revisions-a8svs-tiers-sites.tsv <hpc>:"$MYSCRATCH"/workflows/ccdm-bnpan/R/outputs/
#
# Run (from the workflow root on the HPC):
#   mkdir -p logs && sbatch scripts/slurm/revisions-a8forced.slurm
#   # test one BAM first:  sbatch --array=0 scripts/slurm/revisions-a8forced.slurm
# Each task writes results/revisions/a8forced/<sample>.tsv. When all tasks have finished, merge them:
#   cd results/revisions/a8forced && awk 'FNR > 1 || NR == 1' *.tsv > forced_genotypes.tsv
# Copy forced_genotypes.tsv back to R/outputs/ (it is small). Suggested interpretation: depth >= 8; ALT fraction >= 0.8 variant,
# <= 0.1 reference, otherwise ambiguous (mixed sample, heterogeneous seed lot, or low depth).

#SBATCH --time=01:00:00
#SBATCH --output=logs/a8forced-%j-%a.out
#SBATCH --error=logs/a8forced-%j-%a.err
#SBATCH --nodes=1
#SBATCH --job-name=a8forced
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --array=0-69

set -eo pipefail

WF_DIR="$MYSCRATCH"/workflows/ccdm-bnpan
BAM_DIR="$WF_DIR"/results/revisions/a8haps
# Defaults: the 1,219-site list and the a8forced2 output folder. (The first run used revisions-a8svs-tiers-sites.tsv, 209 sites, into
# a8forced.) Variables exported in the submitting shell are NOT passed to jobs on this system (SBATCH_EXPORT=NONE), so to change them
# either edit the two defaults below or submit with:
#   sbatch --export=ALL,A8_SITES=<file in R/outputs>,A8_OUT=<folder> scripts/slurm/revisions-a8forced.slurm
OUT_DIR="$WF_DIR"/results/revisions/"${A8_OUT:-a8forced2}"
REF="$WF_DIR"/data/pedigree/inputs/x5a-genome-renamed.fasta
SITES="$WF_DIR"/R/outputs/"${A8_SITES:-revisions-a8svs-forced-sites-v2.tsv}"
SIF="$WF_DIR"/envs/containers
MIN_MQ=20
SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"

export SINGULARITY_CACHEDIR="$MYSCRATCH/.singularity"
module load singularity/4.3.5-slurm
unset SBATCH_EXPORT
mkdir -p "$SINGULARITY_CACHEDIR" "$OUT_DIR" "$WF_DIR"/logs

[[ -s "$SITES" ]] || { echo "Sites file not found: $SITES"; exit 1; }
BAMS=("$BAM_DIR"/*_sorted.bam)
BAM="${BAMS[$SLURM_ARRAY_TASK_ID]}"
[[ -s "$BAM" ]] || { echo "No BAM for task $SLURM_ARRAY_TASK_ID"; exit 1; }
SAMPLE="$(basename "$BAM" _sorted.bam)"
OUT="$OUT_DIR/$SAMPLE.tsv"
echo "Sample: $SAMPLE ($BAM)"
echo "Sites: $SITES ($(wc -l < "$SITES") lines); output: $OUT_DIR"

SAMTOOLS="singularity exec -B $WF_DIR $SIF/varus.sif samtools"
[[ -s "$REF.fai" ]] || $SAMTOOLS faidx "$REF" || true
[[ -s "$BAM.bai" || -s "${BAM%.bam}.bai" ]] || $SAMTOOLS index "$BAM"

# Positions as a BED file (0-based start) so mpileup only visits the sites.
BED="$OUT_DIR/$SAMPLE.sites.bed"
awk 'BEGIN{OFS="\t"} {print $1, $2 - 1, $2}' "$SITES" > "$BED"

echo -e "run\tchrom\tpos\tref\talt\tdepth\tref_reads\talt_reads\talt_fraction" > "$OUT"
$SAMTOOLS mpileup -f "$REF" -l "$BED" -q "$MIN_MQ" -Q 0 -B -d 100000 --ff 2308 "$BAM" 2>/dev/null \
  | awk -v run="$SAMPLE" 'BEGIN{OFS="\t"}
      FNR == NR { alt[$1 ":" $2] = $4; ref[$1 ":" $2] = $3; seen[$1 ":" $2] = 0; next }
      { k = $1 ":" $2; if (!(k in alt)) next
        seen[k] = 1
        s = $5; gsub(/\^./, "", s); gsub(/\$/, "", s)
        # Remove indel annotations (+3ACG, -2TT) whose letters would otherwise be counted as bases.
        while (match(s, /[+-][0-9]+/)) { n = substr(s, RSTART + 1, RLENGTH - 1) + 0; s = substr(s, 1, RSTART - 1) substr(s, RSTART + RLENGTH + n) }
        s = toupper(s)
        nr = gsub(/[.,]/, "", s); na = gsub(alt[k], "", s); d = $4
        print run, $1, $2, ref[k], alt[k], d, nr, na, (d > 0 ? na / d : 0) }
      END { for (k in seen) if (!seen[k]) { split(k, a, ":"); print run, a[1], a[2], ref[k], alt[k], 0, 0, 0, 0 } }' "$SITES" - >> "$OUT"
rm -f "$BED"
echo "Wrote $OUT ($(( $(wc -l < "$OUT") - 1 )) sites)"
