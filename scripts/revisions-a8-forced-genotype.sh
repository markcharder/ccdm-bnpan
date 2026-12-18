#!/bin/bash --login
# Force-genotype every long-read BAM at a fixed list of A08 block SNP sites, reporting depth and ALT read fraction
# instead of a variant call. This puts SRA R9.4.1 and local R10.4.1 / HiFi runs on one metric and replaces "not called"
# with an allele fraction. Sites: R/outputs/revisions-a8svs-tiers-sites.tsv (CHROM POS REF ALT; written by
# R/analysis/revisions-a8svs-tiers.R). Run from the workflow root on the HPC; BAMs are the X5A mappings in
# results/revisions/a8haps/ (one row per run and site in the output).
# Usage: bash scripts/revisions-a8-forced-genotype.sh
# Output: results/revisions/a8haps/forced_genotypes.tsv (run, chrom, pos, ref, alt, depth, ref_reads, alt_reads, alt_fraction);
#         copy it back to R/outputs/ for analysis. Suggested calls: ALT fraction >= 0.8 variant, <= 0.1 reference, otherwise
#         ambiguous (mixed sample, heterogeneous seed lot, or low depth). Require depth >= 8.
set -euo pipefail
REF=data/pedigree/inputs/x5a-genome-renamed.fasta
SITES=R/outputs/revisions-a8svs-tiers-sites.tsv
BAMDIR=results/revisions/a8haps
OUT="$BAMDIR/forced_genotypes.tsv"
awk 'BEGIN{OFS="\t"} {print $1, $2 - 1, $2}' "$SITES" > "$BAMDIR/forced_sites.bed"
echo -e "run\tchrom\tpos\tref\talt\tdepth\tref_reads\talt_reads\talt_fraction" > "$OUT"
for bam in "$BAMDIR"/*.bam; do
  run=$(basename "$bam" .bam)
  echo "$run" >&2
  samtools mpileup -f "$REF" -l "$BAMDIR/forced_sites.bed" -Q 0 -q 0 -B -d 100000 "$bam" 2>/dev/null \
    | awk -v run="$run" 'BEGIN{OFS="\t"}
        FNR == NR { alt[$1 ":" $2] = $4; ref[$1 ":" $2] = $3; next }
        { k = $1 ":" $2; if (!(k in alt)) next
          s = $5; gsub(/\^./, "", s); gsub(/\$/, "", s); s = toupper(s)
          nr = gsub(/[.,]/, "", s); na = gsub(alt[k], "", s); d = $4
          print run, $1, $2, ref[k], alt[k], d, nr, na, (d > 0 ? na / d : 0) }' "$SITES" - >> "$OUT"
done
echo "Wrote $OUT"
