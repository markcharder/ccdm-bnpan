#!/bin/bash
# Submit the three A08 extract-and-merge steps with dependencies. Run from the workflow root on the HPC:
#   bash scripts/slurm/a8vcf-submit.sh
# Settings (input kind rf/vb, chunk size, paths) are in scripts/slurm/a8vcf-config.sh.
set -eo pipefail
source "$MYSCRATCH"/workflows/ccdm-bnpan/scripts/slurm/a8vcf-config.sh
mkdir -p logs
N=$(list_inputs | wc -l)
[[ "$N" -gt 0 ]] || { echo "No *-$KIND.vcf(.gz) files in $IN_DIR"; exit 1; }
NCH=$(( (N + CHUNK - 1) / CHUNK ))
echo "$N input VCFs (kind: $KIND); extract array 0-$((N - 1)); $NCH chunks of up to $CHUNK"
j1=$(sbatch --parsable --array=0-$((N - 1))%24 scripts/slurm/a8vcf-extract.slurm)
j2=$(sbatch --parsable --dependency=afterok:"$j1" --array=0-$((NCH - 1)) scripts/slurm/a8vcf-merge1.slurm)
j3=$(sbatch --parsable --dependency=afterok:"$j2" scripts/slurm/a8vcf-merge2.slurm)
echo "Submitted: extract $j1 -> merge1 $j2 -> merge2 $j3"
