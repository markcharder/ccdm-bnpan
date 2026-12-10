#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --error=logs/a8dnld-%a.err
#SBATCH --output=logs/a8dnld-%a.out
#SBATCH --array=0-24%5
#SBATCH --job-name=a8-dnld
#SBATCH --partition=copy

WF_DIR=$MYSCRATCH/workflows/ccdm-bnpan/
OUT_DIR="$WF_DIR"/data/longreads/
mkdir -p $OUT_DIR
a8_carriers=($(cat "$WF_DIR"/doc/info/a8-carriers-urls.txt))
url_current="${a8_carriers[$SLURM_ARRAY_TASK_ID]}"
outfile="$OUT_DIR"/"$(basename "$url_current")"

wget --tries=0 --retry-connrefused --waitretry=30 \
     --timeout=60 --read-timeout=60 -O "$outfile" "$url_current"
