#!/bin/bash --login

#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --error=logs/a8dnld-%a.err
#SBATCH --output=logs/a8dnld-%a.out
#SBATCH --partition=copy

WF_DIR=$MYSCRATCH/workflows/ccdm-bnpan/
OUT_DIR="$WF_DIR"/data/longreads/
mkdir -p $OUT_DIR
a8_carriers=($(cat "$WF_DIR"/doc/info/a8-carriers-urls.txt))

for url_current in "${a8_carriers[@]}"; do
    outfile="$OUT_DIR"/"$(basename "$url_current")"
    lftp -e "pget -n 4 -c ftp://$url_current -o $outfile; quit"
done
