# Shared settings for the A08 extract-and-merge jobs (sourced by a8vcf-extract.slurm, a8vcf-merge1.slurm, a8vcf-merge2.slurm and a8vcf-submit.sh).
# Edit here, not on the sbatch command line: variables exported in the submitting shell are not passed to jobs on this system (SBATCH_EXPORT=NONE).
WF_DIR="$MYSCRATCH"/workflows/ccdm-bnpan
IN_DIR="$WF_DIR"/data/vcfbub/out              # per-variety VCFs made by scripts/slurm/vcfbub.slurm
OUT_DIR="$WF_DIR"/data/vcfbub/a8              # samples/ (per-variety A08), chunks/ (level-1 merges), a8-merged-<KIND>.vcf.gz (final)
KIND=rf                                       # rf = vg call output with the panSN prefix removed, all snarl levels (nested SVs kept)
                                              # vb = rf after vcfbub --max-level 0 (top-level snarls only; nested snarls are dropped)
CONTIG=CP123882.1                             # A08 (X5A_ref#0#CP123882.1 before the rename; see doc/info/chromosomes_rename_key.txt)
CHUNK=20                                      # samples per first-level merge (the same chunk size as graphcall_bcftools_csize)
SLIM=1                                        # 1 = drop FORMAT/GL, GP, XD, MAD at extraction (about 3x smaller and faster to merge); GT, DP, AD, GQ are kept
SIF="$WF_DIR"/envs/containers
BCFTOOLS="singularity exec --bind $MYSCRATCH $SIF/varus.sif bcftools"
# One entry per sample: the .vcf.gz if it exists, otherwise the plain .vcf. (find, not ls: ls exits non-zero when one glob has no match, which kills scripts using set -e.)
list_inputs() {
    { find "$IN_DIR" -maxdepth 1 -name "*-$KIND.vcf.gz"
      find "$IN_DIR" -maxdepth 1 -name "*-$KIND.vcf" | while read -r f; do [[ -e "$f.gz" ]] || echo "$f"; done
    } | sort
}
