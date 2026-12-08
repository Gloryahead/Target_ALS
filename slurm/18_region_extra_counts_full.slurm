#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_extra
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=01:00:00

### How many ADDITIONAL variants (not among the 16) does each sample carry in the MAPT 3'UTR block, ALS vs Control, per set
### and by haplotype status? Group summaries only (mean / median / max per sample, strata < 5 suppressed); no IDs.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${R}/mapt_overlap/per_subject.private.tsv" ] || { echo "missing per_subject.private.tsv (run slurm/06 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/region_extra_counts.py \
  --sheet config/samples_full.private.tsv --standardised "${R}/standardised" \
  --targets config/tau_targets.private.tsv --per-subject "${R}/mapt_overlap/per_subject.private.tsv" \
  --out "${R}/mapt_overlap/region_extra_counts.tsv" \
  --out-sample "${R}/mapt_overlap/region_extra_per_sample.private.csv"
