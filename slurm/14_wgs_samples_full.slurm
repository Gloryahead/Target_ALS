#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_wgssamples
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### WGS metadata: which fields differ between a person's samples, short-read vs long-read agreement, and
### one-row-per-person files (short-read first, long-read first). The log holds COUNTS ONLY (cells < 5 suppressed).
### The two CSVs have REAL subject IDs: they stay on xdisk (mode 600, *.private.csv, git-ignored), never shared or
### pasted. Run after slurm/12_full_tables_full.slurm.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
OUT=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${OUT}/wgs_metadata_full.private.csv" ] || { echo "missing wgs_metadata_full.private.csv (run slurm/12 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/wgs_samples.py "${OUT}/wgs_metadata_full.private.csv" \
  --out-one-row "${OUT}/wgs_metadata_sr_first.private.csv" --rule sr
"${MC}" run -n wgs_env python scripts/wgs_samples.py "${OUT}/wgs_metadata_full.private.csv" \
  --out-one-row "${OUT}/wgs_metadata_lr_first.private.csv" --rule lr > /dev/null
echo "wrote wgs_metadata_sr_first.private.csv and wgs_metadata_lr_first.private.csv"
