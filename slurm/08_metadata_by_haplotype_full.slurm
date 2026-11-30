#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_metadata
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### MAPT haplotype status by WGS metadata: genetic ancestry, ALS-associated variant status, C9orf72 / ATXN2 repeat
### expansion, sex. Run after slurm/06_mapt_overlap_full.slurm. The job log holds COUNTS ONLY (cells < 5 suppressed);
### subject IDs are never printed or written. Also writes a counts-only CSV next to the other overlap results.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
OUT=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap
PER=${OUT}/per_subject.private.tsv
META=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.wgs_metadata-export-*.csv | head -1)
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${PER}" ]  || { echo "missing ${PER} (run slurm/06 first)"; exit 1; }
[ -f "${META}" ] || { echo "no wgs_metadata export CSV in the home folder"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/metadata_by_haplotype.py "${PER}" "${META}" \
  --out-csv "${OUT}/metadata_by_haplotype.csv"
