#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_visits
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### Clinical visits: which fields change between visits + one-row-per-person files (latest and first visit).
### The log holds COUNTS ONLY (cells < 5 suppressed). The two CSVs have REAL subject IDs: they stay on xdisk
### (mode 600, *.private.csv, git-ignored), never shared or pasted. Run after slurm/12_full_tables_full.slurm.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
OUT=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${OUT}/clinical_data_full.private.csv" ] || { echo "missing clinical_data_full.private.csv (run slurm/12 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/clinical_visits.py "${OUT}/clinical_data_full.private.csv" \
  --out-one-row "${OUT}/clinical_latest_visit.private.csv" --rule latest
"${MC}" run -n wgs_env python scripts/clinical_visits.py "${OUT}/clinical_data_full.private.csv" \
  --out-one-row "${OUT}/clinical_first_visit.private.csv" --rule first > /dev/null
echo "wrote clinical_latest_visit.private.csv and clinical_first_visit.private.csv"
