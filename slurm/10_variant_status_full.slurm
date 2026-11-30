#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_varstatus
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### Known ALS-associated variants carried by ALS and Control people: sequencing-derived (wgs_metadata) vs reported by
### the clinical site (clinical_data), plus a C9orf72 agreement table. COUNTS ONLY (cells < 5 suppressed); no IDs.
### Run after slurm/06_mapt_overlap_full.slurm (it needs per_subject.private.tsv for the 208 people and their group).
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
OUT=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap
PER=${OUT}/per_subject.private.tsv
META=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.wgs_metadata-export-*.csv | head -1)
CLIN=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.clinical_data-export-*.csv | head -1)
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${PER}" ] || { echo "missing ${PER} (run slurm/06 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/variant_status_by_group.py "${PER}" "${META}" "${CLIN}" \
  --out-csv "${OUT}/variant_status_by_group.csv"
