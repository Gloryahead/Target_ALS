#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_clinical
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### Revised El Escorial category (and site of onset) by MAPT haplotype status, ALS people. Run after
### slurm/06_mapt_overlap_full.slurm. The job log holds COUNTS ONLY (cells < 5 suppressed). The clinical
### export is read from the home folder; subject IDs are never printed or written.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
PER=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap/per_subject.private.tsv
CLIN=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.clinical_data-export-*.csv | head -1)
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${PER}" ]  || { echo "missing ${PER} (run slurm/06 first)"; exit 1; }
[ -f "${CLIN}" ] || { echo "no clinical_data export CSV in the home folder"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/clinical_by_haplotype.py "${PER}" "${CLIN}" --group ALS \n  --out-csv /xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap/clinical_by_haplotype_ALS.csv
