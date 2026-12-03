#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_fulltables
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:15:00

### PRIVATE full clinical_data and wgs_metadata (every column, every row) for the 208 people, with group and haplotype
### status added in front. The CSVs have REAL subject IDs: they stay on xdisk (mode 600, *.private.csv, git-ignored),
### never shared or pasted. The job log holds only counts. Run after slurm/06_mapt_overlap_full.slurm.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
OUT=/xdisk/haining/maarowosegbe/target_als_full/results/mapt_overlap
META=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.wgs_metadata-export-*.csv | head -1)
CLIN=$(ls -t /home/u11/maarowosegbe/collections.natural_history_study.clinical_data-export-*.csv | head -1)
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${OUT}/per_subject.private.tsv" ] || { echo "missing per_subject.private.tsv (run slurm/06 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/full_tables_for_people.py "${OUT}/per_subject.private.tsv" "${META}" "${CLIN}" "${OUT}"
