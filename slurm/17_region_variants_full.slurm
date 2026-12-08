#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_region
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=01:00:00

### Does the MAPT 3'UTR block (chr17:46025034-46027234, GRCh38) hold more variants than the 16 targets? Every distinct
### variant in the region across all samples, per set x group, with carriers (het/hom) and how many of its carriers carry
### ALL / SOME / NONE of the 16 targets. COUNTS ONLY (cells < 5 suppressed); no subject IDs in the log or the TSV.
### Needs config/tau_targets.private.tsv (the 16 targets) and per_subject.private.tsv from slurm/06.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${R}/mapt_overlap/per_subject.private.tsv" ] || { echo "missing per_subject.private.tsv (run slurm/06 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/region_variants.py \
  --sheet config/samples_full.private.tsv --standardised "${R}/standardised" \
  --targets config/tau_targets.private.tsv --per-subject "${R}/mapt_overlap/per_subject.private.tsv" \
  --out "${R}/mapt_overlap/region_variants.tsv"
