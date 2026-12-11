#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_h1h2
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=01:00:00

### Do carriers of the 16-variant block also carry the usual H1/H2 tag-SNP alleles (10 MAPT markers incl. rs1052553, rs8070723, rs9468)?
### Counts only (cells < 5 suppressed); no IDs.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -f "${R}/mapt_overlap/per_subject.private.tsv" ] || { echo "missing per_subject.private.tsv (run slurm/06 first)"; exit 1; }
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/h1h2_tag_check.py \
  --sheet config/samples_full.private.tsv --standardised "${R}/standardised" \
  --per-subject "${R}/mapt_overlap/per_subject.private.tsv" \
  --out "${R}/mapt_overlap/h1h2_tag_check.tsv" \
  --out-sample "${R}/mapt_overlap/h1h2_per_sample.private.csv"
