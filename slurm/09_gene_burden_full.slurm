#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_genes
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2gb
#SBATCH --time=04:00:00

### Most frequently mutated genes (snpEff HIGH/MODERATE) per set x group, from the pipeline's annotated VCFs, plus a
### top-20 bar plot per set. Run after slurm/04_pipeline_full.slurm. Log + CSV + PNGs hold COUNTS ONLY (cells < 5
### suppressed); subject IDs are never printed or written. No population-frequency filter (see gene_burden.py).
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
OUT=${R}/gene_burden
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -d "${R}/annotated" ] || { echo "missing ${R}/annotated (the pipeline has not finished)"; exit 1; }
mkdir -p "${OUT}"
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/gene_burden.py \
  --sheet config/samples_full.private.tsv --annotated "${R}/annotated" \
  --out "${OUT}/gene_counts.csv" --threads "${SLURM_CPUS_PER_TASK:-8}"
"${MC}" run -n wgs_r_env Rscript scripts/gene_burden_plot.R --counts "${OUT}/gene_counts.csv" --outdir "${OUT}/figures"
ls "${OUT}/figures" | wc -l
