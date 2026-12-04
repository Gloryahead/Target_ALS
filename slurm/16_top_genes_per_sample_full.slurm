#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_topgenes
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=08:00:00

### Top 10 most-mutated genes FOR EACH SAMPLE (HIGH/MODERATE snpEff impact), from the pipeline's annotated VCFs.
### The two CSVs hold per-person data with REAL subject IDs: they stay on xdisk (mode 600, *.private.csv, git-ignored),
### never shared or pasted. The job log holds only counts. Run after slurm/04_pipeline_full.slurm.
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
OUT=${R}/gene_burden
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba

[ -d "${R}/annotated" ] || { echo "missing ${R}/annotated (the pipeline has not finished)"; exit 1; }
mkdir -p "${OUT}"
cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env python scripts/top_genes_per_sample.py \
  --sheet config/samples_full.private.tsv --annotated "${R}/annotated" \
  --prefix "${OUT}/top10_genes_per_sample" --threads "${SLURM_CPUS_PER_TASK:-4}"
