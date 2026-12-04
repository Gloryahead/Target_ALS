#!/bin/bash
# --------------------------------------------------------------
### Request resources
# --------------------------------------------------------------
#SBATCH --job-name=target_als_full_v06check
#SBATCH --output=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.out
#SBATCH --error=/xdisk/haining/maarowosegbe/target_als_full/logs/slurm/%x-%j.err
#SBATCH --account=haining
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=00:30:00

### Which of two candidate A>C positions for target V06 tracks the MAPT haplotype: 46025499 (ours, rs17574040) or
### 46025497 (a collaborator's list, rs1203479197)? Carrier counts per set x group (counts only; no subject IDs).
### If 46025499 is the haplotype SNP its carrier counts match the other targets (about the same n_carriers).
set -eo pipefail
SCRIPT_BASE=/home/u11/maarowosegbe/Target_ALS
R=/xdisk/haining/maarowosegbe/target_als_full/results
export MAMBA_ROOT_PREFIX=/groups/haining/maarowosegbe/micromamba
MC=/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba
T=$(mktemp -d)
printf 'label\tchrom\tpos\tref\talt\nours_46025499\tchr17\t46025499\tA\tC\ntheirs_46025497\tchr17\t46025497\tA\tC\n' > "${T}/targets.tsv"

cd "${SCRIPT_BASE}"
"${MC}" run -n wgs_env bcftools --version | head -1
"${MC}" run -n wgs_env python scripts/check_target_variants.py \
  --sheet config/samples_full.private.tsv --standardised "${R}/standardised" \
  --targets "${T}/targets.tsv" --out "${R}/mapt_overlap/v06_position_check.tsv"
echo "set  group  label  n_subjects  n_carriers  n_het  n_hom"
cut -f1,2,4,9,10,11,12 "${R}/mapt_overlap/v06_position_check.tsv" | tail -n +2
echo "--- reference: the same two labels from the main run, V06 and a neighbour for comparison ---"
awk -F'\t' 'NR==1 || $4=="V06" || $4=="V07"' "${R}/mapt_overlap/target_variant_carriers.tsv" | cut -f1,2,4,9,10,11,12
rm -rf "${T}"
