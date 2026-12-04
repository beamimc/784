#!/bin/bash
#SBATCH --output=/work/users/m/e/melange/bcb784_proj/results/slurm/coloc_susie_%j.out
#SBATCH --error=/work/users/m/e/melange/bcb784_proj/results/slurm/coloc_susie_%j.err
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=4:00:00

# ======== Edit your gene here (hg19) ========
GENE=APOE
CHR=19
TSS=45409053
FLANK=1000000
# ============================================

# ======== Files ========
R_SCRIPT=/work/users/m/e/melange/bcb784_proj/scripts/coloc_susie/01.coloc_susie.R
LD_RDS=/work/users/m/e/melange/bcb784_proj/data/ld/ld_matrices/APOE_ld.rds
GWAS_FILE=/work/users/m/e/melange/bcb784_proj/data/subsetted_data/apoe/gwas_ldl_apoe_region.tsv
EQTL_MARGINAL=/work/users/m/e/melange/bcb784_proj/data/subsetted_data/APOE/eqtl_liver_apoe_only.tsv
EQTL_ISOLATED=none # none = marginal only
OUT_DIR=/work/users/m/e/melange/bcb784_proj/results/APOE
# =======================

# ======== Options ========
H4_THRESHOLD=0.8
RUN_FULL_SUSIE=TRUE           # analysis C (SuSiE on eQTL too)
DROP_KRIGING_OUTLIERS=TRUE
L=10
# =========================

module load r/4.4.0

Rscript "$R_SCRIPT" \
  --gene="$GENE" --chr="$CHR" --tss="$TSS" --flank="$FLANK" \
  --ld_rds="$LD_RDS" --gwas_file="$GWAS_FILE" \
  --eqtl_marginal="$EQTL_MARGINAL" --eqtl_isolated="$EQTL_ISOLATED" \
  --outdir="$OUT_DIR" \
  --L="$L" --h4_threshold="$H4_THRESHOLD" \
  --run_full_susie="$RUN_FULL_SUSIE" --drop_kriging_outliers="$DROP_KRIGING_OUTLIERS"
