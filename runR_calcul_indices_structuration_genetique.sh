#!/bin/bash
#SBATCH --job-name=diff_indices_R
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

SPECIES=$1

. /local/env/envconda.sh
conda activate plink_env

Rscript /projects/phenolep/analyses_thibault/script_genomic_TL/R_calcul_indices_structuration_genetique.r "$SPECIES"