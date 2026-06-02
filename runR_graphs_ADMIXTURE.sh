#!/bin/bash
#SBATCH --job-name=diff_indices_R
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

SPECIES=$1

. /local/env/envconda.sh
conda activate /home/genouest/cnrs_umr5175/tlombard/conda_env/admixture_env

Rscript /projects/phenolep/analyses_thibault/script_genomic_TL/ADMIXTURE/R_graphs_ADMIXTURE.r ${SPECIES}