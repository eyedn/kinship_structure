#!/usr/bin/env bash

###############################################################################
#           Aydin Loid Karatas
#           ---
#           University of Southern California
#           Department of Quantitative and Computational Biology
#           Mooney Lab
#           ---
#           simulate_kinship_degrees.slurm.sh
###############################################################################

#SBATCH --job-name=kinshipDegreesSim
#SBATCH -p qcb
#SBATCH -A jazlynmo_738
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home1/karatas/logs/kinshipDegrees/%A_%a.%x.out
#SBATCH --error=/home1/karatas/logs/kinshipDegrees/%A_%a.%x.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=karatas@usc.edu

set -euo pipefail
: "${SLURM_SUBMIT_DIR:?Submit this script with sbatch}"
# Slurm starts in --chdir, or in the submission directory when omitted.
project_dir="$(pwd)"
module purge
ml rstats/4.5.1

# Each array task receives the complete expected size list and its own index.
: "${SLURM_ARRAY_TASK_ID:?Simulation requires an array task index}"
Rscript "$project_dir/simulated_kinship_degrees.R" "$@" \
  --task-index "$SLURM_ARRAY_TASK_ID"
