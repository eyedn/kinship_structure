#!/usr/bin/env bash

###############################################################################
#           Aydin Loid Karatas
#           ---
#           University of Southern California
#           Department of Quantitative and Computational Biology
#           Mooney Lab
#           ---
#           analyze_kinship_degrees.slurm.sh
###############################################################################

#SBATCH --job-name=kinshipDegreesAnalysis
#SBATCH -p qcb
#SBATCH -A jazlynmo_738
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home1/karatas/logs/kinshipDegrees/%j.%x.out
#SBATCH --error=/home1/karatas/logs/kinshipDegrees/%j.%x.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=karatas@usc.edu

set -euo pipefail
: "${SLURM_SUBMIT_DIR:?Submit this script with sbatch}"
# Slurm starts in --chdir, or in the submission directory when omitted.
project_dir="$(pwd)"
module purge
ml rstats/4.5.1

Rscript "$project_dir/analyze_simulated_kinship_degrees.R" "$@"
