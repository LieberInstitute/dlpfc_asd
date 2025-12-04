#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=25G
#SBATCH --job-name=10_cleaningY
#SBATCH -c 1
#SBATCH -o logs/final_dataset/10_cleaningY_%A_%a.txt
#SBATCH -e logs/final_dataset/10_cleaningY_%A_%a.txt
#SBATCH --array=1-3  
#SBATCH --mail-type=ALL

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${SLURMD_NODENAME}"
echo "SLURM_ARRAY_TASK_ID = $SLURM_ARRAY_TASK_ID"

# --- List of domains ---
DOMAINS=("L3~Sp11D11" "L4~Sp11D02" "L5_4~Sp11D07")

# --- Pick domain based on SLURM array index ---
DOMAIN=${DOMAINS[$SLURM_ARRAY_TASK_ID-1]}

echo "Running for domain: $DOMAIN"

## Load the R module
module load conda_R/4.5

## List current modules for reproducibility
module list

## Edit with your job command
Rscript 10_cleaningY.R $DOMAIN

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.1
## available from http://research.libd.org/slurmjobs/
