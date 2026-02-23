#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=30G
#SBATCH --job-name=03h_layer_restricted_vmf_covars
#SBATCH -c 1
#SBATCH -o logs/final_dataset/03h_layer_restricted_vmf_covars.txt
#SBATCH -e logs/final_dataset/03h_layer_restricted_vmf_covars.txt
#SBATCH --mail-type=ALL

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${SLURMD_NODENAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load the R module
module load conda_R/4.5

## List current modules for reproducibility
module list

## Edit with your job command
Rscript 03h_layer_restricted_vmf_covars.R

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.1
## available from http://research.libd.org/slurmjobs/
