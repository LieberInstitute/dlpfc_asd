#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=16G
#SBATCH --job-name=01_v1_v2_comparison
#SBATCH -c 1
#SBATCH -t 2:00:00
#SBATCH -o ../../processed-data/07_probe_issues/01_v1_v2_comparison.txt
#SBATCH -e ../../processed-data/07_probe_issues/01_v1_v2_comparison.txt

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load the R module
module load conda_R/4.4.x

## List current modules for reproducibility
module list

Rscript 01_v1_v2_comparison.R

echo "**** Job ends ****"
date
