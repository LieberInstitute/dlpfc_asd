#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=25G
#SBATCH --job-name=05_BayesSpace_test_offset
#SBATCH -c 1
#SBATCH -o /dev/null
#SBATCH -e /dev/null
#SBATCH --mail-type=ALL
#SBATCH --array=2-28

## Explicitly pipe script output to a log
log_path=logs/final_dataset/05_BayesSpace_test_offset_k${SLURM_ARRAY_TASK_ID}_pca.txt

{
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
Rscript 05_BayesSpace_test_offset.R --spe spe_postQC --dimred HARMONY --name PCA_Harmony

echo "**** Job ends ****"
date

} > $log_path 2>&1

## This script was made using slurmjobs version 1.1.0
## available from http://research.libd.org/slurmjobs/
