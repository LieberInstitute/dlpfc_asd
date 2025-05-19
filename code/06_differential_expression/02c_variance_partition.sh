#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=25G
#SBATCH --job-name=02_VariancePartition
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o /dev/null
#SBATCH -e /dev/null
#SBATCH --mail-type=ALL
#SBATCH --array=1-16%20

## Define loops and appropriately subset each variable for the array task ID
all_spd=(Sp16D01 Sp16D02 Sp16D03 Sp16D04 Sp16D05 Sp16D06 Sp16D07 Sp16D08 Sp16D09 Sp16D10 Sp16D11 Sp16D12 Sp16D13 Sp16D14 Sp16D15 Sp16D16)
#all_spd=(Sp12D01 Sp12D02 Sp12D03 Sp12D04 Sp12D05 Sp12D06 Sp12D07 Sp12D08 Sp12D09 Sp12D10 Sp12D11 Sp12D12)
spd=${all_spd[$(( $SLURM_ARRAY_TASK_ID / 1 % 16 ))]} #12 16

## Explicitly pipe script output to a log
log_path=logs/02c_variance_partition_${spd}_${SLURM_ARRAY_TASK_ID}.txt

{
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

## Edit with your job command
Rscript 02c_variance_partition.R --spd ${spd}

echo "**** Job ends ****"
date

} > $log_path 2>&1

## This script was made using slurmjobs version 1.3.0
## available from http://research.libd.org/slurmjobs/
