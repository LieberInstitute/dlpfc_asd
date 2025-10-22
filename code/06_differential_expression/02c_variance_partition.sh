#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=25G
#SBATCH --job-name=02_VariancePartition
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o /dev/null
#SBATCH -e /dev/null
#SBATCH --mail-type=ALL
#SBATCH --array=1-11

## Define loops and appropriately subset each variable for the array task ID
#all_spd=(Sp09D01 Sp09D02 Sp09D03 Sp09D04 Sp09D05 Sp09D06 Sp09D07 Sp09D08 Sp09D09)
#all_spd=(Sp16D01 Sp16D02 Sp16D03 Sp16D04 Sp16D05 Sp16D06 Sp16D07 Sp16D08 Sp16D09 Sp16D10 Sp16D11 Sp16D12 Sp16D13 Sp16D14 Sp16D15 Sp16D16)
#all_spd=(Sp11D01 Sp11D02 Sp11D03 Sp11D04 Sp11D05 Sp11D06 Sp11D07 Sp11D08 Sp11D09 Sp11D10 Sp11D11)
all_spd=(L1~Sp11D01 L1~Sp11D04 L1~Sp11D08 L2~Sp11D09 L3~Sp11D11 L4~Sp11D02 L5_4~Sp11D07 L5~Sp11D06   L6~Sp11D10 WM~Sp11D03 WM~Sp11D05)
spd=${all_spd[$(( $SLURM_ARRAY_TASK_ID / 1 % 11 ))]} #12 16

## Explicitly pipe script output to a log
log_path=logs/final_dataset/02c_variance_partition_${spd}_${SLURM_ARRAY_TASK_ID}.txt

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
module load conda_R/4.5

## List current modules for reproducibility
module list

## Edit with your job command
Rscript 02c_variance_partition.R --spd ${spd}

echo "**** Job ends ****"
date

} > $log_path 2>&1

## This script was made using slurmjobs version 1.3.0
## available from http://research.libd.org/slurmjobs/
