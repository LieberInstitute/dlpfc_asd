#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=200G
#SBATCH --job-name=02_run_RCTD
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o /dev/null
#SBATCH -e /dev/null
#SBATCH --mail-type=ALL
#SBATCH --array=1-32%10

## Define loops and appropriately subset each variable for the array task ID
all_cell_type_col=(cellType_broad_hc cellType_layer)
cell_type_col=${all_cell_type_col[$(( $SLURM_ARRAY_TASK_ID / 16 % 2 ))]}

all_sample=(Br1204 Br2239 Br2371 Br2701 Br2708 Br5311 Br5558 Br5572 Br5586 Br6197 Br6279 Br8007 Br8218 Br8469 Br8545 Br8580)
sample=${all_sample[$(( $SLURM_ARRAY_TASK_ID / 1 % 16 ))]}

## Explicitly pipe script output to a log
log_path=logs/02_run_RCTD_${cell_type_col}_${sample}_${SLURM_ARRAY_TASK_ID}.txt

## log_path=logs/02_run_RCTD_${cell_type_col}_${sample}_${SLURM_ARRAY_TASK_ID}.txt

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
Rscript 02_run_RCTD.R --cell_type_col ${cell_type_col} --sample ${sample}

## Rscript 02_run_RCTD.R --cell_type_col ${cell_type_col} --sample ${sample}

echo "**** Job ends ****"
date

} > $log_path 2>&1

## This script was made using slurmjobs version 1.3.0
## available from http://research.libd.org/slurmjobs/

