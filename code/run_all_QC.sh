#!/bin/bash
#SBATCH -p shared
#SBATCH --mem=2G
#SBATCH --job-name=run_all
#SBATCH -c 1
#SBATCH -t 10:00
#SBATCH -o run_all_QC.txt
#SBATCH -e run_all_QC.txt

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

repo_dir=$(git rev-parse --show-toplevel)

################################################################################
#   Quality Control
################################################################################

cd $repo_dir/code/02_build_spe
job_id_1_1=$(sbatch --parsable 01_build_spe.sh)
job_id_1_2=$(sbatch --dependency=afterok:${job_id_1_1} --parsable  02_scran_exploratory_QC.sh)
job_id_1_3=$(sbatch --dependency=afterok:${job_id_1_2} --parsable  03_SpotSweeper.sh)
job_id_1_4=$(sbatch --dependency=afterok:${job_id_1_3} --parsable 04_QC_spe.sh)



echo "**** Job ends ****"
date

## This script was made using sgejobs version 1.2.4
## available from http://research.libd.org/sgejobs/
