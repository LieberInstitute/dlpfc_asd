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

cd $repo_dir/code/04_spe_correct_cluster
job_id_1_1=$(sbatch --parsable 01_preprocess_spe.sh)
job_id_1_2=$(sbatch --dependency=afterok:${job_id_1_1} --parsable 05_BayesSpace_PCA.sh)
job_id_1_3=$(sbatch --dependency=afterok:${job_id_1_2} --parsable 06_add_cluster_data.sh)
job_id_1_4=$(sbatch --dependency=afterok:${job_id_1_3} --parsable 07_model_pseudobulk.sh)
job_id_1_5=$(sbatch --dependency=afterok:${job_id_1_4} --parsable 08_spatial_registration_DLPFC.sh)
job_id_1_6=$(sbatch --dependency=afterok:${job_id_1_5} --parsable 08_spatial_registration_DLPFC_16.sh)
job_id_1_7=$(sbatch --dependency=afterok:${job_id_1_6} --parsable 10_fasthplus.sh)
job_id_1_8=$(sbatch --dependency=afterok:${job_id_1_7} --parsable 10b_segmented_inflection_point.sh)
job_id_1_9=$(sbatch --dependency=afterok:${job_id_1_8} --parsable 05.5b_qTune.sh)


echo "**** Job ends ****"
date

## This script was made using sgejobs version 1.2.4
## available from http://research.libd.org/sgejobs/
