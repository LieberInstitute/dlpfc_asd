#!/bin/bash
#$ -cwd
#$ -l mem_free=2G,h_vmem=2G,h_fsize=100G
#$ -N DLPFC_ASD_run_all_post_spaceranger
#$ -o logs/run_all_post_spaceranger.txt
#$ -e logs/run_all_post_spaceranger.txt
#$ -m e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${JOB_ID}"
echo "Job name: ${JOB_NAME}"
echo "Hostname: ${HOSTNAME}"
echo "Task id: ${SGE_TASK_ID}"

## List current modules for reproducibility
module list

MAINDIR="/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd"
CODEDIR="${MAINDIR}/code"
PROCESSEDIR="${MAINDIR}/processed-data"

## Delete the logs and re-submit the build SPE script
cd ${CODEDIR}/02_build_spe
rm logs/01_build_spe.txt
rm ${PROCESSEDIR}/02_build_spe/spe*.rds
rm logs/02_scran_exploratory_QC.txt
qsub 01_build_spe.sh
qsub 02_scran_exploratory_QC.sh

## Run the spot QC code
qsub 03_SpotSweeper.sh
qsub 04_QC_spe.sh

## Run the post QC code
cd ${CODEDIR}/04_spe_correct_cluster
rm ${PROCESSEDIR}/04_spe_correct_cluster/spe*.Rdata
qsub 01_preprocess_spe.sh

## Run GLM_Harmony and BayesSpace
qsub 03_GLM_Harmony.sh
qsub 05_BayesSpace_PCA.sh
qsub 07_model_pseudobulk.sh

## Perform spatial registration
qsub 08_spatial_registration.sh


echo "**** Job ends ****"
date

## This script was made using sgejobs version 0.99.1
## available from http://research.libd.org/sgejobs/