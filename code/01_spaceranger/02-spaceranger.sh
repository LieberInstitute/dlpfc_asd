#!/bin/bash
#SBATCH --mem=80G
#SBATCH -n 8
#SBATCH --job-name=asd-dlpfc-spaceranger
#SBATCH -o logs/asd-dlpfc-spaceranger-250711_%a.o.txt
#SBATCH --array=1-2

# -9

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOBID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Hostname: ${SLURM_NODENAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## load SpaceRanger
module load spaceranger/3.0.0

## List current modules for reproducibility
module list

## Locate file
SAMPLE=$(awk 'BEGIN {FS="\t"} {print $1}' 08_sample-list-25-07.txt | awk "NR==${SLURM_ARRAY_TASK_ID}")
IMGCYT=$(awk 'BEGIN {FS="\t"} {print $2}' 08_sample-list-25-07.txt | awk "NR==${SLURM_ARRAY_TASK_ID}")
# SAMPLE=$(awk "NR==${SLURM_ARRAY_TASK_ID}" 03_24-09_samples-list.txt)
echo "Processing sample ${SAMPLE}"
date

## Get slide and area
SLIDE=$(echo ${SAMPLE} | cut -d "_" -f 1)
CAPTUREAREA=$(echo ${SAMPLE} | cut -d "_" -f 2)
SAM=$(paste <(echo ${SLIDE}) <(echo "-") <(echo ${CAPTUREAREA}) -d '')
echo "Slide: ${SLIDE}, capture area: ${CAPTUREAREA}"

## Find FASTQ file path
FASTQPATH=$(ls -d /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/FASTQ/${SAMPLE}/)

## Hank from 10x Genomics recommended setting this environment
export NUMBA_NUM_THREADS=1

spaceranger count \
    --id=${SAMPLE} \
    --transcriptome=/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2020-A \
    --fastqs=${FASTQPATH} \
    --probe-set=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/sample_info/Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv \
    --slide=${SLIDE} \
    --area=${CAPTUREAREA} \
    --cytaimage=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images/${IMGCYT}.tif \
    --image=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images/${SAMPLE}.tif \
    --loupe-alignment=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/images/loupe/${SAM}.json \
    --create-bam=false \
    --localcores=8 \
    --localmem=64 


## Move output
echo "Moving results to new location"
date
mkdir -p /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/01_spaceranger/
mv ${SAMPLE} /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/01_spaceranger/

echo "**** Job ends ****"
date
