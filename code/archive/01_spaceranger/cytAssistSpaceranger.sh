#!/bin/bash
#SBATCH --mem=80G
#SBATCH -n 8
#SBATCH --job-name=dlpfc-spaceranger
#SBATCH -o logs/cytASpaceranger-240429_%a.o.txt
#SBATCH --array=1-2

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
SAMPLE=$(awk "NR==${SLURM_ARRAY_TASK_ID}" samples_list.txt)
echo "Processing sample ${SAMPLE}"
date

## Get slide and area
SLIDE=$(echo ${SAMPLE} | cut -d "_" -f 1)
CAPTUREAREA=$(echo ${SAMPLE} | cut -d "_" -f 2)
SAM=$(paste <(echo ${SLIDE}) <(echo "-") <(echo ${CAPTUREAREA}) -d '')
echo "Slide: ${SLIDE}, capture area: ${CAPTUREAREA}"

## Find FASTQ file path
FASTQPATH=$(ls -d /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/FASTQ/${SAMPLE}/)
#    --fastqs=${FASTQPATH} \
#    --libraries=libraries.csv \

## Hank from 10x Genomics recommended setting this environment
export NUMBA_NUM_THREADS=1

## Run SpaceRanger
spaceranger count \
    --id=${SAMPLE} \
    --transcriptome=/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2020-A \
    --probe-set=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/sample_info/Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv \
    --image=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images/${SAMPLE}_20x_highres_04032024.tif \
    --slide=${SLIDE} \
    --area=${CAPTUREAREA} \
    --cytaimage=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images/CAVG10676_2024-04-04_12-04-40_20240404_ASD1_${SAMPLE}.tif \
    --fastqs=${FASTQPATH} \
    --loupe-alignment=/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/images/cytassist_alignment_${SAMPLE}.json \
    --create-bam=false \
    --jobmode=local \
    --localcores=8 \
    --localmem=64 


## Move output
echo "Moving results to new location"
date
mkdir -p /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/02_spaceranger/cytAssist/${SAMPLE}/
mv ${SAMPLE} /dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/02_spaceranger/

echo "**** Job ends ****"
date

## This script was made using sgejobs version 0.99.1
## available from http://research.libd.org/sgejobs/
