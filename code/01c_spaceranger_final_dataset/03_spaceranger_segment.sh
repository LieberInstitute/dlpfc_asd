#!/bin/bash
#SBATCH --mem=80G
#SBATCH -c 8
#SBATCH -p katun
#SBATCH --job-name=03_spaceranger_segment
#SBATCH -o logs/03_spaceranger_segment_%a.txt
#SBATCH -e logs/03_spaceranger_segment_%a.txt
#SBATCH --array=1-16

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOBID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Hostname: ${SLURM_NODENAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## load SpaceRanger
module load spaceranger/4.0.1

## List current modules for reproducibility
module list

repo_dir=$(git rev-parse --show-toplevel)

#################################
# extract sample for this task
#################################
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" sample-map.tsv)
LINE=${LINE//$'\r'/}
SAMPLE=$(echo "$LINE" | awk '{print $1}')
IMGCYT=$(echo "$LINE" | awk '{print $1}') ##use the high res images

if [[ -z "$SAMPLE" || -z "$IMGCYT" ]]; then
  echo "ERROR: Empty mapping at task $SLURM_ARRAY_TASK_ID"
  exit 1
fi


IMG_PATH="$repo_dir/raw-data/images/${IMGCYT}"

if [[ -f "${IMG_PATH}.tif" ]]; then
  IMG_PATH="${IMG_PATH}.tif"
elif [[ -f "${IMG_PATH}.tiff" ]]; then
  IMG_PATH="${IMG_PATH}.tiff"
else
  echo "ERROR: Image not found for $IMGCYT"
  exit 1
fi

########################################################
# output directory
########################################################
OUT_DIR="${repo_dir}/processed-data/01c_spaceranger_final_dataset/segmentation/${SAMPLE}"
mkdir -p "${OUT_DIR}"

echo "Processing sample: ${SAMPLE}"
echo "Image: ${IMG_PATH}"
echo "Output: ${OUT_DIR}"

echo "Processing sample ${SAMPLE}"

######################################
#  run Space Ranger segmentation
#####################################

spaceranger segment \
    --id=${SAMPLE} \
    --tissue-image=${IMG_PATH} \
    --output-dir=${OUT_DIR} \
    --localcores=8 \
    --localmem=80 \
    --disable-ui

##############
# post-check
##############

if [[ ! -f "${OUT_DIR}/outs/nucleus_segmentations.geojson" ]]; then
  echo "WARNING: No nuclei segmentation output for ${SAMPLE}"
fi


echo "**** Job ends ****"
date
