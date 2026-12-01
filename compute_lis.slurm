#!/bin/bash
#SBATCH --job-name=compute_lis
#SBATCH --output=/path/to/error/dir/%A_%a.out
#SBATCH --error=/path/to/error/dir/%A_%a.err
#SBATCH --mail-user="[EMAIL ADDRESS]"
#SBATCH --mail-type="ALL"
#SBATCH --nodes=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=[PARTITION ON HPC CLUSTER]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1


module load ALICE
module load Miniconda3/23.9.0-0

set -f

source activate combined_scores

echo "#### Computing LIS scores"
echo "This is $SLURM_JOB_USER, my job has the ID $SLURM_JOB_ID, and my array number is $SLURM_ARRAY_TASK_ID"

# Assign a protein to each array job from the list file
SAMPLE_LIST=($(<$1))
SAMPLE=${SAMPLE_LIST[${SLURM_ARRAY_TASK_ID} - 1]}
SAMPLE=$(echo $SAMPLE | tr -d '\r')

echo "Using accession: $SAMPLE"

#cd $SCRATCH

# Perform predictions
/data1/stkok/.conda/envs/pipeline/bin/python $2/LIS/LIS_AF3.py --working_directory $6/$SAMPLE --lis_pae_cutoff $3 --lis_distance_cutoff $4 --seed $5 --accession $SAMPLE

echo "#### Finished LIS scoring"
