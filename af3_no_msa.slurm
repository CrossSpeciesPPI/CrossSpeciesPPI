#!/bin/bash
#SBATCH --job-name=AlphaFold3_inference
#SBATCH --output=/path/to/output/dir/%A_%a.out
#SBATCH --error=/path/to/error/dir/%A_%a.err
#SBATCH --mail-user="[EMAIL ADDRESS]"
#SBATCH --mail-type="ALL"
#SBATCH --nodes=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=[GPU PARTITION ON HPC CLUSTER]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:1
#SBATCH --constraint=[TYPE OF GPU NODE, E.G. A100.80G|A100.4g.40gb|A100.3g.40gb]

module load alphafold

set -f

echo "#### Predicting 3D structures"
echo "This is $SLURM_JOB_USER, my job has the ID $SLURM_JOB_ID, and my array number is $SLURM_ARRAY_TASK_ID"

# Assign a protein to each array job from the list file
SAMPLE_LIST=($(<$1))
SAMPLE=${SAMPLE_LIST[${SLURM_ARRAY_TASK_ID} - 1]}
SAMPLE=$(echo $SAMPLE | tr -d '\r')

echo "Using accession: $SAMPLE"

# Predict structure

#cd $SCRATCH

# Perform predictions
alphafold \
--output_dir=$2/${SAMPLE} \
--json_path=$3/${SAMPLE}.json \
--model_dir=/path/to/AF3/weights/ \
--db_dir=/path/to/AF3/databases/ \
--pdb_database_path=/path/to/AF3/databases/mmcif_files/
echo "#### Finished structure prediction"
