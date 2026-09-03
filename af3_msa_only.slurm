#!/bin/bash
#SBATCH --job-name=AlphaFold3_array_msa
#SBATCH --output=/data1/stkok/logs/%A_%a.out
#SBATCH --error=/data1/stkok/logs/%A_%a.err
#SBATCH --mail-user="s.t.kok@lumc.nl"
#SBATCH --mail-type="ALL"
#SBATCH --nodes=1
#SBATCH --mem=60G
#SBATCH --time=20:00:00
#SBATCH --partition=cpu-zen4,cpu-skylake
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

module load ALICE
module load alphafold/cc8_3-20250304

set -f

echo "#### Computing MSAs"
echo "This is $SLURM_JOB_USER, my job has the ID $SLURM_JOB_ID, and my array number is $SLURM_ARRAY_TASK_ID"

# Assign a protein to each array job from the list file
SAMPLE_LIST=($(<$1))
SAMPLE=${SAMPLE_LIST[${SLURM_ARRAY_TASK_ID} - 1]}
SAMPLE=$(echo $SAMPLE | tr -d '\r')

echo "Using accession: $SAMPLE"

# Predict structure

cd $SCRATCH

# Perform predictions
alphafold \
--output_dir=$2/${SAMPLE} \
--json_path=$3/${SAMPLE}.json \
--model_dir=/data1/databases/AlphaFold3_resources/weights/ \
--db_dir=/data1/databases/AlphaFold3_resources/databases/ \
--pdb_database_path=/data1/databases/AlphaFold3_resources/databases/mmcif_files/ \
--run_inference=false
echo "#### Finished MSA computation"
