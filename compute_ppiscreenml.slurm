#!/bin/bash
#SBATCH --job-name=compute_lis
#SBATCH --output=/path/to/output/dir/%A_%a.out
#SBATCH --error=/path/to/error/dir/%A_%a.err
#SBATCH --mail-user="[EMAIL ADDRESS]"
#SBATCH --mail-type="ALL"
#SBATCH --nodes=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=[PARTITION ON HPC CLUSTER]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1 

set -f

echo "#### Computing PPIscreenML scores"
echo "This is $SLURM_JOB_USER, my job has the ID $SLURM_JOB_ID, and my array number is $SLURM_ARRAY_TASK_ID"

# Assign a protein to each array job from the list file
SAMPLE_LIST=($(<$1))
SAMPLE=${SAMPLE_LIST[${SLURM_ARRAY_TASK_ID} - 1]}
SAMPLE=$(echo $SAMPLE | tr -d '\r')

echo "Using accession: $SAMPLE"

source activate combined_scores

cd $SCRATCH

# Perform predictions
python $2/cif_to_pdb.py --working_directory $4/$SAMPLE/$SAMPLE --seed $3
python $2/PPIscreenML/get_classification_AF3_single.py --working_directory $4/$SAMPLE/$SAMPLE --protein1_chains_input "A" --protein2_chains_input "B" --csv_name "interaction" --script_dir $2
echo "#### Finished PPIscreenML scoring"
