## About Combined Scoring

Many different methods exist which score or classify protein-protein interaction interfaces. Here, we combined Local Interaction Score (LIS) (https://doi.org/10.1101/2025.10.10.681672), PPIscreenML (https://doi.org/10.1101/2024.03.16.585347), VoroIF (https://doi.org/10.1002/prot.26554), as well as several AlphFold3-derived measures (ipLDDT and iPAE).

These methods were combined into a single classifier using XGBoost, classifying correctness of models. It was trained on the benchmark set from (Genz et al., 2025) (https://doi.org/10.1002/pro.70327), containing heterodimeric protein structures from the Protein Database (PDB).

## Install instructions
Make sure to use a Linux environment, or WSL (Windows Subsystem for Linux).

VoroIF installation according to their install instructions: https://github.com/kliment-olechnovic/voroif-gnn-v2-app

Create a conda environment using environment.yml:
'conda env create -f environment.yml'

Activate the environment:
'conda activate combined_scores'

Install pyrosetta into this environment according to the instructions at https://www.pyrosetta.org/downloads:
'conda install -y -c https://conda.rosettacommons.org -c conda-forge pyrosetta'

## Requirements
The code needs to run in a Linux environment.

biopandas (0.5.1)
biopython (1.86)
matplotlib (3.10.8)
pyrosetta (see https://www.pyrosetta.org/downloads)
xgboost (<=3.0.5, newer versions are not compatible with PPIscreenML)

## Use instructions

### Calculating VoroIF scores
Run the VoroIF command-line tool as follows:

'''bash
wd="/path/to/af3/predictions"
voroif_output_folder="/path/to/output/folder"
seed="1"

for dir in "$wd"/*/; do for model in {0..4}; do fold_name="${dir%/}"; fold_name="${fold_name##*/}"; find "$wd/$fold_name/$fold_name/seed-${seed}_sample-$model/" -type f -name '*.cif' | /path/to/voroif/voroif-gnn-v2-app/voronota-js-voroif-gnn-v2 --conda-env voroif-gnn-v2-env > "$voroif_output_folder/${fold_name}_model_${model}.txt"; done; done
'''

This puts all VoroIF score files in a single directory. That means the --voroif_dir argument is necessary when running combined_scores.py.

### Run combined scoring
The combined scoring scripts run for all predicted structures for a single protein-protein interaction. SLURM array jobs are advised for calculation of scores for many PPIs.

Activate the conda environment created during installing:
'conda activate combined_scores_test_2'

The combined scoring command-line options are shown when running combined_scores.py with the --help or -h flags, which give the following output:

'''
usage: combined_scores.py [-h] --working_directory WORKING_DIRECTORY [--voroif_dir VOROIF_DIR] [--seed SEED] [--precomputed_scores] [--lis_plot LIS_PLOT] [--lis_pae_threshold LIS_PAE_THRESHOLD]
                          [--lis_distance_threshold LIS_DISTANCE_THRESHOLD]

  -h, --help            show this help message and exit
  --working_directory, -wd WORKING_DIRECTORY
                        path to directory containing AlphaFold3 output files
  --voroif_dir, -vd VOROIF_DIR
                        [OPTIONAL] path to directory containing all VoroIF output files
  --seed, -s SEED       [OPTIONAL] model seed used by AlphaFold3. Default: 1
  --precomputed_scores, -sc
                        [OPTIONAL] whether lis and ppiscreenml scores are already computed and only combining is necessary
  --lis_plot, -lp LIS_PLOT
                        [OPTIONAL] save figure for average values across five models: PAE, LIA, LIS, cLIA, cLIS and ipTM
  --lis_pae_threshold, -lpae LIS_PAE_THRESHOLD
                        [OPTIONAL] PAE threshold (Å) for calculating LIS. Default: 12Å
  --lis_distance_threshold, -ldist LIS_DISTANCE_THRESHOLD
                        [OPTIONAL] distance threshold (Å) for calculating interface for LIS. Default: 8Å
'''

When all VoroIF score files are in a single directory, run combined scoring as follows:
'python combined_scores.py --working_directory /path/to/af3_outputs --voroif_dir /path/to/voroif/dir'

Several output files are stored per protein:

#### all_models_lis_analysis.csv
Contains all LIS metrics, ipLDDT and iPAE for all models

#### ppiscreenml_classification_results.csv
Contains all PPIscreenML scores for all models

#### voroif_scores.csv
Contains all VoroIF scores for all models

#### all_scores.csv
Contains all computed scores for all models

#### avg_scores.csv
Contains all computed scores, averaged over all models

#### scores_top_model.csv
Contains all scores for the model with the highest cLIS

#### all_models_contact_residues.csv
Contains all interface residues, and all confident interface residues according to PAE values, for all models


### Combine results across proteins
To combine results from multiple predicted PPIs, the merge_protein_dfs.py script can be used.

Running it with the --help or -h flag will give the following output:

'''
usage: merge_protein_dfs.py [-h] --working_directory WORKING_DIRECTORY [--ignore_all_scores] [--ignore_avg_scores] [--ignore_top_scores] [--max_depth MAX_DEPTH]

options:
  -h, --help            show this help message and exit
  --working_directory, -wd WORKING_DIRECTORY
                        path to directory containing all protein folders
  --ignore_all_scores, -nall
                        flag to not combine all 5 models per protein
  --ignore_avg_scores, -navg
                        flag to not combine average scores of all proteins
  --ignore_top_scores, -ntop
                        flag to not combine scores from top models of all proteins
  --max_depth, -d MAX_DEPTH
                        max relative depth from working directory for finding scores files. Default: 2
'''
This script outputs three CSV files:

#### combined_all_scores.csv
Contains all computed scores for all models for all proteins

#### combined_avg_scores.csv
Contains all computed scores, averaged over all models per protein, for all proteins

#### combined_top_scores.csv
Contains all computed scores for the model with the highest cLIS per protein, for all proteins