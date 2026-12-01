## About Combined Scoring

Many different methods exist which score or classify protein-protein interaction interfaces. Here, we combined Local Interaction Score (LIS) (https://doi.org/10.1101/2025.10.10.681672) and PPIscreenML (https://doi.org/10.1101/2024.03.16.585347) to rank potential protein-protein interactions.

## Install instructions
Make sure to use a Linux environment, or WSL (Windows Subsystem for Linux).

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

### Run AF3 predictions

The pipeline script runs for all target sequences in the required FASTA file. It creates SLURM array jobs for parallel computation of MSAs, 3D structures and interaction scores. These three computations are performed separately to ensure optimal usage of GPU resources.

Activate the conda environment created during installing:
'conda activate combined_scores'

The combined scoring command-line options are shown when running pipeline_concatenated_v4.py with the --help or -h flags, which give the following output:

'''
usage: script.py [-h] --working_directory WORKING_DIRECTORY --mode
                 {msa,inference,compute_scores,combine_scores}
                 [--script_dir SCRIPT_DIR]
                 [--msa_directory MSA_DIRECTORY]
                 [--fasta_file FASTA_FILE] [--no_new_jsons]
                 [--target TARGET] [--too_large_file TOO_LARGE_FILE]
                 [--njobs NJOBS] [--seed SEED]
                 [--lis_pae_cutoff LIS_PAE_CUTOFF]
                 [--lis_distance_cutoff LIS_DISTANCE_CUTOFF]
                 [--save_lis_plots]

options:
  -h, --help            show this help message and exit
  --working_directory WORKING_DIRECTORY
                        Path to directory containing all results folders
  --mode {msa,inference,compute_scores,combine_scores}
                        What part of the pipeline needs to run?
                        msa: Multiple Sequence Alignments
                        inference: predicting 3D structures
                        compute_scores: compute interaction scores
                        combine_scores: combine interaction scores into a
                        single score overview
  --script_dir SCRIPT_DIR
                        Path to directory containing scripts
  --msa_directory MSA_DIRECTORY
                        path to directory for saving MSA files
  --fasta_file FASTA_FILE
                        Name of the FASTA file containing all sequences.
                        Required for MSA and inference. FASTA file should be
                        saved in the working directory
  --no_new_jsons         Use this flag if JSON input files are already created
  --target TARGET       Name of the target protein. Should be included in the
                        FASTA file
  --too_large_file TOO_LARGE_FILE
                        Optional input file containing protein names of
                        proteins that are too large or should be skipped
  --njobs NJOBS         Maximum number of SLURM jobs that run in parallel
  --seed SEED           Seed to use for AF3
  --lis_pae_cutoff LIS_PAE_CUTOFF
                        PAE cutoff to use for LIS
  --lis_distance_cutoff LIS_DISTANCE_CUTOFF
                        Distance cutoff to use for LIS. Determines which
                        residues are part of interface
  --save_lis_plots       Flag to save LIS plots
'''

Providing the working directory and mode is always required.

### Example

Suppose you want to look at potential interactions between TGM1 and TGMs 2 and 3. You have an input file (TGMs.fasta) containing 3 sequences in FASTA format: TGM1, TGM2 and TGM3. First you need to compute MSAs:

python pipeline_concatenated_v4.py --working_directory /path/to/wd/ --mode msa --msa_directory /path/to/msa/output/directory --fasta_file TGMs.fasta --target TGM1

This line creates JSON input files, uses these to compute necesssary MSAs for TGMs 1-3 and deposits the MSAs in the msa_directory. Next, you compute 3D (hetero)dimeric structures with AlphaFold3 using these MSAs:

python pipeline_concatenated_v4.py --working_directory /path/to/wd --mode inference --msa_directory /path/to/msa/output/directory --fasta_file TGMs.fasta --target TGM1

This line create JSON input files for inference, uses these to predict (hetero)dimeric structures. It outputs CIF structure files, as well as JSON score files containing among others PAE and ipTM. These outputs will be used for computing LIS and PPIscreenML:

python pipeline_concatenated_v4.py --working_directory /path/to/wd --mode compute_scores 

This line computes LIS and PPIscreenML for all 5 structural models for each protein. The final step is to combine scores for all models and proteins into a single score overview:

python pipeline_concatenated_v4.py --working_directory /path/to/wd --mode combine_scores

The output after the "combine_scores" part of the pipeline is a CSV file with LIS and PPIscreenML for all predicted protein-target interactions.
