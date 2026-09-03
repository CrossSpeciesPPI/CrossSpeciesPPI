import json
import subprocess
import argparse
import sys
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO

def get_args():

    parser = argparse.ArgumentParser()

    parser.add_argument("--working_directory", required=True, help="Path to directory containing all results folders")
    parser.add_argument("--mode", choices=["msa","inference", "compute_scores", "combine_scores"], required=True, help="What part of the pipeline needs to run? \nmsa: Multiple Sequence Alignments\ninference: predicting 3D structures\ncompute_scores: compute interaction scores\ncombine_scores: combine interaction scores into a single score overview")
    parser.add_argument("--script_dir", default="/data1/stkok/latest_working_version/new_version", help="Path to directory containing scripts")
    parser.add_argument("--msa_directory", required=False, help="path to directory for saving MSA files")
    parser.add_argument("--fasta_file", type=str, help="Name of the FASTA file containing all sequences. Required for MSA and inference. FASTA file should be saved in the working directory")
    parser.add_argument("--no_new_jsons", action="store_true", help="Use this flag if JSON input files are already created")
    parser.add_argument("--target", type=str, help="Name of the target protein. Should be included in the FASTA file")
    parser.add_argument("--too_large_file", required=False, help="Optional input file containing protein names of proteins that are too large or should be skipped")
    parser.add_argument("--njobs", type=int, default=3, help="Maximum number of SLURM jobs that run in parallel")
    parser.add_argument("--seed", type=str, default="1", help="Seed to use for AF3")
    parser.add_argument("--lis_pae_cutoff", type=str, default="12", help="PAE cutoff to use for LIS")
    parser.add_argument("--lis_distance_cutoff", type=str, default="8", help="Distance cutoff to use for LIS. Determines which residues are part of interface")
    parser.add_argument("--save_lis_plots", action="store_true", help="Flag to save LIS plots")

    args = parser.parse_args()

    if args.mode == "inference" and not args.msa_directory:
        parser.error("--msa_directory is required when --mode inference")
    
    if args.mode == "inference" and not args.target:
        parser.error("--target is required when --mode inference")
    
    if args.mode == "inference" or args.mode == "msa":
        if not args.no_new_jsons and not args.fasta_file:
            parser.error("--fasta_file is required unless --no_new_jsons is used")
    
    return args

def chunks(lst, n):
    """Yield successive n-sized chunks from list."""
    for i in range(0, len(lst), n):
        yield lst[i:i + n]

def run_predictions(num_predictions, list_path, predictions_path, args):
    """Submits an array job to slurm."""

    if num_predictions == 0:
        print(f"Skipping empty batch: {list_path}")
        return

    if args.mode == "inference":
        script = f"{args.script_dir}/af3_no_msa.slurm"
    elif args.mode == "msa":
        script = f"{args.script_dir}/af3_msa_only.slurm"
    elif args.mode == "compute_scores":
        script = f"{args.script_dir}/compute_lis.slurm"
        script2 = f"{args.script_dir}/compute_ppiscreenml.slurm"

    if args.mode == "compute_scores":
        subprocess.run(
            [
                "sbatch",
                f"--array=1-{num_predictions}%{args.njobs}",
                script,
                str(list_path),
                args.script_dir,
                args.lis_pae_cutoff,
                args.lis_distance_cutoff,
                args.seed,
                f"{args.working_directory}/predictions_inference",               
            ]
        )

        subprocess.run(
            [
                "sbatch",
                f"--array=1-{num_predictions}%{args.njobs}",
                script2,
                str(list_path),
                args.script_dir,
                args.seed,
                f"{args.working_directory}/predictions_inference",               
            ]
        )

    else:
        subprocess.run(
            [
                "sbatch",
                f"--array=1-{num_predictions}%{args.njobs}",
                script,
                str(list_path),
                str(predictions_path),
                args.working_directory,
            ],
            check=True,
        )

def get_predicted(args, directories):
    """Retrieves accessions for which relevant predictions/computations have already been performed"""
    predicted = []
    for directory in directories:
        subdirs = [d for d in directory.iterdir() if d.is_dir()]
        if not subdirs:
            continue
        for path in subdirs:
            if args.mode == "inference":
                model_path = path / f"seed-{args.seed}_sample-0" / "model.cif"
            elif args.mode == "msa":
                model_path = path / f"{path.name}_data.json"
            elif args.mode == "compute_scores":
                model_path = path / "all_models_lis_analysis.csv"

            if model_path.is_file():
                predicted.append(path.name)
                break
    return predicted

def get_predicted_ppiscreenml(directories):
    """Retrieves accessions for which PPIscreenML predictions have already been performed"""
    predicted = []
    for directory in directories:
        subdirs = [d for d in directory.iterdir() if d.is_dir()]
        if not subdirs:
            continue
        for path in subdirs:
            model_path = path / "interaction_classification_results.csv"

            if model_path.is_file():
                predicted.append(path.name)
                break
    return predicted

def combine_ppiscreenml_scores(args, directories):
    """Combines PPIscreenML scores for all targets into a single CSV file"""
    results = []
    empty_dirs = []
    missing_files = []
    empty_files = []

    for directory in directories:
        subdirs = [d for d in directory.iterdir() if d.is_dir()]
        if not subdirs:
            empty_dirs.add(directory)
            continue
        for model_dir in subdirs:
            interaction_file = model_dir / "interaction_classification_results_topmodel.csv"
            if not interaction_file.is_file():
                missing_files.append(interaction_file)
                continue
            try:
                df = pd.read_csv(interaction_file)
            except pd.errors.EmptyDataError:
                empty_files.append(interaction_file)
                continue

            if df.empty or df.shape[1] < 3:
                empty_files.append(interaction_file)
                continue

            results.append(
                {
                    "model_name": model_dir.name,
                    "PPIscreenML_score": df.iloc[0,1],
                    "prediction": df.iloc[0,2],
                }
            )
    results_df = pd.DataFrame(
        results,
        columns = [
            "model_name",
            "PPIscreenML_score",
            "prediction",
        ],
    )

    output_file = f"{args.working_directory}/full_ppiscreenml_analysis.csv"
    results_df.to_csv(output_file, index=False)

    print(f"Empty directories: {len(empty_dirs)}")
    print(f"Missing result files: {len(missing_files)}")
    print(f"Empty or invalid result files: {len(empty_files)}")

    return results_df

def get_top_model(rows, score_column):
    """Returns the model number belonging to the highest score."""
    top_index = rows[score_column].idxmax()
    model_number = rows.loc[top_index, "model_number"]

    return f"model {model_number}"

def process_lis_file(lis_file):
    """Extract maximum, average and top-model scores for one LIS CSV file"""

    score_columns = [
        "LIS",
        "LIA",
        "LIR",
        "cLIS",
        "cLIA",
        "cLIR",
        "iLIS",
        "iptm",
        "iPAE",
        "ipLDDT",
        "contact_ipLDDT",
        "pTM",
        "fraction_disordered",
    ]

    df = pd.read_csv(lis_file)

    df["iLIS"] = np.sqrt(df["LIS"] * df["cLIS"])
    interface_rows = df.loc[
        (df["protein_1"] == 1)
        & (df["protein_2"] == 2)
    ].copy()

    if interface_rows.empty:
        return None
    
    average_rows = interface_rows.loc[
        interface_rows["model_number"].astype(str).str.lower() == "average"
    ]

    model_rows = interface_rows.loc[
        interface_rows["model_number"].astype(str).str.lower() != "average"
    ]

    if model_rows.empty or average_rows.empty:
        return None
    
    model_rows = model_rows.head(5)
    average_row = average_rows.iloc[0]

    result = {
        "model_name": lis_file.parent.name,
        "top_model_lis": get_top_model(model_rows, "LIS"),
        "top_model_clis": get_top_model(model_rows, "cLIS"),
        "top_model_ilis": get_top_model(model_rows, "iLIS")
    }

    for column in score_columns:
        result[f"top_{column}"] = model_rows[column].max()
        result[f"avg_{column}"] = average_row[column]
    
    return result


def combine_lis_scores(args, directories):
    """Combines LIS scores for all target proteins into a single CSV file"""

    results = []
    empty_directories = []
    invalid_files = []

    for directory in directories:
        subdirs = [path for path in directory.iterdir() if path.is_dir()]
        if not subdirs:
            empty_directories.append(directory.name)
            continue

        for model_dir in subdirs:
            lis_file = model_dir / "all_models_lis_analysis.csv"

            if not lis_file.is_file():
                continue

            try:
                result = process_lis_file(lis_file)
            except (
                pd.errors.EmptyDataError,
                KeyError,
                ValueError,
                TypeError,
            ) as error:
                print(f"Skipping {lis_file}: {error}")
                invalid_files.append(str(lis_file))
                continue

            if result is not None:
                results.append(result)
            else:
                invalid_files.append(str(lis_file))

    results_df = pd.DataFrame(results)

    results_file = f"{args.working_directory}/full_top_LIS_analysis.csv"

    results_df.to_csv(results_file, index=False)

    print(results_df)
    print(f"\nProcessed result files: {len(results)}")
    print(f"Empty directories: {len(empty_directories)}")
    print(f"Invalid or incomplete files: {len(invalid_files)}")
    print(f"Results written to: {results_file}")

    return results_df


def get_too_large(args):
    """Obtains accessions from a separate file for proteins previously determined to be too large or to exclude from predictions"""

    if not args.too_large_file:
        return set()
        
    with open(args.too_large_file) as f:
        return {line.strip() for line in f if line.strip()}

def get_a3m_files(args):
    """Obtains accessions for all previously computed MSAs"""
    msa_dir = Path(args.msa_directory)

    return {f.stem for f in msa_dir.iterdir() if f.is_file()}

def extract_a3ms(directories, a3m_files, args):
    """Extracts new MSAs to a3m files"""
    
    new_a3ms = []
    for directory in directories:
        subdirs = [d for d in directory.iterdir() if d.is_dir()]
        if not subdirs:
            continue

        path = subdirs[0]
        model_name = path.name

        if model_name in a3m_files:
            continue

        data_path = path / f"{model_name}_data.json"
        if not data_path.is_file():
            continue

        with data_path.open() as json_file:
            af_data = json.load(json_file)

        msa = af_data["sequences"][0]["protein"]["unpairedMsa"]

        a3m_file = Path(args.msa_directory) / f"{model_name}.a3m"
        a3m_file.write_text(msa)
        new_a3ms.append(model_name)

    return new_a3ms

def replace_chars(element):
    """Replaces characters in the accession to underscores, in order to ensure correct processing"""
    element = element.lower()
    element = element.replace(' ', '_')
    element = element.replace('/', '_')
    element = element.replace(',', '_')
    element = element.replace("'", '_')
    element = element.replace('-', '_')
    element = element.replace('(', '_')
    element = element.replace(')', '_')
    element = element.replace('+', '_')
    element = element.replace('*', '_')
    element = element.replace(':', "_")

    return element

def create_input_files(args):
    """Creates JSON input files for the respective AF3 parts (MSA/inference)"""
    
    working_dir = Path(args.working_directory)
    fasta_path = working_dir / args.fasta_file
    msa_dir = Path(args.msa_directory) if args.msa_directory else None

    if args.mode == "msa":
        for record in SeqIO.parse(fasta_path, "fasta"):
            fixed_name = replace_chars(record.id)

            json_template = {
                "name": fixed_name, 
                "sequences": [
                    {
                        "protein": {
                            "id": ["A"], 
                            "sequence": str(record.seq)
                        }
                    }
                ],
                "modelSeeds": [args.seed], 
                "dialect": "alphafold3", 
                "version": 2
            } 

            with(working_dir / f"{fixed_name}.json").open("w") as json_out:
                json.dump(json_template, json_out)

    elif args.mode == "inference":
        target = args.target
        target_seq = None

        for record in SeqIO.parse(fasta_path, "fasta"):
            if record.id == target:
                target_seq = str(record.seq)
                break

        if target_seq is None:
            raise ValueError(f"Target {args.target} not found in {args.fasta_file}")

        for record in SeqIO.parse(fasta_path, "fasta"):
            fixed_name = replace_chars(record.id)
            
            json_template = {
                "name": fixed_name, 
                "sequences": [
                    {
                        "protein": {
                            "id": ["A"], 
                            "sequence": target_seq,
                            "unpairedMsaPath": str(msa_dir / f"{replace_chars(target)}.a3m"),
                            "pairedMsa": ""
                        }
                    },
                    {
                        "protein": {
                            "id": ["B"],
                            "sequence": str(record.seq),
                            "unpairedMsaPath": str(msa_dir / f"{fixed_name}.a3m"),
                            "pairedMsa": ""
                        }
                    }
                ],
                "modelSeeds": [args.seed], 
                "dialect": "alphafold3", 
                "version": 2,
            }       
            with(working_dir / f"{fixed_name}.json").open("w") as json_out:
                json.dump(json_template, json_out)

if __name__ == "__main__":

    args = get_args()
    working_dir = Path(args.working_directory)

    # Define complexes as either runnable jobs or too-long jobs
    bait = {}
    bait["jobs"], bait["too_long_jobs"], bait["ppiscreenml_jobs"] = [], [], []

    bait["list_path"] = working_dir / "prediction_lists"
    predictions_dir = "predictions_msa" if args.mode == "msa" else "predictions_inference"
    bait["predictions_path"] = working_dir / predictions_dir
    bait["list_path"].mkdir(exist_ok=True)
    bait["predictions_path"].mkdir(exist_ok=True)

    # Find all input files
    files = list(working_dir.glob("*.json"))
    if not files:
        raise FileNotFoundError(f"No JSON files found in {args.working_directory}")

    directories = [d for d in (working_dir / predictions_dir).iterdir() if d.is_dir()]

    # Aggregating all LIS and PPIscreenML scores into a single scores file. Program quits afterwards.
    if args.mode == "combine_scores":
        ppiscreenml_scores_df = combine_ppiscreenml_scores(args, directories)
        lis_scores_df = combine_lis_scores(args, directories)
        combined_df = pd.merge(lis_scores_df, ppiscreenml_scores_df, on="model_name", how="left")
        combined_df.to_csv(f"{args.working_directory}/full_scores.csv")
        sys.exit("Finished after combining scores")

    # Obtain previously predicted target proteins
    predicted = set(get_predicted(args, directories))

    # Prepare SLURM job lists for LIS and PPIscreenML
    if args.mode == "compute_scores":
        predicted_ppiscreenml = set(get_predicted_ppiscreenml(directories))
        for file in files:
            accession = file.stem
            if accession in predicted:
                continue
            with file.open() as json_file:
                json_data = json.load(json_file)
            bait["jobs"].append(accession)

        for file in files:
            accession = file.stem
            if accession in predicted_ppiscreenml:
                continue
            with file.open() as json_file:
                json_data = json.load(json_file)
            bait["ppiscreenml_jobs"].append(accession)

    # In MSA or Inference mode, create JSON input files
    else:
        if not args.no_new_jsons:
            create_input_files(args)

        too_large = set(get_too_large(args))
        skipped_too_large = []
        no_a3m = []

        # In Inference mode, extract new MSAs
        if args.mode == "inference":
            
            a3m_files = set(get_a3m_files(args))
            msa_predictions_dir = working_dir / "predictions_msa"

            if msa_predictions_dir.exists():
                msa_dirs = [d for d in msa_predictions_dir.iterdir() if d.is_dir()]
                new_a3ms = extract_a3ms(msa_dirs, a3m_files, args)
                a3m_files.update(new_a3ms)

        # Prepare SLURM job lists for MSA and Inference mode
        for file in files:
            accession = file.stem

            if accession in predicted:
                continue

            if args.mode == "inference" and accession not in a3m_files:
                no_a3m.append(accession)
                continue

            if args.mode == "msa" and accession in too_large:
                skipped_too_large.append(accession)
                continue

            with file.open() as json_file:
                json_data = json.load(json_file)

            sequence_length = sum(len(seq["protein"]["sequence"]) for seq in json_data["sequences"])

            # Sort jobs by sequence length
            if sequence_length <= 3000:
                bait["jobs"].append(accession)
            else:
                bait["too_long_jobs"].append(accession)
    
        processed = (
            len(predicted)  
            + len(bait["jobs"]) 
            + len(bait["too_long_jobs"]) 
            + len(skipped_too_large) 
            + len(no_a3m))

        print(bait)
        print(f"Jobs: {len(bait['jobs'])}")
        print(f"Too long jobs: {len(bait['too_long_jobs'])}")
        print(f"Already predicted: {len(predicted)}")
        print(f"Total proteins: {len(files)}")
        print(f"Skipped too large: {len(skipped_too_large)}")
        print(f"Proteins missing: {len(files) - processed}")
        print(f"No A3M: {len(no_a3m)}")
        print("\n")

    #Submit the array jobs. We first batch jobs and submit one array job per batch.
    batched = list(chunks(bait["jobs"], 1000))
    too_long_batched = list(chunks(bait["too_long_jobs"], 1000))
    ppiscreenml_batched = list(chunks(bait["ppiscreenml_jobs"], 1000))

    for i, batch in enumerate(batched):
        path = bait["list_path"] / f"{i}-job.list"
        with path.open("w") as file:
            file.write("\n".join(batch) + "\n")
        run_predictions(len(batch), path, bait["predictions_path"], args)

    for i, batch in enumerate(too_long_batched):
        path = bait["list_path"] / f"{i}-too_long_job.list"
        with path.open("w") as file:
            file.write("\n".join(batch) + "\n")
            
    if args.mode == "compute_scores":
        for i, batch in enumerate(ppiscreenml_batched):
            path = bait["list_path"] / f"{i}-job.list"
            with path.open("w") as file:
                file.write("\n".join(batch) + "\n")
            run_predictions(len(batch), path, bait["predictions_path"], args)

    print("Done submitting jobs.")