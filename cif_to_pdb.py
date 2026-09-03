import argparse
import json
import shutil
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO


def get_args():
    """Obtain command-line arguments"""
    parser = argparse.ArgumentParser()

    parser.add_argument("--working_directory", required=True, help="Path to directory containing AF3 results (with direct subdirectories seed-x_model_y)")
    parser.add_argument("--seed", type=int, default=1, help="AF3 seed")
    parser.add_argument("--num_models", type=int, default=5, help="number of AF3 models per prediction")

    return parser.parse_args()


def main():
    """Create input files for PPIscreenML"""

    args = get_args()

    # Ensure PPIscreenML input files are stored in a separate subdirectory
    working_dir = Path(args.working_directory)
    output_dir = working_dir / "ppiscreenml_input"
    output_dir.mkdir(parents=True, exist_ok=True)

    cif_parser = MMCIFParser(QUIET=True)

    missing_models = []

    for model in range(args.num_models):
        model_dir = working_dir / f"seed-{args.seed}_sample-{model}"

        cif_file = model_dir / "model.cif"
        confidences_file = model_dir / "confidences.json"
        summary_file = model_dir / "summary_confidences.json"

        required_files = [
            cif_file,
            confidences_file,
            summary_file,
        ]

        missing_files = [
            file
            for file in required_files
            if not file.is_file()
        ]

        if missing_files:
            print(
                f"Skipping model {model}; missing: "
                + ", ".join(str(file) for file in missing_files)
            )
            missing_models.append(model)
            continue

        # Convert CIF to PDB
        structure = cif_parser.get_structure(
            f"model_{model}",
            str(cif_file),
        )

        temporary_pdb = model_dir / "model.pdb"

        pdb_writer = PDBIO()
        pdb_writer.set_structure(structure)
        pdb_writer.save(str(temporary_pdb))

        # Combine confidence JSON files
        with summary_file.open() as infile:
            summary_data = json.load(infile)

        with confidences_file.open() as infile:
            confidence_data = json.load(infile)

        combined_scores = {
            **summary_data,
            **confidence_data,
        }

        temporary_scores = (
            model_dir / f"prediction_scores_model{model}.json"
        )

        with temporary_scores.open("w") as outfile:
            json.dump(combined_scores, outfile)

        # Move files into PPIscreenML input directory
        destination_pdb = (
            output_dir / f"_relaxed_model{model}.pdb"
        )
        destination_scores = (
            output_dir / f"prediction_scores_model{model}.json"
        )

        shutil.move(temporary_pdb, destination_pdb)
        shutil.move(temporary_scores, destination_scores)

        print(f"Processed model {model}")

    if missing_models:
        print(f"Skipped models: {missing_models}")

    print(f"Output written to: {output_dir}")


if __name__ == "__main__":
    main()