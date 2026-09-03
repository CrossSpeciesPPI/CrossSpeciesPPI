import os
import json
import warnings
import argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from Bio.PDB import MMCIF2Dict
from collections import Counter
from scipy.spatial.distance import pdist, squareform

def args():
    parser = argparse.ArgumentParser()

    parser.add_argument('--working_directory', type=str, help='path to the AF output folder')
    parser.add_argument('--lis_pae_cutoff', type=int)
    parser.add_argument('--lis_distance_cutoff', type=int)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--accession', type=str)
    parser.add_argument('--show_plots', type=bool, default=False, help='whether to show the LIS plots')

    args = parser.parse_args()

    return args




def transform_pae_matrix(pae_matrix, pae_cutoff):
    # Initialize the transformed matrix with zeros
    transformed_pae = np.zeros_like(pae_matrix)

    # Apply transformation: pae = 0 -> score = 1, pae = cutoff -> score = 0, above cutoff -> score = 0
    # Linearly scale values between 0 and cutoff to fall between 1 and 0
    within_cutoff = pae_matrix < pae_cutoff
    transformed_pae[within_cutoff] = 1 - (pae_matrix[within_cutoff] / pae_cutoff)
    
    return transformed_pae

def calculate_mean_lis(transformed_pae, subunit_number):
    # Calculate the cumulative sum of protein lengths to get the end indices of the submatrices
    cum_lengths = np.cumsum(subunit_number)
    
    # Add a zero at the beginning of the cumulative lengths to get the start indices
    start_indices = np.concatenate(([0], cum_lengths[:-1]))
    
    # Initialize an empty matrix to store the mean LIS
    mean_lis_matrix = np.zeros((len(subunit_number), len(subunit_number)))
    
    # Iterate over the start and end indices
    for i in range(len(subunit_number)):
        for j in range(len(subunit_number)):
            # Get the start and end indices of the interaction submatrix
            start_i, end_i = start_indices[i], cum_lengths[i]
            start_j, end_j = start_indices[j], cum_lengths[j]
            
            # Get the interaction submatrix
            submatrix = transformed_pae[start_i:end_i, start_j:end_j]
            
            # Calculate the mean LIS, considering only non-zero values
            mean_lis = submatrix[submatrix > 0].mean()
            
            # Store the mean LIS in the matrix
            mean_lis_matrix[i, j] = mean_lis
    
    return mean_lis_matrix

def calculate_contact_map(cif_file, distance_threshold):
    def read_cif_lines(cif_path):
        with open(cif_path, 'r') as file:
            lines = file.readlines()

        residue_lines = []
        for line in lines:
            if line.startswith('ATOM') and ('CB' in line or 'GLY' in line and 'CA' in line):
                residue_lines.append(line.strip())  # Store the line if it meets the criteria for ATOM

            elif line.startswith('ATOM') and 'P' in line.split():
                residue_lines.append(line.strip()) # Store the line if it meets the criteria for ATOM

            elif line.startswith('HETATM') and 'CA' in line:
                residue_lines.append(line.strip())  # Store all HETATM lines

        return residue_lines

    def lines_to_dataframe(residue_lines):
        # Split lines and create a list of dictionaries for each atom
        data = []
        for line in residue_lines:
            parts = line.split()
            # Correctly convert numerical values
            for i in range(len(parts)):
                try:
                    parts[i] = float(parts[i])
                except ValueError:
                    pass
            data.append(parts)

        df = pd.DataFrame(data)

        # Add line number column
        df.insert(0, 'residue', range(1, 1 + len(df)))

        return df

    # Read lines from CIF file
    residue_lines = read_cif_lines(cif_file)

    # Convert lines to DataFrame
    df = lines_to_dataframe(residue_lines)

    # Assuming the columns for x, y, z coordinates are at indices 11, 12, 13 after insertion
    coordinates = df.iloc[:, 11:14].to_numpy()

    distances = squareform(pdist(coordinates))

    # Assuming the column for atom names is at index 3 after insertion
    has_phosphorus = df.iloc[:, 3].apply(lambda x: 'P' in str(x)).to_numpy()

    # Adjust the threshold for phosphorus-containing residues
    adjusted_distances = np.where(has_phosphorus[:, np.newaxis] | has_phosphorus[np.newaxis, :], 
                                  distances - 4, distances)

    contact_map = np.where(adjusted_distances < distance_threshold, 1, 0)

    return contact_map


def load_and_plot_heatmap(json_file):
    # Step 1: Load JSON file
    with open(json_file, 'r') as file:
        data = json.load(file)
    
    # Step 2: Extract IPTM matrix
    iptm_matrix = data['chain_pair_iptm']
    
    # Step 3: Convert None to np.nan (or any other value you prefer)
    iptm_matrix = np.array(iptm_matrix, dtype=float)  # Converts None to np.nan automatically
    
    # Step 4: Create heatmap
    plt.figure(figsize=(10, 8))
    plt.imshow(iptm_matrix, cmap='viridis', vmin = 0, vmax = 1, interpolation='nearest')
    plt.colorbar(label='ipTM')
    plt.title('Heatmap of IPTM')
    # plt.xlabel('Chain Index')
    # plt.ylabel('Chain Index')
    plt.show()


def generate_json_paths(base_path, seed, number_of_models=5):
    """
    Generates a list of JSON file paths for a given number of models within a specified base path.

    Parameters:
    - base_path (str): The base directory where the model JSON files are stored.
    - number_of_models (int): The number of model JSON files to generate paths for.

    Returns:
    - list: A list of fully qualified paths to the JSON files.
    """

    json_files = [f"{base_path}/seed-{seed}_sample-{model}/confidences.json" for model in range(number_of_models)]                                     #use for regular analysis

    return json_files

def afm3_plot_average(af3_jsons, pae_cutoff, distance_cutoff):

    mpl.rcParams['figure.dpi'] = 150 # change this for high resolution output

    # Initialize the sum of PAE matrices, transformed PAE matrices, mean LIS matrices, and contact maps
    sum_pae_matrix = None
    sum_transformed_pae_matrix = None
    sum_mean_lis_matrix = None
    sum_contact_lia_map = None
    sum_iptm_matrix = None
    
    for af3_json in af3_jsons:
        json_data = json.load(open(af3_json,'rb'))
        json_confidence = af3_json.replace('confidences', 'summary_confidences')
        confidence_data = json.load(open(json_confidence, 'rb'))
        token_chain_ids = json_data['token_chain_ids']
        chain_residue_counts = Counter(token_chain_ids)
        subunit_number = list(chain_residue_counts.values())    
        pae_matrix = np.array(json_data['pae'])
        subunit_sizes = subunit_number

        cif_file = af3_json.replace('confidences', 'model').replace('.json', '.cif')
        
        # Transform the PAE matrix
        transformed_pae_matrix = transform_pae_matrix(pae_matrix, pae_cutoff)
        transformed_pae_matrix = np.nan_to_num(transformed_pae_matrix)

        # Calculate the mean LIS matrix
        mean_lis_matrix = calculate_mean_lis(transformed_pae_matrix, subunit_sizes)
        mean_lis_matrix = np.nan_to_num(mean_lis_matrix)

        contact_map = calculate_contact_map(cif_file, distance_cutoff)
        combined_map = np.where((transformed_pae_matrix > 0) & (contact_map == 1), transformed_pae_matrix, 0)

        mean_clis_matrix = calculate_mean_lis(combined_map, subunit_sizes)
        mean_clis_matrix = np.nan_to_num(mean_clis_matrix)
        
        iptm_matrix = confidence_data['chain_pair_iptm']
        iptm_matrix = np.array(iptm_matrix, dtype=float)  # Converts None to np.nan automatically
        iptm_matrix = np.nan_to_num(iptm_matrix)

        # Add the matrices to the sum
        if sum_pae_matrix is None:
            sum_pae_matrix = pae_matrix
            sum_transformed_pae_matrix = transformed_pae_matrix
            sum_mean_lis_matrix = mean_lis_matrix
            sum_mean_clis_matrix = mean_clis_matrix
            sum_contact_lia_map = combined_map
            sum_iptm_matrix = iptm_matrix
        else:
            sum_pae_matrix += pae_matrix
            sum_transformed_pae_matrix += transformed_pae_matrix
            sum_mean_lis_matrix += mean_lis_matrix
            sum_mean_clis_matrix += mean_clis_matrix
            sum_contact_lia_map += combined_map
            sum_iptm_matrix += iptm_matrix

    # Calculate the average matrices
    avg_pae_matrix = sum_pae_matrix / len(af3_jsons)
    avg_transformed_pae_matrix = sum_transformed_pae_matrix / len(af3_jsons)
    avg_mean_lis_matrix = sum_mean_lis_matrix / len(af3_jsons)
    avg_mean_clis_matrix = sum_mean_clis_matrix / len(af3_jsons)
    sum_contact_lia_map = sum_contact_lia_map / len(af3_jsons)
    avg_iptm_matrix = sum_iptm_matrix / len(af3_jsons)    

    # Replace nan with 0 
    avg_pae_matrix = np.nan_to_num(avg_pae_matrix)
    avg_transformed_pae_matrix = np.nan_to_num(avg_transformed_pae_matrix)
    avg_mean_lis_matrix = np.nan_to_num(avg_mean_lis_matrix)
    avg_mean_clis_matrix = np.nan_to_num(avg_mean_clis_matrix)
    avg_iptm_matrix = np.nan_to_num(avg_iptm_matrix)

    # Create a figure with 1 row and 5 columns
    fig, axs = plt.subplots(1, 6, figsize=(30, 5))

    # Calculate the cumulative sum of subunit sizes to get the boundaries
    boundaries = np.cumsum(subunit_sizes)[:-1]

    # Plotting the average PAE matrix
    cax1 = axs[0].matshow(avg_pae_matrix, cmap='bwr')
    fig.colorbar(cax1, ax=axs[0], label='Average Predicted Aligned Error (PAE)', shrink=0.5)
    axs[0].set_title('Average Predicted Aligned Error Map')
    axs[0].xaxis.tick_bottom()

    # Add vertical and horizontal lines at the boundaries
    for boundary in boundaries:
        axs[0].axvline(x=boundary, color='black', lw=1, linestyle='-')
        axs[0].axhline(y=boundary, color='black', lw=1, linestyle='-')

    # Plotting the average transformed PAE matrix
    cax2 = axs[1].matshow(avg_transformed_pae_matrix, cmap='Blues', vmin=0, vmax=1)
    fig.colorbar(cax2, ax=axs[1], label='Average Local Interaction Score (LIS)', shrink=0.5)
    axs[1].set_title('Average Local Interaction Area Map')
    axs[1].xaxis.tick_bottom()

    # Add vertical and horizontal lines at the boundaries
    for boundary in boundaries:
        axs[1].axvline(x=boundary, color='black', lw=1, linestyle='-')
        axs[1].axhline(y=boundary, color='black', lw=1, linestyle='-')

    # Plot the average mean LIS matrix as a heatmap
    cax3 = axs[2].imshow(avg_mean_lis_matrix, cmap='magma_r', interpolation='nearest', vmin=0, vmax=1)
    fig.colorbar(cax3, ax=axs[2], label='Average Local Interaction Score (LIS)', shrink=0.5)
    axs[2].set_title('Average Local Interaction Score Heatmap')
    subunit_labels = [i for i in range(1, len(subunit_sizes)+1)]
    axs[2].set_xticks(np.arange(len(subunit_sizes)))
    axs[2].set_yticks(np.arange(len(subunit_sizes)))
    axs[2].set_xticklabels(subunit_labels)
    axs[2].set_yticklabels(subunit_labels)

    for i in range(len(subunit_sizes)):
        for j in range(len(subunit_sizes)):
            value = avg_mean_lis_matrix[i, j]
            text_color = 'w' if value > 0.5 else 'k'  
            axs[2].text(j, i, format(value, '.3f'), ha='center', va='center', color=text_color)


    # Plotting the average mean contact LIS PAE matrix
    cax4 = axs[3].matshow(sum_contact_lia_map, cmap='Reds', vmin=0, vmax=1)
    for boundary in boundaries:
        axs[3].axvline(x=boundary, color='black', lw=1, linestyle='-')
        axs[3].axhline(y=boundary, color='black', lw=1, linestyle='-')

    fig.colorbar(cax4, ax=axs[3], label='Average Contact Local Interaction Score (cLIS)', shrink=0.5)
    axs[3].xaxis.tick_bottom()
    axs[3].set_title(f'Average Contact Local Interaction Area Map')

    # Plot the mean cLIS matrix as a heatmap
    cax5 = axs[4].imshow(avg_mean_clis_matrix, cmap='magma_r', interpolation='nearest', vmin=0, vmax=1)
    fig.colorbar(cax5, ax=axs[4], label='Average Contact Local Interaction Score (cLIS)', shrink=0.5)
    axs[4].set_title(f'Average Contact Local Interaction Score Heatmap')
    subunit_labels = [i for i in range(1, len(subunit_sizes)+1)]
    axs[4].set_xticks(np.arange(len(subunit_sizes)))
    axs[4].set_yticks(np.arange(len(subunit_sizes)))
    axs[4].set_xticklabels(subunit_labels)
    axs[4].set_yticklabels(subunit_labels)

    for i in range(len(subunit_sizes)):
        for j in range(len(subunit_sizes)):
            value = avg_mean_clis_matrix[i, j]
            text_color = 'w' if value > 0.5 else 'k'  
            axs[4].text(j, i, format(value, '.3f'), ha='center', va='center', color=text_color)


    cax6 = axs[5].imshow(avg_iptm_matrix, cmap='Greens', vmin = 0, vmax = 1, interpolation='nearest')
    fig.colorbar(cax6, ax=axs[5], label='ipTM', shrink=0.5)
    axs[5].set_title(f'Average ipTM Heatmap')

    # Set the ticks to start from 1 and be integers
    ticks = np.arange(1, avg_iptm_matrix.shape[0] + 1)
    axs[5].set_xticks(ticks - 1)
    axs[5].set_yticks(ticks - 1)
    axs[5].set_xticklabels(ticks)
    axs[5].set_yticklabels(ticks)

    # Display the values of the IPTM matrix on the heatmap
    for i in range(avg_iptm_matrix.shape[0]):
        for j in range(avg_iptm_matrix.shape[1]):
            value = avg_iptm_matrix[i, j]
            if np.isnan(value):
                continue  # Skip NaN values
            text_color = 'w' if value > 0.7 else 'k'
            axs[5].text(j, i, format(value, '.3f'), ha='center', va='center', color=text_color)
   
    output_folder = os.path.dirname(os.path.dirname(af3_jsons[0]))
    output_path = os.path.join(output_folder, f"avg_LIS_plot.png")

    plt.tight_layout()
    plt.savefig(output_path)


def get_res_plddts(cif_file):
    m = MMCIF2Dict.MMCIF2Dict(cif_file)
    plddts = np.array(m['_ma_qa_metric_local.metric_value'], dtype=float)
    return plddts


def afm3_plot_average_to_df(af3_jsons, pae_cutoff, distance_cutoff):
    sum_pae_matrix = None
    sum_transformed_pae_matrix = None
    sum_mean_lis_matrix = None
    sum_contact_lia_map = None
    sum_iptm_matrix = None
    all_interactions = []
    model_number = 0

    model_nums = []
    ii = []
    jj = []
    ress_i = []
    ress_j = []
    pae_ress_i = []
    pae_ress_j = []

    for af3_json in af3_jsons:

        json_data = json.load(open(af3_json, 'rb'))
        json_confidence = af3_json.replace('confidences', 'summary_confidences')
        confidence_data = json.load(open(json_confidence, 'rb'))
        token_chain_ids = json_data['token_chain_ids']
        chain_residue_counts = Counter(token_chain_ids)
        subunit_number = list(chain_residue_counts.values())
        pae_matrix = np.array(json_data['pae'])
        subunit_sizes = subunit_number

        cif_file = af3_json.replace('confidences', 'model').replace('.json', '.cif')

        plddts = get_res_plddts(cif_file)

        transformed_pae_matrix = transform_pae_matrix(pae_matrix, pae_cutoff)
        transformed_pae_matrix = np.nan_to_num(transformed_pae_matrix)
        lia_map = np.where(transformed_pae_matrix > 0, 1, 0)

        mean_lis_matrix = calculate_mean_lis(transformed_pae_matrix, subunit_sizes)
        mean_lis_matrix = np.nan_to_num(mean_lis_matrix)

        contact_map = calculate_contact_map(cif_file, distance_cutoff)
        combined_map = np.where((transformed_pae_matrix > 0) & (contact_map == 1), transformed_pae_matrix, 0)

        combined_ipae_map = np.where((pae_matrix >= 0) & (contact_map == 1), pae_matrix, 0)
        mean_ipae_matrix = calculate_mean_lis(combined_ipae_map, subunit_sizes)
        mean_ipae_matrix = np.nan_to_num(mean_ipae_matrix)

        mean_clis_matrix = calculate_mean_lis(combined_map, subunit_sizes)
        mean_clis_matrix = np.nan_to_num(mean_clis_matrix)

        lia_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))
        lir_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))
        clia_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))
        clir_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))
        iplddt_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))
        contact_iplddt_matrix = np.zeros((len(subunit_sizes), len(subunit_sizes)))

        for i in range(len(subunit_sizes)):
            for j in range(len(subunit_sizes)):
                start_i, end_i = sum(subunit_sizes[:i]), sum(subunit_sizes[:i+1])
                start_j, end_j = sum(subunit_sizes[:j]), sum(subunit_sizes[:j+1])
                interaction_submatrix = lia_map[start_i:end_i, start_j:end_j]

                lia_matrix[i, j] = int(np.count_nonzero(interaction_submatrix))
                residues_i = np.unique(np.where(interaction_submatrix > 0)[0]) + start_i
                residues_j = np.unique(np.where(interaction_submatrix > 0)[1]) + start_j
                lir_matrix[i, j] = int(len(residues_i) + len(residues_j))

                combined_submatrix = combined_map[start_i:end_i, start_j:end_j]
                clia_matrix[i, j] = int(np.count_nonzero(combined_submatrix))

                contact_submatrix = contact_map[start_i:end_i, start_j:end_j]
                contact_residues_i = np.unique(np.where(contact_submatrix > 0)[0]) + start_i
                contact_residues_j = np.unique(np.where(contact_submatrix > 0)[1]) + start_j

                residues_i = np.unique(np.where(combined_submatrix > 0)[0]) + start_i
                residues_j = np.unique(np.where(combined_submatrix > 0)[1]) + start_j

                model_nums.append(model_number)
                ii.append(i)
                jj.append(j)
                ress_i.append((contact_residues_i - start_i + 1).tolist())
                ress_j.append((contact_residues_j - start_j + 1).tolist())
                pae_ress_i.append((residues_i - start_i + 1).tolist())
                pae_ress_j.append((residues_j - start_j + 1).tolist())

                mean_iplddt = np.mean(np.concatenate([plddts[residues_i], plddts[residues_j]]))
                iplddt_matrix[i, j] = mean_iplddt

                contact_mean_iplddt = np.mean(np.concatenate([plddts[contact_residues_i], plddts[contact_residues_j]]))
                contact_iplddt_matrix[i,j] = contact_mean_iplddt

                clir_matrix[i, j] = int(len(residues_i) + len(residues_j))

        iptm_matrix = confidence_data['chain_pair_iptm']
        iptm_matrix = np.array(iptm_matrix, dtype=float)
        iptm_matrix = np.nan_to_num(iptm_matrix)

        iplddt_matrix = np.nan_to_num(iplddt_matrix)
        contact_iplddt_matrix = np.nan_to_num(contact_iplddt_matrix)

        ptm = confidence_data["ptm"]
        disordered = confidence_data['fraction_disordered']

        if sum_pae_matrix is None:
            sum_pae_matrix = pae_matrix
            sum_transformed_pae_matrix = transformed_pae_matrix
            sum_mean_lis_matrix = mean_lis_matrix
            sum_contact_lia_map = combined_map
            sum_iptm_matrix = iptm_matrix
        else:
            sum_pae_matrix += pae_matrix
            sum_transformed_pae_matrix += transformed_pae_matrix
            sum_mean_lis_matrix += mean_lis_matrix
            sum_contact_lia_map += combined_map
            sum_iptm_matrix += iptm_matrix

        folder_name = os.path.basename(os.path.dirname(af3_json))
        for i in range(len(subunit_sizes)):
            for j in range(len(subunit_sizes)):
                interaction = {
                    'folder_name': folder_name,
                    'model_number': model_number,
                    'protein_1': i + 1,
                    'protein_2': j + 1,
                    'LIS': mean_lis_matrix[i, j],
                    'LIA': lia_matrix[i, j],
                    'LIR': lir_matrix[i, j],
                    'cLIS': mean_clis_matrix[i, j],
                    'cLIA': clia_matrix[i, j],
                    'cLIR': clir_matrix[i, j],
                    'iptm': iptm_matrix[i, j],
                    'iPAE': mean_ipae_matrix[i, j],
                    'ipLDDT': iplddt_matrix[i, j],
                    'contact_ipLDDT': contact_iplddt_matrix[i,j],
                    'pTM': ptm,
                    'fraction_disordered': disordered,
                }
                all_interactions.append(interaction)
        model_number += 1

    avg_pae_matrix = sum_pae_matrix / len(af3_jsons)
    avg_transformed_pae_matrix = sum_transformed_pae_matrix / len(af3_jsons)
    avg_mean_lis_matrix = sum_mean_lis_matrix / len(af3_jsons)
    avg_contact_lia_map = sum_contact_lia_map / len(af3_jsons)
    avg_iptm_matrix = sum_iptm_matrix / len(af3_jsons)

    avg_pae_matrix = np.nan_to_num(avg_pae_matrix)
    avg_transformed_pae_matrix = np.nan_to_num(avg_transformed_pae_matrix)
    avg_mean_lis_matrix = np.nan_to_num(avg_mean_lis_matrix)
    avg_iptm_matrix = np.nan_to_num(avg_iptm_matrix)

    df_interactions = pd.DataFrame(all_interactions)
    df_interactions['interaction'] = df_interactions.apply(lambda row: tuple(sorted((row['protein_1'], row['protein_2']))), axis=1)
    df_merged = df_interactions.groupby(['folder_name', 'model_number', 'interaction']).mean().reset_index()
    df_merged[['protein_1', 'protein_2']] = pd.DataFrame(df_merged['interaction'].tolist(), index=df_merged.index)
    df_merged = df_merged.drop(columns=['interaction'])

    # Calculate average values for each protein pair and add as new rows
    avg_rows = []
    interaction_pairs = df_merged.groupby(['protein_1', 'protein_2'])

    for (protein_1, protein_2), group in interaction_pairs:
        avg_row = {
            'folder_name': folder_name,
            'model_number': 'average',
            'protein_1': protein_1,
            'protein_2': protein_2,
            'LIS': group['LIS'].mean(),
            'LIA': group['LIA'].mean(),
            'LIR': group['LIR'].mean(),
            'cLIS': group['cLIS'].mean(),
            'cLIA': group['cLIA'].mean(),
            'cLIR': group['cLIR'].mean(),
            'iptm': group['iptm'].mean(),
            'iPAE': group['iPAE'].mean(),
            'ipLDDT': group['ipLDDT'].mean(),
            'contact_ipLDDT': group['contact_ipLDDT'].mean(),
            'pTM': group['pTM'].mean(),
            'fraction_disordered': group['fraction_disordered'].mean(),
        }
        avg_rows.append(avg_row)

    df_avg = pd.DataFrame(avg_rows)
    df_merged = pd.concat([df_merged, df_avg], ignore_index=True)

    df_merged['LIA'] = df_merged['LIA'].astype(int)
    df_merged['LIR'] = df_merged['LIR'].astype(int)
    df_merged['cLIA'] = df_merged['cLIA'].astype(int)
    df_merged['cLIR'] = df_merged['cLIR'].astype(int)

    contact_dict = {"model_number": model_nums, "i": ii, "j": jj, "residues_i": ress_i, "residues_j": ress_j, "pae_filtered_residues_i": pae_ress_i, "pae_filtered_residues_j": pae_ress_j}
    contact_df = pd.DataFrame(contact_dict)

    # Save DataFrame to CSV
    output_folder = os.path.dirname(os.path.dirname(af3_jsons[0]))
    output_path = os.path.join(output_folder, f"all_models_lis_analysis.csv")
    output_path_contacts = os.path.join(output_folder, f"all_models_contact_residues.csv")
    
    contact_df.to_csv(output_path_contacts, index=False)
    df_merged.to_csv(output_path, index=False)
    print("Results saved to: ", output_path)

    return df_merged

if __name__ == "__main__":
    args = args()
    warnings.filterwarnings('ignore')
    np.seterr(divide='ignore', invalid='ignore')
    dir = f"{args.working_directory}/{args.accession}"
    print(dir)

    json_files = generate_json_paths(dir, args.seed, number_of_models=5)
    if not os.path.isfile(json_files[1]):
        print(f"tried to find: {json_files}")
        raise Exception("ERROR: JSON path does not exist")

    if args.show_plots:
        afm3_plot_average(af3_jsons=json_files, pae_cutoff=args.lis_pae_cutoff, distance_cutoff=args.lis_distance_cutoff)

    df_interactions = afm3_plot_average_to_df(json_files, args.lis_pae_cutoff, args.lis_distance_cutoff)
