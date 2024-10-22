import rdata
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
import seaborn as sns
from itertools import combinations


prob_matrix = rdata.read_rds('./mutprocesses/MutProcesses_Probabilities_Patients_PPCG.rds')

prob_matrix = pd.DataFrame(prob_matrix.data, index=prob_matrix.dim_0.data, columns=prob_matrix.dim_1.data)

import matplotlib.pyplot as plt

# Set random seed for reproducibility
np.random.seed(42)

# Parameters
n_permutations = 1000
alpha = 0.1
clusters = prob_matrix.columns
patients = prob_matrix.index

# Initialize dictionary to store null distributions
null_distributions = {cluster: [] for cluster in clusters}

# Perform permutations
for i in range(n_permutations):
    # Shuffle probabilities within each row
    permuted_matrix = prob_matrix.apply(lambda x: pd.Series(np.random.permutation(x), prob_matrix.columns), axis=1)

    for cluster in clusters:
        null_distributions[cluster].extend(permuted_matrix[cluster].values)

# Initialize DataFrame for probability of assignment
p_values = pd.DataFrame(1, index=patients, columns=clusters)

# Calculate probabilities
for cluster in clusters:
    observed_probs = prob_matrix[cluster].values
    null_probs = np.array(null_distributions[cluster])

    # Calculate probabilities: proportion of null >= observed
    p_vals = np.mean(null_probs >= observed_probs[:, np.newaxis], axis=1)
    p_values[cluster] = p_vals

# Binarize based on adjusted p-values
binary_matrix = (p_values < alpha).astype(int)

# Save the binary matrix
binary_matrix.to_csv('binary_cluster_assignments.csv')
print("Binary cluster assignments saved to 'binary_cluster_assignments.csv'.")


## SUMMARIZING THE RESULTS

# Calculate the number of clusters per patient
binary_matrix['Cluster_Count'] = binary_matrix[clusters].sum(axis=1)

# Create a new DataFrame with PatientID and Cluster_Count
cluster_counts = binary_matrix['Cluster_Count']

# Save results to summarize
old_result = rdata.read_rds('./mutprocesses/MutProcesses_Assignment_Patients_PPCG.rds')
old_result.set_index('WGS_AssayID', inplace=True)
binary_matrix_sorted = binary_matrix.sort_index()
binary_matrix_sorted["Cluster_ID"]=old_result["cluster_id"]
binary_matrix_sorted.loc[:,"New_assignment"] = binary_matrix_sorted.apply(lambda x: ','.join(x.index[x.astype(bool)].tolist()[0:x["Cluster_Count"]]), 1)
binary_matrix_sorted.to_csv('binary_cluster_assignments_extended.csv')

