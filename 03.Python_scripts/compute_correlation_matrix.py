import pandas as pd
import numpy as np
from scipy.stats import pearsonr
from itertools import combinations
import os

# Function to compute pairwise correlations sequentially
def compute_correlation(data):
    # Set 'rid' as the index (gene IDs)
    data.set_index('rid', inplace=True)
    expression_data = data.values  # Convert to NumPy array for fast access
    gene_ids = data.index.tolist()
    n_genes = len(gene_ids)
    
    results = []
    for i, j in combinations(range(n_genes), 2):  # Iterate over all unique pairs
        x = expression_data[i, :]
        y = expression_data[j, :]
        
        # Compute correlation and p-value
        if np.all(x == x[0]) or np.all(y == y[0]):  # Handle constant rows
            cor, pval = np.nan, np.nan
        else:
            cor, pval = pearsonr(x, y)
        
        results.append((gene_ids[i], gene_ids[j], cor, pval))
    
    # Convert results to a DataFrame
    result_df = pd.DataFrame(results, columns=["GeneID1", "GeneID2", "Correlation", "PValue"])
    return result_df

if __name__ == "__main__":
    input_dir = '../../00.Data/02.LINCS/01.Cell_lines_gene_expression_matrix/01.Controls/'
    output_dir = '../../02.Results/00.LINCS/01.Control_correlation_matrix/'

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    for file in os.listdir(input_dir):
        if file.endswith('.csv'):
            print(f"Processing file: {file}")
            
            # Read data
            data = pd.read_csv(os.path.join(input_dir, file))
            
            # Compute correlations sequentially
            correlation_results = compute_correlation(data)
            
            # Save results
            output_file = os.path.join(output_dir, file)
            correlation_results.to_csv(output_file, index=False)
            print(f"Saved results to {output_file}")
