# Standard library packages
import io
import os
import numpy as np
import pandas as pd

large = pd.read_csv('python_results/large_metabolism_concise.csv')
small = pd.read_csv('python_results/metabolism_concise.csv')

# Filter the 'large' DataFrame where 'path_name' equals 'Total'
total_df = large[large['path_name'] == 'Total']

# Concatenate the 'path_name' columns from both DataFrames and drop duplicates while keeping the original order
unique_path_names = pd.concat([large['path_name'], small['path_name']]).drop_duplicates().tolist()

# Remove 'Total' from unique_path_names if it exists
if 'Total' in unique_path_names:
    unique_path_names.remove('Total')

# Add a new column to total_df for each unique path_name and set the dtype to 'object'
for path_name in unique_path_names:
    total_df[path_name] = np.nan
    total_df[path_name] = total_df[path_name].astype(object)

# Remove the 'path_name' and 'Total' columns from total_df
total_df = total_df.drop(columns=['path_name'], errors='ignore')

# Iterate over each row in total_df
for index, row in total_df.iterrows():
    cpd_name = row['cpd_name_ideom']
    
    # Check in the 'large' DataFrame
    for path_name in unique_path_names:
        if ((large['cpd_name_ideom'] == cpd_name) & (large['path_name'] == path_name)).any():
            total_df.at[index, path_name] = 'y'
    
    # Check in the 'small' DataFrame
    for path_name in unique_path_names:
        if ((small['cpd_name_ideom'] == cpd_name) & (small['path_name'] == path_name)).any():
            total_df.at[index, path_name] = 'y'

total_df.to_csv('python_results/metabolomics_annotated.csv', index=False)