import io
import os
import numpy as np
import pandas as pd

large_sig = pd.read_csv('python_results/prism_metab_large_sig_updated.csv')
small_sig = pd.read_csv('python_results/prism_metab_sig_updated.csv')

# Exclude the specified columns
columns_to_exclude = ['cpd_name_ideom', 'path_name', 'TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)']

# Select the columns for which we want to calculate the mean and standard deviation
columns_to_calculate = [col for col in large_sig.columns if col not in columns_to_exclude]

# Calculate the mean and standard deviation for each column
means = large_sig[columns_to_calculate].mean()
std_devs = large_sig[columns_to_calculate].std()

# Create a new DataFrame to store the results
stats_df = pd.DataFrame({'Mean': means, 'Standard Deviation': std_devs})

# Read the small_sig DataFrame
small_sig = pd.read_csv('python_results/prism_metab_sig_updated.csv')

# Exclude the specified columns
columns_to_exclude = ['cpd_name_ideom', 'path_name', 'TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)']

# Select the columns for which we want to calculate the mean and standard deviation for small_sig
columns_to_calculate_small = [col for col in small_sig.columns if col not in columns_to_exclude]

# Calculate the mean and standard deviation for each column in small_sig
means_small = small_sig[columns_to_calculate_small].mean()
std_devs_small = small_sig[columns_to_calculate_small].std()

# Create a DataFrame for the small_sig results
stats_df_small = pd.DataFrame({'Mean': means_small, 'Standard Deviation': std_devs_small})

# Append the small_sig results to the existing stats_df
stats_df = stats_df._append(stats_df_small)
# Display the resulting DataFrame
print(stats_df)
stats_df.to_csv('python_results/metabolomics_stats.csv')