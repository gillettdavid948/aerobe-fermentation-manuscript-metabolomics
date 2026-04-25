# Standard library packages
import io
import os
import numpy as np
import pandas as pd
# Import Biopython modules to interact with KEGG
from Bio import SeqIO
from Bio.KEGG import REST
from Bio.KEGG.KGML import KGML_parser

# Some code to return a Pandas dataframe, given tabular text
def to_df(result):
    return pd.read_table(io.StringIO(result), header=None)

# Read the CSV file into a DataFrame
largepathwaysoi = pd.read_csv('raw_data/map_kegg_pathways.csv')

# Create a dictionary with unique large_path as keys and list of path_ids as values
large_path_dict = largepathwaysoi.groupby('large_path')['path_id'].apply(list).to_dict()

# loop to retrieve compound ids (cpd_ID) and names from KEGG for pathways defined above
path_df_list = []
for path_name, path_id in large_path_dict.items():
    # get pathway info
    path_df = to_df(REST.kegg_link('cpd', path_id).read()).rename(columns={0:'path_ID',1:'cpd_ID'})
    path_df['cpd_ID'] = [row.split(':')[1] for row in path_df['cpd_ID']]
    # add human readable pathway name
    path_df['path_name'] = path_name
    # add human readable cpd names
    path_df['cpd_name'] = [REST.kegg_find('cpd', row).read().split('\t')[1].split('\n')[0] for row in path_df['cpd_ID']]
    # add all of the pathway info to a list
    path_df_list.append(path_df)

# concatenate the lists into one large dataframe
cpd_metabolism_large_curated = pd.concat(path_df_list)

# Remove the first 6 characters from the 'path_name' column
cpd_metabolism_large_curated['path_name'] = cpd_metabolism_large_curated['path_name'].str[6:]

cpd_metabolism_large_curated.to_csv('python_results/cpd_metabolism_large_curated.csv', index=False)

cpd_metabolism_large_curated = pd.read_csv('python_results/cpd_metabolism_large_curated.csv')

# read volcano plot output from Metaboanalyst 
TRvEXP = pd.read_csv('raw_data/111024_TRvsEXP.csv')
STvEXP = pd.read_csv('raw_data/111024_STvsEXP.csv')
STvTR = pd.read_csv('raw_data/111024_STvsTR.csv')

# Select only the relevant columns and add prefixes
TRvEXP = TRvEXP[['name', 'log2(FC)', 'p.adjusted']].rename(columns={
    'log2(FC)': 'TRvEXP_log2(FC)',
    'p.adjusted': 'TRvEXP_p_adj'
})

STvEXP = STvEXP[['name', 'log2(FC)', 'p.adjusted']].rename(columns={
    'log2(FC)': 'STvEXP_log2(FC)',
    'p.adjusted': 'STvEXP_p_adj'
})

STvTR = STvTR[['name', 'log2(FC)', 'p.adjusted']].rename(columns={
    'log2(FC)': 'STvTR_log2(FC)',
    'p.adjusted': 'STvTR_p_adj'
})
# Merge the dataframes on the 'name' column
large_metabolomics = TRvEXP.merge(STvEXP, on='name', how='outer').merge(STvTR, on='name', how='outer')

# modify metaboanalyst output to be compatible with downstream processing
# rename name column
large_metabolomics.rename(columns={'name': 'cpd_name_ideom'}, inplace=True)
# Remove the period and any character after it in the 'name' column (from duplicate values to match IDEOM_cpd)
large_metabolomics['cpd_name_ideom'] = large_metabolomics['cpd_name_ideom'].str.split('.').str[0]
# change underscores to commas
large_metabolomics = large_metabolomics.applymap(lambda x: x.replace('_', ',') if isinstance(x, str) else x)
# remove key metabolites with low confidence assignments identified by manual inspection (low throughput)
# List of values to be removed from 'cpd_name_ideom'
values_to_remove = [
    '6-Phosphonoglucono-D-lactone', 
    '2-Keto-3-deoxy-D-gluconic acid', 
    '2-Keto-3-deoxy-6-phosphogluconic acid', 
    'Gluconolactone', 
    'Ketoleucine'
]
# Remove rows where 'cpd_name_ideom' is in the list of values to remove
large_metabolomics = large_metabolomics[~large_metabolomics['cpd_name_ideom'].isin(values_to_remove)]

# add new column with matching compound IDs from IDEOM
# read .csv from IDEOM
IDEOM_cpd = pd.read_csv('raw_data/IDEOM_name-cpd_ID.csv')
# Convert all integer columns to float to allow NaN values
IDEOM_cpd = IDEOM_cpd.astype({col: 'float' for col in IDEOM_cpd.select_dtypes(include='int').columns})
# Replace cells with only 0s with NaN
IDEOM_cpd.replace('0', np.nan, inplace=True)

IDEOM_cpd.drop(columns = ['confidence', 'Map'], inplace=True)
IDEOM_cpd.drop_duplicates(inplace= True)
# Remove rows where 'path_ID' contains an underscore
IDEOM_cpd = IDEOM_cpd[~IDEOM_cpd['cpd_ID'].str.contains('_', na=False)]
#remove trailing blank spaces
IDEOM_cpd = IDEOM_cpd.apply(lambda x: x.str.strip() if x.dtype == "object" else x)
#read manually curated csv for metabolites that IDEOM had assigned multiple kegg IDs too 
IDEOM_cpd_multiple = pd.read_csv('raw_data/IDEOM_name-cpd_ID_duplicates.csv')

# Append IDEOM_cpd_multiple to IDEOM_cpd
IDEOM_cpd_combined = pd.concat([IDEOM_cpd, IDEOM_cpd_multiple], ignore_index=True)

large_metabolomics = pd.merge(large_metabolomics, IDEOM_cpd_combined, on='cpd_name_ideom', how='left')

large_metabolomics.to_csv('python_results/large_metabolomics.csv', index=False)

large_metabolomics = pd.read_csv('python_results/large_metabolomics.csv')

cpd_metabolism_large_curated = pd.read_csv('python_results/cpd_metabolism_large_curated.csv')
# add experimental data to each row for metabolism annotations
cpd_metabolism_large_curated_data = pd.merge(cpd_metabolism_large_curated, large_metabolomics, how = 'left', on=['cpd_ID'], suffixes=(None,'_ideom'))

# add lipid annotations (only for metabolites without kegg ids) from IDEOM onto cpd_metabolism_large_curated

# reload IDEOM_cpd (replace dropped columns)
IDEOM_cpd = pd.read_csv('raw_data/IDEOM_name-cpd_ID.csv')
#remove trailing blank spaces
IDEOM_cpd = IDEOM_cpd.apply(lambda x: x.str.strip() if x.dtype == "object" else x)
# Filter IDEOM_cpd for Lipid metabolism entries that don't have a kegg id
lipid_metabolism_entries = IDEOM_cpd[(IDEOM_cpd['Map'] == 'Lipid Metabolism') & (IDEOM_cpd['cpd_ID'] == "0")]

lipid_metabolism_entries.drop(columns = ['confidence', 'cpd_ID'], inplace=True)

lipid_metabolism_entries.rename(columns={'Map': 'path_name'}, inplace=True)

#rename to match capitlization in cpd_metablism_large_curated_data
lipid_metabolism_entries['path_name'] = lipid_metabolism_entries['path_name'].replace('Lipid Metabolism', 'Lipid metabolism')

lipid_metabolism_entries_data = pd.merge(lipid_metabolism_entries, large_metabolomics, how = 'left', on=['cpd_name_ideom'])

# Append to the curated DataFrame
cpd_metabolism_large_curated_data = pd.concat([cpd_metabolism_large_curated_data, lipid_metabolism_entries_data], ignore_index=True)

# Remove rows where all log2(FC) columns are NaN
cpd_metabolism_large_curated_data.dropna(subset=['TRvEXP_log2(FC)','STvEXP_log2(FC)','STvTR_log2(FC)',], how='all', inplace=True)

cpd_metabolism_large_curated_data.to_csv('python_results/cpd_metabolism_large_curated_data.csv', index=False)

cpd_metabolism_large_curated_data = pd.read_csv('python_results/cpd_metabolism_large_curated_data.csv')

# Make new concise dataframe as a basis for exporting to prism
large_metabolism_concise = cpd_metabolism_large_curated_data[['cpd_ID',
                                              'cpd_name_ideom', 
                                              'path_name',
                                              'TRvEXP_log2(FC)',
                                              'STvEXP_log2(FC)',
                                              'STvTR_log2(FC)',
                                              'TRvEXP_p_adj', 
                                              'STvEXP_p_adj',
                                              'STvTR_p_adj']]
# add values for everything by appending a copy of the large_metabolomics df
everything = large_metabolomics.copy()
# Add a new column 'path_name' with all values set to 'everything'
everything['path_name'] = 'Total'
# Ensure both DataFrames have the same columns before concatenation
everything = everything[large_metabolism_concise.columns]
# Concatenate 'large_metabolism_concise' with 'everything'
large_metabolism_concise = pd.concat([large_metabolism_concise, everything], ignore_index=True)

large_metabolism_concise.drop_duplicates(inplace= True)

# Remove rows where all cpd_name_ideom columns are NaN
large_metabolism_concise.dropna(subset=['cpd_name_ideom'], inplace=True)

# sort by path_name
large_metabolism_concise = large_metabolism_concise.sort_values(by=['path_name','cpd_name_ideom'], key=lambda x: x.map(lambda y: (y == 'Total', y) if x.name == 'path_name' else y))

large_metabolism_concise.to_csv('python_results/large_metabolism_concise.csv', index=False)

# Make a new dataframe where non significant values are excluded
cpd_metabolism_large_sig = large_metabolism_concise.copy()
cpd_metabolism_large_sig.loc[cpd_metabolism_large_sig['STvEXP_p_adj'] >= 0.01, 'STvEXP_log2(FC)'] = np.nan

cpd_metabolism_large_sig.loc[cpd_metabolism_large_sig['TRvEXP_p_adj'] >= 0.01, 'TRvEXP_log2(FC)'] = np.nan
cpd_metabolism_large_sig.loc[cpd_metabolism_large_sig['STvTR_p_adj'] >= 0.01, 'STvTR_log2(FC)'] = np.nan

# Make a new dataframe where significant values are excluded
cpd_metabolism_large_nonsig = large_metabolism_concise.copy()
cpd_metabolism_large_nonsig.loc[cpd_metabolism_large_nonsig['STvEXP_p_adj'] < 0.01, 'STvEXP_log2(FC)'] = np.nan
cpd_metabolism_large_nonsig.loc[cpd_metabolism_large_nonsig['TRvEXP_p_adj'] < 0.01, 'TRvEXP_log2(FC)'] = np.nan
cpd_metabolism_large_nonsig.loc[cpd_metabolism_large_nonsig['STvTR_p_adj'] < 0.01, 'STvTR_log2(FC)'] = np.nan

# Make a new dataframe where each the FC values are repeated in new columsn for each path_name
prism_metab_large_sig = cpd_metabolism_large_sig[['cpd_name_ideom', 
                                       'path_name',
                                       'TRvEXP_log2(FC)',
                                       'STvEXP_log2(FC)',
                                       'STvTR_log2(FC)']]

# Remove rows where all log2(FC) columns are NaN
prism_metab_large_sig.dropna(subset=['TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)'], how='all', inplace=True)

# Get unique path_name values
unique_path_names = prism_metab_large_sig['path_name'].unique()

# Iterate over each unique path_name
for path_name in unique_path_names:
    # Create new columns for each path_name and each log2 fold change type
    trans_exp_column = f"{path_name.replace(' ', '_')}_TRvEXP_log2(FC)"
    stat_exp_column = f"{path_name.replace(' ', '_')}_STvEXP_log2(FC)"
    stat_trans_column = f"{path_name.replace(' ', '_')}_STvTR_log2(FC)"
    
    # Initialize the new columns with NaN
    prism_metab_large_sig[trans_exp_column] = np.nan
    prism_metab_large_sig[stat_exp_column] = np.nan
    prism_metab_large_sig[stat_trans_column] = np.nan
    
    # Populate the new columns with values from the respective log2 fold change columns
    prism_metab_large_sig.loc[
        prism_metab_large_sig['path_name'] == path_name,
        trans_exp_column
    ] = prism_metab_large_sig['TRvEXP_log2(FC)']
    
    prism_metab_large_sig.loc[
        prism_metab_large_sig['path_name'] == path_name,
        stat_exp_column
    ] = prism_metab_large_sig['STvEXP_log2(FC)']
    
    prism_metab_large_sig.loc[
        prism_metab_large_sig['path_name'] == path_name,
        stat_trans_column
    ] = prism_metab_large_sig['STvTR_log2(FC)']

prism_metab_large_sig.to_csv('python_results/prism_metab_large_sig_updated.csv', index=False)

# Do the same but for non significant values
prism_metab_large_nonsig = cpd_metabolism_large_nonsig[['cpd_name_ideom', 
                                             'path_name',
                                             'TRvEXP_log2(FC)',
                                             'STvEXP_log2(FC)',
                                             'STvTR_log2(FC)']]

# Remove rows where all log2(FC) columns are NaN
prism_metab_large_nonsig.dropna(subset=['TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)'], how='all', inplace=True)

unique_path_names = prism_metab_large_nonsig['path_name'].unique()

for path_name in unique_path_names:
    trans_exp_column = f"{path_name.replace(' ', '_')}_TRvEXP_log2(FC)"
    stat_exp_column = f"{path_name.replace(' ', '_')}_STvEXP_log2(FC)"
    stat_trans_column = f"{path_name.replace(' ', '_')}_STvTR_log2(FC)"
    
    prism_metab_large_nonsig[trans_exp_column] = np.nan
    prism_metab_large_nonsig[stat_exp_column] = np.nan
    prism_metab_large_nonsig[stat_trans_column] = np.nan
    
    prism_metab_large_nonsig.loc[
        prism_metab_large_nonsig['path_name'] == path_name,
        trans_exp_column
    ] = prism_metab_large_nonsig['TRvEXP_log2(FC)']
    
    prism_metab_large_nonsig.loc[
        prism_metab_large_nonsig['path_name'] == path_name,
        stat_exp_column
    ] = prism_metab_large_nonsig['STvEXP_log2(FC)']
    
    prism_metab_large_nonsig.loc[
        prism_metab_large_nonsig['path_name'] == path_name,
        stat_trans_column
    ] = prism_metab_large_nonsig['STvTR_log2(FC)']

prism_metab_large_nonsig.to_csv('python_results/prism_metab__large_nonsig_updated.csv', index=False)