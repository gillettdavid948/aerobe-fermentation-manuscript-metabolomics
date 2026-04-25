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

# dictonary of KEGG pathways of interest and their associated path_id for Mycobacterium smegmatis
# Fatty acid metabolism is a combination of FA degradation and biosynthesis.
pathwaysoi = {'Glycolysis / Gluconeogenesis': ['md:M00001', 'md:M00003'],
              'TCA cycle': ['md:M00009','md:M000012'],
              'Pentose phosphate pathway': ['md:M00004', 'md:M00005'],
              'Entner-Doudoroff Pathway': ['md:M00008','md:M00308'],
              'Oxidative phosphorylation': 'map00190',
              'Fatty acid metabolism': ['map00061','map00071'],
              'Glyceride metabolism': 'map00561',
              'Phospholipid metabolism': 'map00564'
}
# loop to retrieve compound ids (cpd_ID) and names from KEGG for pathways defined above
path_df_list = []
for path_name, path_id in pathwaysoi.items():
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
cpd_metabolism_curated = pd.concat(path_df_list)

# add gluconate and gluconolactone to PPP and EDP since not include in relevant modules
# list cpd values
gluconate = ['C00257', 'C00198']
gluconate_df = pd.DataFrame({
    'cpd_ID': gluconate,
    'path_name': 'Pentose phosphate pathway',
    'cpd_name': [REST.kegg_find('cpd', cpd_ID).read().split('\t')[1].split('\n')[0] for cpd_ID in gluconate]
})
# EDP already has gluconate added
gluconolactone = ['C00198']
gluconolactone_df = pd.DataFrame({
    'cpd_ID': gluconolactone,
    'path_name': 'Entner-Doudoroff Pathway',
    'cpd_name': [REST.kegg_find('cpd', cpd_ID).read().split('\t')[1].split('\n')[0] for cpd_ID in gluconolactone]
})

cpd_metabolism_curated = pd.concat([cpd_metabolism_curated, gluconate_df, gluconolactone_df],ignore_index=True, sort=True)

cpd_metabolism_curated.to_csv('python_results/cpd_metabolism_curated.csv', index=False)

#read volcano plot output from Metaboanalyst 
TRvEXP = pd.read_csv('raw_data/111024_TRvsEXP.csv')
STvEXP = pd.read_csv('raw_data/111024_STvsEXP.csv')
STvTR = pd.read_csv('raw_data/111024_STvsTR.csv')

# Replace underscores with commas in the 'name' column
TRvEXP['name'] = TRvEXP['name'].str.replace('_', ',')
STvEXP['name'] = STvEXP['name'].str.replace('_', ',')
STvTR['name'] = STvTR['name'].str.replace('_', ',')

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
metabolomics = TRvEXP.merge(STvEXP, on='name', how='outer').merge(STvTR, on='name', how='outer')

metabolomics.rename(columns={'name': 'cpd_name_ideom'}, inplace=True)

# Remove the period and any character after it in the 'name' column (from duplicate values to match IDEOM_cpd)
metabolomics['cpd_name_ideom'] = metabolomics['cpd_name_ideom'].str.split('.').str[0]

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
metabolomics = metabolomics[~metabolomics['cpd_name_ideom'].isin(values_to_remove)]

# add new column with matching compound IDs from IDEOM
#read .csv from IDEOM
IDEOM_cpd = pd.read_csv('raw_data/IDEOM_name-cpd_ID.csv')
# Convert all integer columns to float to allow NaN values
IDEOM_cpd = IDEOM_cpd.astype({col: 'float' for col in IDEOM_cpd.select_dtypes(include='int').columns})
# Replace cells with only 0s with NaN
IDEOM_cpd.replace('0', np.nan, inplace=True)

IDEOM_cpd.drop(columns = ['confidence', 'Map'], inplace=True)
IDEOM_cpd.drop_duplicates(inplace= True)
# Remove rows where 'path_ID' contains an underscore
IDEOM_cpd = IDEOM_cpd[~IDEOM_cpd['cpd_ID'].str.contains('_', na=False)]

#read manually curated csv for metabolites that IDEOM had assigned multiple kegg IDs too 
IDEOM_cpd_multiple = pd.read_csv('raw_data/IDEOM_name-cpd_ID_duplicates.csv')

# Append IDEOM_cpd_multiple to IDEOM_cpd
IDEOM_cpd_combined = pd.concat([IDEOM_cpd, IDEOM_cpd_multiple], ignore_index=True)

# add IDEOM derived cpd kegg ids to metabolomics data
metabolomics = pd.merge(metabolomics, IDEOM_cpd_combined, on='cpd_name_ideom', how='left')

metabolomics.to_csv('python_results/metabolomics.csv', index=False)
metabolomics = pd.read_csv('python_results/metabolomics.csv')

cpd_metabolism_curated = pd.read_csv('python_results/cpd_metabolism_curated.csv')
# add experimental data to each row for metabolism annotations
cpd_metabolism_curated_data = pd.merge(cpd_metabolism_curated, metabolomics, 'left', on='cpd_ID', suffixes=(None,'_ideom'))

# Filter IDEOM_cpd for Lipid metabolism entries that don't have a kegg id

# add lipid annotations from IDEOM onto cpd_metabolism_curated
# IDEOM_pathway_list contains manually curated lists of pathways as annotated in IDEOM for each of 'Glyceride metabolism', 'Phospholipid metabolism' and 'Fatty acid metabolism'. 
IDEOM_pathway_list = pd.read_csv('raw_data/IDEOM_pathway_list.csv')
IDEOM_pathway_list = IDEOM_pathway_list.melt(id_vars=None, var_name='path_name', value_name='Pathway', ignore_index=False)
IDEOM_pathway_list = IDEOM_pathway_list.dropna()

# IDEOM_pathway contains compound IDs from IDEOM in the same row as their associated IDEOM pathway 
IDEOM_pathway = pd.read_csv('raw_data/IDEOM_name-pathway.csv')
# Remove trailing spaces from all string columns
IDEOM_pathway = IDEOM_pathway.apply(lambda x: x.str.strip() if x.dtype == "object" else x)
# Filter out rows where path_name is 0
IDEOM_pathway = IDEOM_pathway[IDEOM_pathway['Map'] != '0']
# Initialize an empty DataFrame to store the results
IDEOM_lipid = pd.DataFrame(columns=['path_name','cpd_name_ideom'])

# The code uses IDEOM pathway names in IDEOM_pathway_list to compile compound IDs in long format for each of the categories 'Glycerides', 'Phospholipids' and 'Fatty acids'.

# Iterate through each row in IDEOM_pathway_list
for index, row in IDEOM_pathway_list.iterrows():
    pathway = row['Pathway']
    path_name = row['path_name']
    
    # Find matching entries in IDEOM_pathway
    matching_entries = IDEOM_pathway[IDEOM_pathway['Pathway'] == pathway]
    
    # Extract the 'cpd_name_ideom' column from matching entries
    cpd_names = matching_entries['cpd_name_ideom']
    
    # Create a DataFrame with the path_name and cpd_name_ideom
    temp_df = pd.DataFrame({
        'path_name': path_name,
        'cpd_name_ideom': cpd_names
    })
    
    # Append the results to the new DataFrame
    IDEOM_lipid = pd.concat([IDEOM_lipid, temp_df], ignore_index=True)

IDEOM_lipid.to_csv('python_results/IDEOM_lipid.csv', index=False)
# add data to each metabolite
IDEOM_lipid_data = pd.merge(IDEOM_lipid, metabolomics, how = 'left', on=['cpd_name_ideom'])

IDEOM_lipid_data.to_csv('python_results/IDEOM_lipid_data.csv', index=False)

# Append to the curated DataFrame
cpd_metabolism_curated_data = pd.concat([cpd_metabolism_curated_data, IDEOM_lipid_data], ignore_index=True)
# Ensure the DataFrame is sorted by 'path_name'
cpd_metabolism_curated_data = cpd_metabolism_curated_data.sort_values(by=['path_name','cpd_name_ideom'])

# Remove rows where all log2(FC) columns are NaN
cpd_metabolism_curated_data.dropna(subset=['TRvEXP_log2(FC)','STvEXP_log2(FC)','STvTR_log2(FC)',], how='all', inplace=True)

cpd_metabolism_curated_data.to_csv('python_results/cpd_metabolism_curated_data.csv', index=False)

cpd_metabolism_curated_data = pd.read_csv('python_results/cpd_metabolism_curated_data.csv')

# Make new concise dataframe as a basis for exporting to prism
metabolism_concise = cpd_metabolism_curated_data[['cpd_ID',
                                              'cpd_name_ideom', 
                                              'path_name',
                                              'TRvEXP_log2(FC)',
                                              'STvEXP_log2(FC)',
                                              'STvTR_log2(FC)',
                                              'TRvEXP_p_adj', 
                                              'STvEXP_p_adj',
                                              'STvTR_p_adj']]

# remove duplicates (mainly from metabolites belonging to multiple modules in the same pathway)
metabolism_concise.drop_duplicates(inplace= True)
# drop metabolites pulled from KEGG with no associated data ()all cpd_name_ideom columns are NaN)
metabolism_concise.dropna(subset=['cpd_name_ideom'], inplace=True) 

metabolism_concise.to_csv('python_results/metabolism_concise.csv', index=False)


# Make a new dataframe where non significant values are excluded
cpd_metabolism_sig = metabolism_concise.copy()
cpd_metabolism_sig.loc[cpd_metabolism_sig['STvEXP_p_adj'] >= 0.01, 'STvEXP_log2(FC)'] = np.nan
cpd_metabolism_sig.loc[cpd_metabolism_sig['TRvEXP_p_adj'] >= 0.01, 'TRvEXP_log2(FC)'] = np.nan
cpd_metabolism_sig.loc[cpd_metabolism_sig['STvTR_p_adj'] >= 0.01, 'STvTR_log2(FC)'] = np.nan

# Make a new dataframe where significant values are excluded
cpd_metabolism_nonsig = metabolism_concise.copy()
cpd_metabolism_nonsig.loc[cpd_metabolism_nonsig['STvEXP_p_adj'] < 0.01, 'STvEXP_log2(FC)'] = np.nan
cpd_metabolism_nonsig.loc[cpd_metabolism_nonsig['TRvEXP_p_adj'] < 0.01, 'TRvEXP_log2(FC)'] = np.nan
cpd_metabolism_nonsig.loc[cpd_metabolism_nonsig['STvTR_p_adj'] < 0.01, 'STvTR_log2(FC)'] = np.nan

# Make a new dataframe where each the FC values are repeated in new columsn for each path_name
prism_metab_sig = cpd_metabolism_sig[['cpd_name_ideom', 
                                       'path_name',
                                       'TRvEXP_log2(FC)',
                                       'STvEXP_log2(FC)',
                                       'STvTR_log2(FC)']]

# Remove rows where all log2(FC) columns are NaN
prism_metab_sig.dropna(subset=['TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)'], how='all', inplace=True)

# Get unique path_name values
unique_path_names = prism_metab_sig['path_name'].unique()

# Iterate over each unique path_name
for path_name in unique_path_names:
    # Create new columns for each path_name and each log2 fold change type
    trans_exp_column = f"{path_name.replace(' ', '_')}_TRvEXP_log2(FC)"
    stat_exp_column = f"{path_name.replace(' ', '_')}_STvEXP_log2(FC)"
    stat_trans_column = f"{path_name.replace(' ', '_')}_STvTR_log2(FC)"
    
    # Initialize the new columns with NaN
    prism_metab_sig[trans_exp_column] = np.nan
    prism_metab_sig[stat_exp_column] = np.nan
    prism_metab_sig[stat_trans_column] = np.nan
    
    # Populate the new columns with values from the respective log2 fold change columns
    prism_metab_sig.loc[
        prism_metab_sig['path_name'] == path_name,
        trans_exp_column
    ] = prism_metab_sig['TRvEXP_log2(FC)']
    
    prism_metab_sig.loc[
        prism_metab_sig['path_name'] == path_name,
        stat_exp_column
    ] = prism_metab_sig['STvEXP_log2(FC)']
    
    prism_metab_sig.loc[
        prism_metab_sig['path_name'] == path_name,
        stat_trans_column
    ] = prism_metab_sig['STvTR_log2(FC)']

prism_metab_sig.to_csv('python_results/prism_metab_sig_updated.csv', index=False)

# Do the same but for non significant values
prism_metab_nonsig = cpd_metabolism_nonsig[['cpd_name_ideom', 
                                             'path_name',
                                             'TRvEXP_log2(FC)',
                                             'STvEXP_log2(FC)',
                                             'STvTR_log2(FC)']]

prism_metab_nonsig.dropna(subset=['TRvEXP_log2(FC)', 'STvEXP_log2(FC)', 'STvTR_log2(FC)'], how='all', inplace=True)

unique_path_names = prism_metab_nonsig['path_name'].unique()

for path_name in unique_path_names:
    trans_exp_column = f"{path_name.replace(' ', '_')}_TRvEXP_log2(FC)"
    stat_exp_column = f"{path_name.replace(' ', '_')}_STvEXP_log2(FC)"
    stat_trans_column = f"{path_name.replace(' ', '_')}_STvTR_log2(FC)"
    
    prism_metab_nonsig[trans_exp_column] = np.nan
    prism_metab_nonsig[stat_exp_column] = np.nan
    prism_metab_nonsig[stat_trans_column] = np.nan
    
    prism_metab_nonsig.loc[
        prism_metab_nonsig['path_name'] == path_name,
        trans_exp_column
    ] = prism_metab_nonsig['TRvEXP_log2(FC)']
    
    prism_metab_nonsig.loc[
        prism_metab_nonsig['path_name'] == path_name,
        stat_exp_column
    ] = prism_metab_nonsig['STvEXP_log2(FC)']
    
    prism_metab_nonsig.loc[
        prism_metab_nonsig['path_name'] == path_name,
        stat_trans_column
    ] = prism_metab_nonsig['STvTR_log2(FC)']

prism_metab_nonsig.to_csv('python_results/prism_metab_nonsig_updated.csv', index=False)


