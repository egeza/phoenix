#!/usr/bin/env python3

import pandas as pd
import numpy as np
import re
import os

def try_paths(*paths):
    """Return the first existing path; if none exist, return the first candidate for error reporting."""
    candidates = [p for p in paths if p]
    for path in candidates:
        if os.path.exists(path):
            return path
    return candidates[0] if candidates else ""

##################################  Centar functions   #########################################
def transform_value(value):
    # Split the value into components
    if (isinstance(value, float) and np.isnan(value)):
        return ""
    elif value != "NA|NA|NA" and value != "[NA|NA|NA]":
        parts = value.split('|')
        if len(parts) == 3:
            # Reorder and format the components into the desired format
            nuc_identity = parts[0][:-2].replace("[","")   # Extract the number from '98NT'
            aa_identity = parts[1][:-2]   # Extract the number from '98AA'
            coverage = parts[2].replace("COV]","")           # Extract the coverage number
            # Format the new string
            return f'[{nuc_identity}NT/{aa_identity}AA/{coverage}]G'
        elif len(parts) == 2:
            # Reorder and format the components into the desired format
            nuc_identity = parts[0][:-2].replace("[","")   # Extract the number from '98NT'
            coverage = parts[1].replace("COV[]","")           # Extract the coverage number
            # Format the new string
            return f'[{nuc_identity}NT/{coverage}]G'
    else:
        return ""
    return value

# Custom function to handle nulls better
def safe_str_convert(x):
    return str(x) if pd.notna(x) and x != '' else x

def print_df(df_toprint, label, all):
    pd.set_option('display.max_rows', 200)
    pd.set_option('display.max_columns', 500)
    pd.set_option('display.width', 1000)
    print(label+"  ------------------------------------------------------")
    for col in df_toprint.columns.tolist():
        print(col)
#    print("Columns:", df_toprint.columns)
    if all == True:
        with pd.option_context('display.max_rows', None, 'display.max_columns', None, 'display.width', 1000, 'display.colheader_justify', 'center', 'display.precision', 2, 'display.max_colwidth', 100):  # more options can be specified also
            print(df_toprint)

# ******Note: this function is called in GRiPHin.py any changes to it need to be tested in -entry CDC_PHOENIX and PHOENIX******
def clean_and_format_centar_dfs(centar_df):
    '''If Centar was run get info to add to the dataframe.'''
    cols_to_transform = [x for x in centar_df.columns if '[%Nuc_Identity' in x ]
    for col in cols_to_transform:
        centar_df[col] = centar_df[col].apply(transform_value)
    #drop presence/absence columns
    columns_to_drop = [col for col in centar_df.columns if 'presence'  in col ]
    clean_centar_df = centar_df.drop(columns=columns_to_drop)
    # Remove the substring from all column headers
    clean_centar_df.rename(columns=lambda x: re.sub(r'\[%Nuc_Identity \| %AA_Identity \| %Coverage\]', '', x).strip(), inplace=True)
    clean_centar_df.rename(columns=lambda x: re.sub(r'\[%Nuc_Identity \| %Coverage\]', '', x).strip(), inplace=True)
    clean_centar_df.rename(columns=lambda x: re.sub(r'Diffbase_', '', x).strip(), inplace=True)
    clean_centar_df['CEMB RT Crosswalk'] = clean_centar_df['CEMB RT Crosswalk'].astype(str).replace('NaN', '') # Ensure leading zeroes are kept before it makes it to writing excel file
#    print_df(clean_centar_df, "Cleaned Centar DF", True)
#    print(clean_centar_df['CEMB RT Crosswalk'].values)
    #Replace empty strings with NaN and drop columns that are completely blank. ## .infer_objects(copy=False) ensures pandas infers correct types without creating a copy (retains legacy behavior)
    clean_centar_df = clean_centar_df.replace('', np.nan).infer_objects(copy=False).dropna(axis=1, how='all')
    #separate dataframes
    RB_type = [ "CEMB RT Crosswalk", "Inferred RT", "Probability", "ML Note", "Plasmid Info" ]
    RB_type_col = [col for col in clean_centar_df.columns if any(substring in col for substring in RB_type) ]
    RB_type_len = len(RB_type_col)
    A_B_Tox = [ "Toxinotype", "Toxin-A_sub-type", "tcdA", "Toxin-B_sub-type", "tcdB"]
    A_B_Tox_col = [col for col in clean_centar_df.columns if any(substring in col for substring in A_B_Tox) ]
    A_B_Tox_len = len(A_B_Tox_col)
    other_Tox = [ "tcdC", "tcdR", "tcdE", "cdtA", "cdtB", "cdtR", "cdtAB1", "cdtAB2", "cdt_NonTox", "PaLoc" ]
    other_Tox_col = [col for col in clean_centar_df.columns if any(substring in col for substring in other_Tox) ]
    other_Tox_len = len(other_Tox_col)
    mutants = [ 'gyr','dac','feo','fur','gdp','gly','hem','hsm','Isc','mur', 'mur','nifJ','PNim','rpo','sda','thi','Van','mutations' ]
    mutations_col = [col for col in clean_centar_df.columns if any(substring in col for substring in mutants) ]
    # List of mutation names to remove
    mutations_to_remove = ['tcdC other mutations', 'cdtR other mutations', 'PaLoc_NonTox other mutations']
    # Remove each mutation name if it exists in mutations_col
    mutations_col = [mutation for mutation in mutations_col if mutation not in mutations_to_remove]
    mutant_len = len(mutations_col)
    #if "MLST Clade" in clean_centar_df.columns:
    existing_columns_in_order = ["MLST Clade"] + A_B_Tox_col + other_Tox_col + mutations_col + RB_type_col
    #else:
    #   existing_columns_in_order = A_B_Tox_col + other_Tox_col + mutations_col + RB_type_col 
    #if clean_centar_df.empty or clean_centar_df.columns.tolist() == ["WGS_ID"]: #for cases where centar wasn't run for that sample - not c. diff or a qc failure sample
    #    clean_centar_df = pd.DataFrame(columns = existing_columns_in_order) # Assign the headers to the DataFrame
    ordered_centar_df = clean_centar_df[existing_columns_in_order]
    return ordered_centar_df, A_B_Tox_len, other_Tox_len, mutant_len, RB_type_len

def create_centar_combined_df(directory1, sample_name, directory2):
    '''If Centar was run get info to add to the dataframe.'''
    # Filtering rows where Final_Taxa_ID contains 'shigella' or 'e.coli'
    # if there is a trailing / remove it
    directory1 = directory1.rstrip('/')
    # create file names
    print(directory1 + "/" + sample_name + "_centar_output.tsv")
    print(directory2 + "/" + sample_name + "/CENTAR/" + sample_name + "_centar_output.tsv")
    centar_summary = try_paths( directory1 + "/" + sample_name + "_centar_output.tsv", directory2 + "/" + sample_name + "/CENTAR/" + sample_name + "_centar_output.tsv" )
    print(centar_summary)
    #clean up the dataframe
    try: # handling for samples that failed and didn't get centar files created
#        centar_df = pd.read_csv(centar_summary, sep='\t', header=0)
        centar_df = pd.read_csv(centar_summary, sep='\t', header=0,
                converters={'CEMB RT Crosswalk': safe_str_convert})
        centar_df["WGS_ID"] = sample_name
#        print_df(centar_df, "Centar DF for " + sample_name, True)
    except FileNotFoundError:
        try: #retry looking at a different location
            centar_summary = "./" + sample_name + "_centar_output.tsv"
#            centar_df = pd.read_csv(centar_summary, sep='\t', header=0)
            centar_df = pd.read_csv(centar_summary, sep='\t', header=0,
                converters={'CEMB RT Crosswalk': safe_str_convert})
            centar_df["WGS_ID"] = sample_name
        except FileNotFoundError: 
            print("Warning: " + sample_name + "_centar_output.tsv file not found")
            # Add a row to the DataFrame with the WGS_ID column set to sample_name
            centar_df = pd.DataFrame({"WGS_ID": [sample_name]})
    # make NOT_FOUND and - to blank to keep inline with the AR/PF/HV calls.
    #if 'ML Note' in centar_df.columns:
    #    centar_df.replace("NOT_FOUND", "", inplace=True)
        #centar_df['column_name'] = centar_df['column_name'].str.replace("NOT_FOUND", "")
        #print(centar_df.columns)
        #print(centar_df)
        # Want to keep the dashes in the ML_Notes section so, temporarily replace them with double dashes
    #    centar_df.loc[centar_df['ML Note'] == '-', 'ML Note'] = '--'
    #    centar_df.replace("-", "", inplace=True)
        # Changiong back the double dashes to single dashes in the ML_Notes section
    #    centar_df.loc[centar_df['ML Note'] == '--', 'ML Note'] = '-'
    return centar_df

######################################## ShigaPass functions ##############################################
def create_shiga_df(directory1, sample_name, shiga_df, taxa, directory2):
    '''If Shigapass was run get info to add to the dataframe.'''
    # if there is a trailing / remove it
    directory1   = directory1.rstrip('/')
    if "Escherichia" in taxa or "Shigella" in taxa:
        # create file names
        shiga_summary = try_paths( directory1 + "/" + sample_name + "_ShigaPass_summary.csv", directory2 + "/" + sample_name + "/ANI/" + sample_name + "_ShigaPass_summary.csv" )
        # Create a dictionary to store row information
        row_data = { "WGS_ID": sample_name, "ShigaPass_Organism": ""}
        try:
            with open(shiga_summary) as shiga_file:
                for line in shiga_file.readlines()[1:]:  # Skip the first line
                    if line.split(";")[9] == 'Not Shigella/EIEC\n':
                        row_data["ShigaPass_Organism"] = "Not Shigella/EIEC"
                    else:
                        row_data["ShigaPass_Organism"] = line.split(";")[7]
                    # Convert the row data into a DataFrame and concatenate with the main DataFrame
                    shiga_df = pd.concat([shiga_df, pd.DataFrame([row_data])], ignore_index=True)
                        # Define the mapping of short strings to longer strings
            #for marker, sp in [("SS", "Shigella sonnei"), ("SF", "Shigella flexneri"), ("SB", "Shigella boydii"), ("SD", "Shigella dysenteriae")]:
            #    if marker in shiga_df['ShigaPass_Organism']:
            #        shiga_df['ShigaPass_Organism'] = sp           
            # Define the mapping of short strings to longer strings
            mapping_dict = { r'^SB\w*': 'Shigella boydii', r'^SD\w*': 'Shigella dysenteriae', r'^SS\w*': 'Shigella sonnei', r'^SF\w*': 'Shigella flexneri' }
            # Apply the mapping using map()
            shiga_df['ShigaPass_Organism'] = shiga_df['ShigaPass_Organism'].replace(mapping_dict, regex=True)
        except FileNotFoundError: 
            print("Warning: ShigaPass file for " + sample_name + " not found")
            # Add a row to the DataFrame with the WGS_ID column set to sample_name
            new_row = pd.DataFrame({"WGS_ID": [sample_name], "ShigaPass_Organism": [""]})
            shiga_df = pd.concat([shiga_df, new_row], ignore_index=True)
    else:
        # Add a row to the DataFrame with the WGS_ID column set to sample_name
        new_row = pd.DataFrame({"WGS_ID": [sample_name], "ShigaPass_Organism": [""]})
        shiga_df = pd.concat([shiga_df, new_row], ignore_index=True)
    return shiga_df

######################################## ECTyper functions ##############################################
def create_ectyper_df(directory1, sample_name, ectyper_df, taxa, directory2):
    '''If ECTyper was run for Escherichia, pull O/H/Serotype/QC into the dataframe.'''
    import csv
    directory1 = directory1.rstrip('/')
    directory2 = directory2.rstrip('/')
    row_data = {
        "WGS_ID": sample_name,
        "ECTyper_O": "",
        "ECTyper_H": "",
        "ECTyper_Serotype": "",
        "ECTyper_QC": "",
    }
    if "Escherichia" in str(taxa):
        # directory1 = staged GRiPHin/<sample>/; directory2 is usually outdir/<sample>
        # also try outdir/<sample>/<sample>/... for samplesheet layouts where directory2 is the project root
        ectyper_summary = try_paths(
            directory1 + "/" + sample_name + ".ectyper.tsv",
            directory2 + "/ectyper/" + sample_name + ".ectyper.tsv",
            directory2 + "/" + sample_name + "/ectyper/" + sample_name + ".ectyper.tsv",
        )
        try:
            with open(ectyper_summary, newline='') as ectyper_file:
                reader = csv.DictReader(ectyper_file, delimiter='\t')
                row = next(reader, None)
                if row:
                    row_data["ECTyper_O"] = row.get('O-type') or row.get('O_type') or ''
                    row_data["ECTyper_H"] = row.get('H-type') or row.get('H_type') or ''
                    row_data["ECTyper_Serotype"] = row.get('Serotype') or ''
                    row_data["ECTyper_QC"] = row.get('QC') or ''
        except FileNotFoundError:
            print("Warning: ECTyper file for " + sample_name + " not found")
    ectyper_df = pd.concat([ectyper_df, pd.DataFrame([row_data])], ignore_index=True)
    return ectyper_df

def merge_ectyper_df(ectyper_df, phx_df):
    '''Merge ECTyper columns into the GRiPHin dataframe after ShigaPass_Organism when present.'''
    if ectyper_df is None or ectyper_df.empty:
        return phx_df
    # Drop empty placeholder columns so merge does not create _x/_y suffixes
    new_cols = ['ECTyper_O', 'ECTyper_H', 'ECTyper_Serotype', 'ECTyper_QC']
    phx_df = phx_df.drop(columns=[c for c in new_cols if c in phx_df.columns], errors='ignore')
    merged_df = pd.merge(phx_df, ectyper_df, on='WGS_ID', how='left')
    if 'ShigaPass_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ShigaPass_Organism") + 1
    elif 'FastANI_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("FastANI_Organism")
    else:
        return merged_df
    columns = list(merged_df.columns)
    columns_reordered = (
        columns[:insert_position] +
        [c for c in new_cols if c in columns] +
        [col for col in columns if col not in new_cols and col not in columns[:insert_position]]
    )
    return merged_df[columns_reordered]

######################################## SISTR functions ##############################################
def create_sistr_df(directory1, sample_name, sistr_df, taxa, directory2):
    '''If SISTR was run for Salmonella, pull serovar/O/H1/H2/QC into the dataframe.'''
    import csv
    directory1 = directory1.rstrip('/')
    directory2 = directory2.rstrip('/')
    row_data = {
        "WGS_ID": sample_name,
        "SISTR_Serovar": "",
        "SISTR_O": "",
        "SISTR_H1": "",
        "SISTR_H2": "",
        "SISTR_QC": "",
    }
    if "Salmonella" in str(taxa):
        sistr_summary = try_paths(
            directory1 + "/" + sample_name + ".sistr.csv",
            directory2 + "/sistr/" + sample_name + ".sistr.csv",
            directory2 + "/" + sample_name + "/sistr/" + sample_name + ".sistr.csv",
        )
        try:
            with open(sistr_summary, newline='') as sistr_file:
                reader = csv.DictReader(sistr_file)
                row = next(reader, None)
                if row:
                    row_data["SISTR_Serovar"] = row.get('serovar', '') or ''
                    row_data["SISTR_O"] = row.get('o_antigen', '') or ''
                    row_data["SISTR_H1"] = row.get('h1', '') or ''
                    row_data["SISTR_H2"] = row.get('h2', '') or ''
                    row_data["SISTR_QC"] = row.get('qc_status', '') or ''
        except FileNotFoundError:
            print("Warning: SISTR file for " + sample_name + " not found")
    sistr_df = pd.concat([sistr_df, pd.DataFrame([row_data])], ignore_index=True)
    return sistr_df

def merge_sistr_df(sistr_df, phx_df):
    '''Merge SISTR columns into the GRiPHin dataframe after ECTyper columns when present.'''
    if sistr_df is None or sistr_df.empty:
        return phx_df
    new_cols = ['SISTR_Serovar', 'SISTR_O', 'SISTR_H1', 'SISTR_H2', 'SISTR_QC']
    phx_df = phx_df.drop(columns=[c for c in new_cols if c in phx_df.columns], errors='ignore')
    merged_df = pd.merge(phx_df, sistr_df, on='WGS_ID', how='left')
    if 'ECTyper_QC' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ECTyper_QC") + 1
    elif 'ShigaPass_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ShigaPass_Organism") + 1
    elif 'FastANI_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("FastANI_Organism")
    else:
        return merged_df
    columns = list(merged_df.columns)
    columns_reordered = (
        columns[:insert_position] +
        [c for c in new_cols if c in columns] +
        [col for col in columns if col not in new_cols and col not in columns[:insert_position]]
    )
    return merged_df[columns_reordered]

######################################## Kleborate functions ##############################################
def create_kleborate_df(directory1, sample_name, kleborate_df, taxa, directory2):
    '''If Kleborate was run for Klebsiella, pull species/ST/virulence & resistance scores/K & O loci into the dataframe.'''
    import csv
    directory1 = directory1.rstrip('/')
    directory2 = directory2.rstrip('/')
    row_data = {
        "WGS_ID": sample_name,
        "Kleborate_Species": "",
        "Kleborate_ST": "",
        "Kleborate_Virulence_Score": "",
        "Kleborate_Resistance_Score": "",
        "Kleborate_K_Locus": "",
        "Kleborate_K_Type": "",
        "Kleborate_O_Locus": "",
        "Kleborate_O_Type": "",
    }
    if "Klebsiella" in str(taxa):
        # directory1 = staged GRiPHin/<sample>/; directory2 is usually outdir/<sample>
        # also try outdir/<sample>/<sample>/... for samplesheet layouts where directory2 is the project root
        kleborate_summary = try_paths(
            directory1 + "/" + sample_name + ".kleborate.tsv",
            directory2 + "/kleborate/" + sample_name + ".kleborate.tsv",
            directory2 + "/" + sample_name + "/kleborate/" + sample_name + ".kleborate.tsv",
        )
        try:
            with open(kleborate_summary, newline='') as kleborate_file:
                reader = csv.DictReader(kleborate_file, delimiter='\t')
                row = next(reader, None)
                if row:
                    row_data["Kleborate_Species"] = row.get('species') or ''
                    row_data["Kleborate_ST"] = row.get('ST') or ''
                    row_data["Kleborate_Virulence_Score"] = row.get('virulence_score') or ''
                    row_data["Kleborate_Resistance_Score"] = row.get('resistance_score') or ''
                    row_data["Kleborate_K_Locus"] = row.get('K_locus') or ''
                    row_data["Kleborate_K_Type"] = row.get('K_type') or ''
                    row_data["Kleborate_O_Locus"] = row.get('O_locus') or ''
                    row_data["Kleborate_O_Type"] = row.get('O_type') or ''
        except FileNotFoundError:
            print("Warning: Kleborate file for " + sample_name + " not found")
    kleborate_df = pd.concat([kleborate_df, pd.DataFrame([row_data])], ignore_index=True)
    return kleborate_df

def merge_kleborate_df(kleborate_df, phx_df):
    '''Merge Kleborate columns into the GRiPHin dataframe after SISTR/ECTyper/ShigaPass columns when present.'''
    if kleborate_df is None or kleborate_df.empty:
        return phx_df
    new_cols = ['Kleborate_Species', 'Kleborate_ST', 'Kleborate_Virulence_Score', 'Kleborate_Resistance_Score',
                'Kleborate_K_Locus', 'Kleborate_K_Type', 'Kleborate_O_Locus', 'Kleborate_O_Type']
    phx_df = phx_df.drop(columns=[c for c in new_cols if c in phx_df.columns], errors='ignore')
    merged_df = pd.merge(phx_df, kleborate_df, on='WGS_ID', how='left')
    if 'SISTR_QC' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("SISTR_QC") + 1
    elif 'ECTyper_QC' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ECTyper_QC") + 1
    elif 'ShigaPass_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ShigaPass_Organism") + 1
    elif 'FastANI_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("FastANI_Organism")
    else:
        return merged_df
    columns = list(merged_df.columns)
    columns_reordered = (
        columns[:insert_position] +
        [c for c in new_cols if c in columns] +
        [col for col in columns if col not in new_cols and col not in columns[:insert_position]]
    )
    return merged_df[columns_reordered]

######################################## SCCmec functions ##############################################
def create_sccmec_df(directory1, sample_name, sccmec_df, taxa, directory2):
    '''If sccmec was run for a Staphylococcus sample, pull SCCmec type/subtype/mecA/coverage into the dataframe.'''
    import csv
    directory1 = directory1.rstrip('/')
    directory2 = directory2.rstrip('/')
    row_data = {
        "WGS_ID": sample_name,
        "SCCmec_Type": "",
        "SCCmec_Subtype": "",
        "SCCmec_mecA": "",
        "SCCmec_Coverage": "",
    }
    if "Staphylococcus" in str(taxa):
        sccmec_summary = try_paths(
            directory1 + "/" + sample_name + ".sccmec.tsv",
            directory2 + "/sccmec/" + sample_name + ".sccmec.tsv",
            directory2 + "/" + sample_name + "/sccmec/" + sample_name + ".sccmec.tsv",
        )
        try:
            with open(sccmec_summary, newline='') as sccmec_file:
                reader = csv.DictReader(sccmec_file, delimiter='\t')
                row = next(reader, None)
                if row:
                    row_data["SCCmec_Type"] = row.get('type') or ''
                    row_data["SCCmec_Subtype"] = row.get('subtype') or ''
                    row_data["SCCmec_mecA"] = row.get('mecA') or ''
                    row_data["SCCmec_Coverage"] = row.get('coverage') or ''
        except FileNotFoundError:
            print("Warning: sccmec file for " + sample_name + " not found")
    sccmec_df = pd.concat([sccmec_df, pd.DataFrame([row_data])], ignore_index=True)
    return sccmec_df

def merge_sccmec_df(sccmec_df, phx_df):
    '''Merge SCCmec columns into the GRiPHin dataframe after Kleborate/SISTR/ECTyper/ShigaPass columns when present.'''
    if sccmec_df is None or sccmec_df.empty:
        return phx_df
    new_cols = ['SCCmec_Type', 'SCCmec_Subtype', 'SCCmec_mecA', 'SCCmec_Coverage']
    phx_df = phx_df.drop(columns=[c for c in new_cols if c in phx_df.columns], errors='ignore')
    merged_df = pd.merge(phx_df, sccmec_df, on='WGS_ID', how='left')
    if 'Kleborate_O_Type' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("Kleborate_O_Type") + 1
    elif 'SISTR_QC' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("SISTR_QC") + 1
    elif 'ECTyper_QC' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ECTyper_QC") + 1
    elif 'ShigaPass_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("ShigaPass_Organism") + 1
    elif 'FastANI_Organism' in merged_df.columns:
        insert_position = merged_df.columns.get_loc("FastANI_Organism")
    else:
        return merged_df
    columns = list(merged_df.columns)
    columns_reordered = (
        columns[:insert_position] +
        [c for c in new_cols if c in columns] +
        [col for col in columns if col not in new_cols and col not in columns[:insert_position]]
    )
    return merged_df[columns_reordered]

def double_check_taxa_id(shiga_df, phx_df):
    # Merge the DataFrames on 'WGS_ID'
    merged_df = pd.merge(phx_df, shiga_df, on='WGS_ID', how='left')
    # Identify the position of the insertion point
    insert_position = merged_df.columns.get_loc("FastANI_Organism")
    # Reorder the columns: place the new columns at the desired position
    columns = list(merged_df.columns)
    # Reorder columns to insert the new columns between 'Column_A' and 'Column_B'
    new_columns = ['ShigaPass_Organism']
    # Reorder columns: place the new columns between 'Column_A' and 'Column_B'
    columns_reordered = (
        columns[:insert_position] +  # Columns before the insertion point
        new_columns +                # New columns to be inserted
        [col for col in columns if col not in new_columns and col not in columns[:insert_position]]) # Remaining columns
    # Reorder the merged DataFrame columns
    merged_df = merged_df[columns_reordered]
    # Apply the custom function to fill the Taxa_ID column
    merged_df['Final_Taxa_ID'] = merged_df.apply(fill_taxa_id, axis=1)
    return merged_df

# Define the custom function to update the Taxa_ID based on conditions
def fill_taxa_id(row):
    if row['Taxa_Source'] == 'ANI_REFSEQ':
        return row['FastANI_Organism']
    elif row['Taxa_Source'] == 'kraken2_wtasmbld':
        genus = row['Kraken_ID_WtAssembly_%'].split(" ")[0]
        species = row['Kraken_ID_WtAssembly_%'].split(" ")[2]
        return genus + " " + species
    elif row['Taxa_Source'] == 'kraken2_trimmed':
        genus = row['Kraken_ID_Raw_Reads_%'].split(" ")[0]
        species = row['Kraken_ID_Raw_Reads_%'].split(" ")[2]
        return genus + " " + species
    elif row['Taxa_Source'] == 'ShigaPass':
        return row['ShigaPass_Organism']
    else:
        return 'Unknown'  # Default case if no condition matches

#def main():
#    directory = "/scicomp/groups/OID/NCEZID/DHQP/CEMB/Jill_DIR/PHX_v2/v2.2.0-dev/centar/cdc_centar_newer"
#    sample_names = [ "2022GL-00907", "2022GL-00947", "2022GL-01162" ]
#    centar_dfs = []
#    for sample_name in sample_names:
#        centar_df = create_centar_combined_df(directory, sample_name)
#        centar_dfs.append(centar_df)
#    full_centar_df = pd.concat(centar_dfs, ignore_index=True)
#    ordered_centar_df = clean_and_format_centar_dfs(full_centar_df)
