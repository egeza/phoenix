#!/usr/bin/env python3

import sys
import glob
import os
import pandas as pd
import fnmatch
from decimal import *
getcontext().prec = 4
import argparse
import yaml

##Makes a summary Excel file when given a series of output summary line files from PHoeNIx
##Usage: >python Phoenix_Summary_tsv_06-10-22.py -o Output_Report.tsv 
## Written by Rich Stanton (njr5@cdc.gov), updates by Jill Hagey (qpk9@cdc.gov)
# Set display options to show all rows and columns
pd.set_option('display.max_rows', None)  # Show all rows
pd.set_option('display.max_columns', None)  # Show all columns
pd.set_option('display.max_colwidth', None)  # Show all columns

#set colors for warnings so they are seen
CRED = '\033[91m'+'\nWarning: '
CYELLOW = '\033[93m'
CEND = '\033[0m'

# Function to get the script version
__version__ = "2.3.0"

def parseArgs(args=None):
    parser = argparse.ArgumentParser(description='Script to generate a PhoeNix summary excel sheet')
    parser.add_argument('-o', '--out', dest='output_file', required=True, help='output file name')
    parser.add_argument('--all_samples', dest='all_samples', action='store_true', help='Pass if running updater pipeline.')
    parser.add_argument('-b', '--busco', action='store_true', help='parameter to know if busco was run')
    parser.add_argument('--software_versions', dest='software_versions', help='This will update old files with correct PHX_Version')
    parser.add_argument("-V", "--version",  action="version", version=f"%(prog)s: {__version__}")# Add an argument to display the version
    parser.add_argument('files', nargs=argparse.REMAINDER)
    return parser.parse_args()

# Create new column based on Taxa_Source
def get_organism_value(row):
    if row['Taxa_Source'] == 'ANI_REFSEQ':
        return row['FastANI_Organism']
    elif row['Taxa_Source'] == 'Shigapass':
        return row['ShigaPass_Organism']
    else:
        return ''

# Create new column based on Taxa_Source
def get_fastani_org(row):
    print(f"Taxa_Source: {row['Taxa_Source']}")
    if row['Taxa_Source'] == 'ANI_REFSEQ':
        print(f"Final_Taxa_ID: {row['Final_Taxa_ID']}")
        return row['Final_Taxa_ID']
    else:
        return ''

def read_summary_header(path):
    """First line of a per-sample summaryline file, or None if unreadable."""
    try:
        with open(path, "r") as fh:
            line = fh.readline().rstrip("\n")
        return line if line else None
    except OSError:
        return None


def union_header(input_list_sorted):
    """Build the output header from the per-sample files themselves.

    Phoenix_summary_line.py owns the real schema: it writes a 55-column header
    when BUSCO produced output and a 53-column one when it did not, and it
    includes the Kleborate_* and SCCmec_* columns. Hardcoding a header here let
    the two drift apart -- on 2026-12-29 the gatherer wrote 43 names over 53-field
    rows, so every column from Final_Taxa_ID onward was read under the wrong name
    and nothing errored. Taking the header from the data makes that impossible,
    and keeps working if more columns are added upstream.

    BUSCO can also succeed for some isolates and fail for others in the same run,
    which gives files with different headers. The widest header wins and narrower
    rows are padded by name, so columns stay aligned either way.
    """
    headers, widest = [], None
    for path in input_list_sorted:
        h = read_summary_header(path)
        if h is None or "Final_Taxa_ID" not in h:
            continue            # old format; handled by the conversion branch
        cols = h.split("\t")
        headers.append((path, cols))
        if widest is None or len(cols) > len(widest):
            widest = cols
    if widest is None:
        return None, {}
    shapes = {len(c) for _, c in headers}
    if len(shapes) > 1:
        print(f"NOTE: per-sample summary lines have differing column counts "
              f"{sorted(shapes)}; using the widest ({len(widest)}) and padding "
              f"the rest by column name.")
    return widest, dict(headers)


def List_TSV(output_file, input_list, busco, updater, phx_version):
    try: #if there are numbers in the name then use that to sort
        print(f"Sorting input files by numeric values in their names")
        if updater == True:
            def extract_sample_id(filepath):
                filename = os.path.basename(filepath)
                if filename.endswith('_summaryline.tsv'):
                    return filename.replace("_summaryline.tsv","")  # Remove '_summaryline.tsv' suffix
                return filename
            input_list_sorted=sorted(input_list, key=extract_sample_id)
        else:
            input_list_sorted=sorted(input_list, key=lambda x: int("".join([i for i in x if i.isdigit()])))
    except: #if no numbers then use only alphabetically
        input_list_sorted=sorted(input_list)

    out_cols, per_file = union_header(input_list_sorted)

    with open(output_file, 'w') as f:
        if out_cols is not None:
            f.write('\t'.join(out_cols) + '\n')
        elif not busco: # no new-format input to take a header from
            f.write('WGS_ID\tPHX_Version\tAuto_QC_Outcome\tWarning_Count\tEstimated_Coverage\tGenome_Length\tAssembly_Ratio_(STDev)\t#_of_Scaffolds_>500bp\tN50\tL50\tLongest_Contig\tGC_%\tFinal_Taxa_ID\tTaxa_Source\tFastANI_Organism\tFastANI_%ID\tFastANI_%Coverage\tShigaPass_Organism\tECTyper_O\tECTyper_H\tECTyper_Serotype\tECTyper_QC\tSISTR_Serovar\tSISTR_O\tSISTR_H1\tSISTR_H2\tSISTR_QC\tKraken2_Trimd\tKraken2_Weighted\tMLST_Scheme_1\tMLST_1\tMLST_Scheme_2\tMLST_2\tGAMMA_Beta_Lactam_Resistance_Genes\tGAMMA_Other_AR_Genes\tAMRFinder_Point_Mutations\tHypervirulence_Genes\tPlasmid_Incompatibility_Replicons\tVirulence_Genes\tPlasmid_Abricate\tAuto_QC_Failure_Reason\n')
        else:
            f.write('WGS_ID\tPHX_Version\tAuto_QC_Outcome\tWarning_Count\tEstimated_Coverage\tGenome_Length\tAssembly_Ratio_(STDev)\t#_of_Scaffolds_>500bp\tN50\tL50\tLongest_Contig\tGC_%\tBUSCO\tBUSCO_DB\tFinal_Taxa_ID\tTaxa_Source\tFastANI_Organism\tFastANI_%ID\tFastANI_%Coverage\tShigaPass_Organism\tECTyper_O\tECTyper_H\tECTyper_Serotype\tECTyper_QC\tSISTR_Serovar\tSISTR_O\tSISTR_H1\tSISTR_H2\tSISTR_QC\tKraken2_Trimd\tKraken2_Weighted\tMLST_Scheme_1\tMLST_1\tMLST_Scheme_2\tMLST_2\tGAMMA_Beta_Lactam_Resistance_Genes\tGAMMA_Other_AR_Genes\tAMRFinder_Point_Mutations\tHypervirulence_Genes\tPlasmid_Incompatibility_Replicons\tVirulence_Genes\tPlasmid_Abricate\tAuto_QC_Failure_Reason\n')

        for file in input_list_sorted:
            with open(file, "r") as f2:
                print(f"Processing file: {file}")
                header = next(f2) # skip the first line of the samplesheet
                if "Final_Taxa_ID" not in header: # FOR BACKWARDS COMPATIBILITY
                    #print(f"Older file format detected in {file}, updating")
                    # If you have existing data
                    df = pd.read_csv(file, sep="\t")
                    df["Taxa_Confidence"] = df["Taxa_Confidence"].astype(str).str.split(' ').str[0]
                    # Rename columns
                    df = df.rename(columns={ "ID": "WGS_ID", "Species": "FastANI_Organism", "Taxa_Confidence": "FastANI_%ID", "Taxa_Coverage": "FastANI_%Coverage" })
                    #move Taxa_Source column
                    taxa_source_col = df.pop("Taxa_Source")
                    if busco and not "BUSCO" in df.columns.tolist():
                        add_index = df.columns.get_loc("GC_%") + 6
                    else:
                        add_index = df.columns.get_loc("GC_%") + 4
                    df.insert(add_index, "Taxa_Source", taxa_source_col)
                    # Insert PHX_Version as second column (index 1)
                    df.insert(1, "PHX_Version", phx_version)
                    # Move FastANI_%ID column to after Taxa_Source
                    fastani_id_col = df.pop("FastANI_%ID")
                    #taxa_source_idx = df.columns.get_loc("Taxa_Source")
                    df.insert(df.columns.get_loc("Taxa_Source") + 2, "FastANI_%ID", fastani_id_col)
                    # Insert ShigaPass_Organism column
                    df.insert(df.columns.get_loc("Taxa_Source") + 3, "ShigaPass_Organism", "")
                    # Insert ECTyper columns after ShigaPass_Organism
                    shiga_idx = df.columns.get_loc("ShigaPass_Organism")
                    df.insert(shiga_idx + 1, "ECTyper_O", "")
                    df.insert(shiga_idx + 2, "ECTyper_H", "")
                    df.insert(shiga_idx + 3, "ECTyper_Serotype", "")
                    df.insert(shiga_idx + 4, "ECTyper_QC", "")
                    df.insert(shiga_idx + 5, "SISTR_Serovar", "")
                    df.insert(shiga_idx + 6, "SISTR_O", "")
                    df.insert(shiga_idx + 7, "SISTR_H1", "")
                    df.insert(shiga_idx + 8, "SISTR_H2", "")
                    df.insert(shiga_idx + 9, "SISTR_QC", "")
                    # Insert Final_Taxa_ID column
                    df.insert(df.columns.get_loc("Taxa_Source") + 1, "Final_Taxa_ID", "")
                    # fill in Final_Taxa_ID based on Taxa_Source
                    print(df['FastANI_Organism'])
                    df['Final_Taxa_ID'] = df.apply(get_organism_value, axis=1)
                    print(f"Final_Taxa_ID: {df['Final_Taxa_ID']}")
                    # fill in FastANI_Organism based on Taxa_Source
                    df['FastANI_Organism'] = df.apply(get_fastani_org, axis=1)
                    headers = df.columns.tolist()
                    if busco and not "BUSCO" in headers:
                        headers.insert(df.columns.get_loc("GC_%") + 1, "BUSCO")
                        headers.insert(df.columns.get_loc("GC_%") + 2, "BUSCO_DB")
                    # Write the updated data
                    for _, row in df.iterrows():
                        f.write('\t'.join(str(row[col]) if col in row and pd.notna(row[col]) else '' for col in headers) + '\n')
                    continue
                else:
                    # New format. Align this file's own columns onto the output
                    # header by NAME rather than copying the row verbatim, so a
                    # file with fewer columns (BUSCO absent) cannot shift the
                    # ones that follow.
                    file_cols = header.rstrip('\n').split('\t')
                    for line in f2:
                        vals = line.rstrip('\n').split('\t')
                        if len(vals) < len(file_cols):
                            vals += [''] * (len(file_cols) - len(vals))
                        row = dict(zip(file_cols, vals))
                        f.write('\t'.join(row.get(c, '') for c in out_cols) + '\n')

def collect_files(all_samples):
    # Only per-sample summary lines — avoid picking up other staged *.tsv files
    summary_files = [f for f in glob.glob('*_summaryline.tsv') if os.path.basename(f) != 'empty_summaryline.tsv']
    if all_samples is True:
        old_summary_files = glob.glob('*/*/*_summaryline.tsv')
        old_basenames = {os.path.basename(f) for f in summary_files}
        summary_files = [f for f in old_summary_files if os.path.basename(f) not in old_basenames] + summary_files
    return summary_files

# Function to get the script version from YAML file
def get_old_version(yaml_file_path):
    """Extract version information from YAML file for cdcgov/phoenix."""
    try:
        with open(yaml_file_path, 'r') as file:
            data = yaml.safe_load(file)
        # Navigate through the YAML structure to find cdcgov/phoenix version
        if 'Workflow' in data and 'cdcgov/phoenix' in data['Workflow']:
            return data['Workflow']['cdcgov/phoenix']

        # Alternative: search through all keys in case structure varies
        for key, value in data.items():
            if isinstance(value, dict) and 'cdcgov/phoenix' in value:
                return value['cdcgov/phoenix']
    except FileNotFoundError:
        print(f"Warning: YAML file {yaml_file_path} not found, using default version")
    except yaml.YAMLError as e:
        print(f"Warning: Error parsing YAML file: {e}, using default version")
    except Exception as e:
        print(f"Warning: Unexpected error reading version: {e}, using default version")
    # Return default version if file not found or parsing fails
    return ""

def main():
    args = parseArgs()
    summary_files = collect_files(args.all_samples)
    #if args.all_samples:
    #    phx_version = get_old_version(args.software_versions)
    List_TSV(args.output_file, summary_files, args.busco, args.all_samples, args.software_versions)

if __name__ == '__main__':
    main()