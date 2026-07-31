import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.stats as stats
import re
from statannot import add_stat_annotation
pd.options.display.max_rows = 50

def read_files():
	cell = input("Enter cell filename/absolute location if in a different folder: ").strip()
	nuclei = input("Enter nucleus filename/absolute location if in a different folder:").strip()
	cytoplasm = input("Enter cytoplasm filename/absolute location if in a different folder:").strip()
	cells = pd.read_csv(cell)
	nucleus = pd.read_csv(nuclei)
	cyto_ = pd.read_csv(cytoplasm)
	return (cells, nucleus, cyto_)

def allchannels_df(dfs = None):
	cell = dfs[0]
	nuc = dfs[1]
	cyto = dfs[2]
	cell['Compartment'] = 'Cell'
	nuc['Compartment'] = 'Nucleus'
	cyto['Compartment'] = 'Cytoplasm'
	return (cell, nuc, cyto)


def merge_columns(cell_new_df=None, nuc_new_df=None, cyto_new_df=None):
    af647_staining = input("Has AF647 staining been done? (yes/no): ").strip().lower()
    reporter_output = input("Is reporter output (RFP) being analyzed? (yes/no): ").strip().lower()

    cell_available_cols = cell_new_df.columns.tolist()
    nuc_available_cols = nuc_new_df.columns.tolist()
    cyto_available_cols = cyto_new_df.columns.tolist()

    base_cols = ['ImageNumber', 'ObjectNumber', 'Metadata_Well', 'Parent_Nuclei', 'AreaShape_Area', 'AreaShape_FormFactor', 'AreaShape_Perimeter']
    gfp_cols = ['Intensity_IntegratedIntensity_GFP', 'Intensity_MaxIntensity_GFP', 'Intensity_MeanIntensityEdge_GFP', 'Intensity_MeanIntensity_GFP', 'Intensity_MedianIntensity_GFP', 'Correlation_Correlation_GFP_Hoechst', 'Intensity_UpperQuartileIntensity_GFP', 'Intensity_LowerQuartileIntensity_GFP']

    cell_cols_to_select = base_cols + gfp_cols
    nuc_cols_to_select = ['ImageNumber', 'ObjectNumber', 'Metadata_Well', 'AreaShape_Area', 'AreaShape_FormFactor', 'AreaShape_Perimeter'] + gfp_cols
    cyto_cols_to_select = ['ImageNumber', 'ObjectNumber', 'Metadata_Well', 'Parent_Nuclei'] + gfp_cols

    # Handle Math_CN_GFP or Math_IntensityRatio for nucleus
    if af647_staining == 'no' and reporter_output == 'no':
        if 'Math_IntensityRatio' in nuc_available_cols:
            nuc_cols_to_select.append('Math_IntensityRatio')
        elif 'Math_CN_GFP' in nuc_available_cols:
            nuc_cols_to_select.append('Math_CN_GFP')
    else:
        if 'Math_CN_GFP' in nuc_available_cols:
            nuc_cols_to_select.append('Math_CN_GFP')
        if af647_staining == 'yes' and 'Math_CN_AF647' in nuc_available_cols:
            nuc_cols_to_select.append('Math_CN_AF647')
        if reporter_output == 'yes' and 'Math_IntensityRatio' in nuc_available_cols: # Assuming 'Math_IntensityRatio' is still relevant with reporter
            nuc_cols_to_select.append('Math_IntensityRatio')

    if af647_staining == 'yes':
        af647_cell_cols = ['Intensity_IntegratedIntensity_AF647', 'Correlation_Correlation_AF647_Hoechst']
        cell_cols_to_select += af647_cell_cols
        if 'Math_CN_AF647' in cyto_available_cols:
            cyto_cols_to_select.append('Math_CN_AF647')
    if reporter_output == 'yes':
        rfp_cell_cols = ['Intensity_IntegratedIntensity_mScarlet']
        cell_cols_to_select += rfp_cell_cols
        if 'Math_CN_GFP' in cell_available_cols:
            cell_cols_to_select.append('Math_CN_GFP')
        if 'Math_CN_GFP' in cyto_available_cols:
            cyto_cols_to_select.append('Math_CN_GFP') # Assuming Math_CN_GFP might be relevant in cytoplasm with reporter

    # Filter out columns that are not available
    cell_final_cols = [col for col in cell_cols_to_select if col in cell_available_cols]
    nuc_final_cols = [col for col in nuc_cols_to_select if col in nuc_available_cols]
    cyto_final_cols = [col for col in cyto_cols_to_select if col in cyto_available_cols]

    cell_new_df = cell_new_df[cell_final_cols].copy()
    nuc_new_df = nuc_new_df[nuc_final_cols].copy()
    cyto_new_df = cyto_new_df[cyto_final_cols].copy()

    # Rename the non-identifier columns
    cell_rename_cols = [col for col in cell_final_cols if not any(identifier in col for identifier in ['ImageNumber', 'ObjectNumber', 'Metadata_Well'])]
    cell_rename_dict = {col: col + '_cell' for col in cell_rename_cols}
    cell_new_df.rename(columns=cell_rename_dict, inplace=True)

    nuc_rename_cols = [col for col in nuc_final_cols if not any(identifier in col for identifier in ['ImageNumber', 'ObjectNumber', 'Metadata_Well'])]
    nuc_rename_dict = {col: col + '_nuc' for col in nuc_rename_cols}
    nuc_new_df.rename(columns=nuc_rename_dict, inplace=True)

    cyto_rename_cols = [col for col in cyto_final_cols if not any(identifier in col for identifier in ['ImageNumber', 'ObjectNumber', 'Metadata_Well'])]
    cyto_rename_dict = {col: col + '_cyto' for col in cyto_rename_cols}
    cyto_new_df.rename(columns=cyto_rename_dict, inplace=True)

    allchannels = pd.merge(pd.merge(cell_new_df, nuc_new_df, on=['ImageNumber', 'ObjectNumber', 'Metadata_Well']), cyto_new_df, on=['ImageNumber', 'ObjectNumber', 'Metadata_Well'], how='inner')

    return allchannels, reporter_output
    



def get_valid_well_input(treatment):
    while True:
        well_input = input('Enter all wells separated by a , that correspond to treatment {}: '.format(treatment))
        #if re.match(r'^[A-H0-9 ]*$', well_input):
        if re.match(r'^[A-H](?:0[1-9]|1[0-2])(,\s*[A-H](?:0[1-9]|1[0-2]))*$',well_input):  
            return well_input
        else:
            print("Invalid input. Please enter characters from A to H, numbers 0 to 8, and , only.")



def create_treatment_column(merged_df=None,reporter_status = None):
    if merged_df is None:
        raise ValueError("Pass a DataFrame: create_treatment_column(merged_df)")

    number_constructs = int(input("How many constructs there are in this dataset/experiment (with UTD)?: "))
    list_constructs = [input(f'Enter name of construct {n}: ').strip()
                       for n in range(1, number_constructs + 1)]
    any_treatment_done = input("Has any treatment been done (yes/no)?: ").strip().lower()

    if any_treatment_done == 'yes':
        dict_treatment = {
            treatment.strip(): construct
            for construct in list_constructs
            for treatment in input(
                f'Enter all treatments separated by a , that correspond to construct {construct}: '
            ).split(',')
            if treatment.strip()
        }
    else:
        dict_treatment = {construct: construct for construct in list_constructs}

    dict_well = {}
    for treatment in dict_treatment.keys():
        well_input = get_valid_well_input(treatment)
        dict_well.update({well.strip(): treatment for well in well_input.split()})

    merged_df['Treatment'] = merged_df['Metadata_Well'].map(dict_well)

    return merged_df, list_constructs, dict_treatment, dict_well


def replicate_assignation(dict_treatment, dict_well):
    big_list = []
    for treatment, construct in dict_treatment.items():
        short_list = []
        for key, value in dict_well.items():
            if treatment == value:
                short_list.append(key)
        big_list.append(short_list)
    number_replicates = int(input("What is the maximum number of replicates per condition in this dataset/experiment?: "))
    replicate_list = []
    m = 0
    n = 1
    for number in range(number_replicates):
        replicate_list.append([value[m] for value in big_list if len(value) >= n])
        m += 1
        n += 1
    return replicate_list




def calculate_function(df, values,aggregation_func):
    melted_df = pd.melt(df.reset_index(), id_vars=['Treatment', 'Metadata_Well'], value_vars=[values])
    grouped_df = melted_df.groupby(['Metadata_Well', 'Treatment'])['value'].agg(aggregation_func).reset_index()
    for i, replicate in enumerate(replicate_list):
        grouped_df['Metadata_Well'] = grouped_df['Metadata_Well'].replace(replicate, 'Replicate_' + str(i + 1))
    pivot_df = grouped_df.pivot(columns='Metadata_Well', index='Treatment', values='value')
    pivot_df['parameter'] = ''
    pivot_df.at[pivot_df.index[0], 'parameter'] = values
    print(pivot_df)
    return pivot_df

def sort_construct(list_constructs, dict_treatment, new_df):
  constructs_sorted = {}  # Dictionary to store the resulting DataFrames
  for construct in list_constructs:
        construct_df = pd.DataFrame()  # Empty DataFrame for each construct
        for key, value in dict_treatment.items():
            if construct == value:
                filtered_df = new_df[new_df['Treatment'].str.contains(key)]
                construct_df = pd.concat([construct_df, filtered_df])
        if not construct_df.empty:
            constructs_sorted[construct] = construct_df
  return constructs_sorted


def measure_threshold_UTD(df, column1=None):
    utd = df.loc[df['Treatment'].str.contains('UTD')]
    threshold1 = (utd[column1].std() * 1) + (utd[column1].mean())
    print("Threshold of GFP mean of UTD + 1 std = ", threshold1)
    return (threshold1) 
        
def filter_quantile(df=None, column1=None, threshold1=None):
    high_quantile1 = df[column1].quantile(0.99)
    filtered_df = df.loc[(df[column1] <= high_quantile1) & (df[column1] >= threshold1)]
    return filtered_df

def filter_roundness(df= None, cell_column = None):
    cell_low_quantile = df[cell_column].quantile(0.1)
    filtered_df = df.loc[(df[cell_column] > cell_low_quantile)]
    return filtered_df

def process_filters(constructs_sorted = None, threshold_values = None, column1 = None):
    F1_GFP_dfs = []
    F2_GFP_dfs = []
    threshold1 = threshold_values
    for construct, df in constructs_sorted.items():
        F1_GFP = filter_quantile(df=df, column1= column1, threshold1=threshold1)
        F1_GFP_dfs.append(F1_GFP)
        F2_GFP = filter_roundness(df=F1_GFP, cell_column='AreaShape_FormFactor_cell')
        F2_GFP_dfs.append(F2_GFP)
    F1_GFP_df = pd.concat(F1_GFP_dfs, axis=0)
    F2_GFP_df = pd.concat(F2_GFP_dfs, axis=0)  
    return F1_GFP_df, F2_GFP_df
    
    
def plot_hist(df, column):
    ax = df.hist(column=column, bins=50)
    plt.show()

def plot_scatter(df, columnx, columny):
    ax = df.plot.scatter(x=columnx, y=columny)
    return ax
    plt.show()



def plot_violin(df, columnx, columny):
    # Clean index
    df_cleaned = df.reset_index(drop=True)

    # Sort by x category
    df_sorted = df_cleaned.sort_values(columnx)

    # Create figure
    plt.figure(figsize=(12, 6))
    ax = sns.violinplot(
        x=columnx,
        y=columny,
        data=df_sorted,
        widths=0.9,
        scale="width",
        cut=0
    )

    # Compute medians and counts
    medians = df_sorted.groupby(columnx)[columny].median()
    counts = df_sorted[columnx].value_counts().reindex(medians.index)

    # Annotate counts
    for i, (med, cnt) in enumerate(zip(medians, counts)):
        ax.text(
            i,
            med,
            f'n={cnt}',
            ha='center',
            va='bottom',
            fontsize=10,
            fontweight='semibold'
        )

    plt.tight_layout()
    plt.show()

    return ax


def plot_KDE(df, value, list_constructs, dict_treatment):
    """
    Generates KDE plots for different constructs based on treatment groups
    within a DataFrame. Handles KeyError if a treatment in dict_treatment
    is not found in the DataFrame.

    Args:
        df (pd.DataFrame): The DataFrame containing the data.
        value (str): The name of the column whose distribution to plot.
        list_constructs (list): A list of construct names.
        dict_treatment (dict): A dictionary mapping treatment labels to construct names.
    """
    # Create a copy to avoid modifying the original DataFrame and select relevant columns
    KDE_df = df[['Treatment', value]].copy()

    # Pre-group the DataFrame once for efficiency
    g = KDE_df.groupby('Treatment')

    # Iterate through all constructs
    for construct in list_constructs:
        construct_keys = [key for key, val in dict_treatment.items() if val == construct]

        # List to hold DataFrames for the current construct's treatments
        dfs_for_current_construct = []

        for key in construct_keys:
            try:
                # Get the group for the current treatment key
                dfs_for_current_construct.append(g.get_group(key))
            except KeyError:
                print(f"Warning: Treatment '{key}' defined for construct '{construct}' not found in DataFrame. Skipping this treatment for plotting.")

        # If there's data for this construct, proceed with plotting
        if dfs_for_current_construct:
            # Concatenate all treatment dataframes for the current construct
            construct_data_for_plotting = pd.concat(dfs_for_current_construct, ignore_index=True)

            if not construct_data_for_plotting.empty:
                fig, ax = plt.subplots(figsize=(10, 6)) # Get the axes object directly

                # Use seaborn's kdeplot with the 'hue' parameter for easier plotting
                # Seaborn automatically creates the legend when 'hue' is used
                sns.kdeplot(data=construct_data_for_plotting, x=value, hue='Treatment', 
                            fill=False, common_norm=False, ax=ax) # Pass the axes object

                ax.set_title(f'KDE of {value} for {construct}')
                ax.set_xlabel(value)
                ax.set_ylabel('Density')

                # Get handles and labels from the current axes
                handles, labels = ax.get_legend_handles_labels()

                # Check if there are handles and labels before trying to create a legend
                if handles and labels:
                    ax.legend(handles=handles, labels=labels, title='Treatment', loc='upper right', bbox_to_anchor=(1, 1))
                else:
                    print(f"No legend entries generated for construct '{construct}' despite data being present. This might indicate an issue with hue categories.")

                ax.grid(True, linestyle='--', alpha=0.7)
                plt.tight_layout() # Adjust layout to prevent labels/legend from being cut off
                plt.show()
            else:
                print(f"No data available to plot for construct '{construct}' after filtering for treatments.")
        else:
            print(f"No valid treatments with data found in DataFrame for construct '{construct}'.")
            
def plot_correlation_bar(df = None, column = None, treatment_column='Treatment'):
    """
    Generates a bar plot of the mean of a specified column for each treatment.

    Args:
        df (pd.DataFrame): The dataframe containing the data.
        column (str): The name of the column to plot.
        treatment_column (str, optional): The name of the treatment column.
                                           Defaults to 'Treatment'.
    """
    if treatment_column not in df.columns:
        print(f"Error: Treatment column '{treatment_column}' not found in the DataFrame.")
        return
    if column not in df.columns:
        print(f"Error: Column '{column}' not found in the DataFrame.")
        return

    mean_correlation = df.groupby(treatment_column)[column].mean().sort_values()

    plt.figure(figsize=(10, 6))
    mean_correlation.plot(kind='bar')
    plt.xlabel('Treatment')
    plt.ylabel(f'Mean {column}')
    plt.title(f'Mean {column} per Treatment')
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.show()            
    


def plot_correlation_bar_grouped_ordered(df=None, column=None, treatment_column='Treatment'):
    """
    Generates a bar plot of the mean of a specified column for each treatment,
    grouped by a prefix (e.g., 'BACH2', 'HDAC'), and then ordered by the day
    specified in the treatment column within each group.

    Args:
        df (pd.DataFrame): The dataframe containing the data.
        column (str): The name of the column to plot.
        treatment_column (str, optional): The name of the treatment column.
                                        Defaults to 'Treatment'.
    """
    if treatment_column not in df.columns:
        print(f"Error: Treatment column '{treatment_column}' not found in the DataFrame.")
        return
    if column not in df.columns:
        print(f"Error: Column '{column}' not found in the DataFrame.")
        return

    def extract_prefix(treatment):
        match = re.match(r'([A-Za-z0-9]+)_', treatment)
        if match:
            return match.group(1)
        return treatment  # Use the whole string if no prefix found

    def extract_day(treatment):
        match = re.search(r'day(\d+)', treatment, re.IGNORECASE)
        if match:
            return int(match.group(1))
        return float('inf')

    mean_correlation = df.groupby(treatment_column)[column].mean()

    sort_df = pd.DataFrame({'Treatment': mean_correlation.index, 'Mean': mean_correlation.values})
    sort_df['Prefix'] = sort_df['Treatment'].apply(extract_prefix)
    sort_df['Day'] = sort_df['Treatment'].apply(extract_day)

    # Sort first by Prefix and then by Day
    sort_df = sort_df.sort_values(by=['Prefix', 'Day'])

    plt.figure(figsize=(12, 6))  # Adjust figure size for potentially more groups
    plt.bar(sort_df['Treatment'], sort_df['Mean'])
    plt.xlabel('Treatment')
    plt.ylabel(f'Mean {column}')
    plt.title(f'Mean {column} per Treatment (Grouped by Prefix, Ordered by Day)')
    plt.xticks(sort_df['Treatment'], rotation=45, ha='right')
    plt.tight_layout()
    plt.show()

def plot_average_cell_counts_with_numbers(df):
    """
    Generates a bar plot of the average cell count for each treatment across replicates,
    displaying the average cell count values on top of the bars.

    Args:
        df (pd.DataFrame): The dataframe containing the cell counts per well and treatment.
                           It should have 'Treatment' as the index and columns for each replicate
                           (e.g., 'Replicate_1', 'Replicate_2', etc.).
    """
    replicate_columns = [col for col in df.columns if col.startswith('Replicate_')]

    if not replicate_columns:
        print("Error: No replicate columns found in the DataFrame (e.g., 'Replicate_1').")
        return

    df['Average'] = df[replicate_columns].sum(axis=1)
    average_counts = df['Average'].sort_values()
    num_treatments = len(average_counts)

    plt.figure(figsize=(max(8, num_treatments * 1.5), 6))
    bars = average_counts.plot(kind='bar', color='skyblue')
    plt.xlabel('Treatment')
    plt.ylabel('Average Cell Count')
    plt.title('Average Cell Count per Treatment (Across Replicates)')
    plt.xticks(rotation=45, ha='right')

    # Add cell numbers on top of the bars
    for bar in bars.patches:
        yval = bar.get_height()
        plt.text(bar.get_x() + bar.get_width()/2, yval, round(yval, 2), ha='center', va='bottom')

    plt.tight_layout()
    plt.show()

#Call functions
dfs = read_files()
getallchannels = allchannels_df(dfs = dfs)
merged_df,reporter_output = merge_columns(cell_new_df = getallchannels[0], nuc_new_df = getallchannels[1], cyto_new_df = getallchannels[2])
treatment_df, list_constructs, dict_treatment, dict_well = create_treatment_column(merged_df)

# 1. Initialize an empty dictionary to hold the mapping
expanded_dict_well = {}

for wells, treatment in dict_well.items():
    # 2. Split the string (e.g., "A1,A2") into a list ["A1", "A2"]
    for w in wells.split(','):
        # 3. Clean whitespace and map the well to the treatment
        expanded_dict_well[w.strip()] = treatment

# 4. Now map the column using the complete dictionary
treatment_df['Treatment'] = treatment_df['Metadata_Well'].map(expanded_dict_well)

replicate_list = replicate_assignation(dict_treatment, dict_well)
threshold_UTD = measure_threshold_UTD(df = allreps, column1='Intensity_IntegratedIntensity_rawGFP_cell')
constructs_sorted = sort_construct(list_constructs, dict_treatment, treatment_df)

treatment_df.to_csv('unfiltered.csv')

F1_GFP_df_1, F2_GFP_df_1 = process_filters(constructs_sorted = constructs_sorted,threshold_values = threshold_UTD)

GFP_Intensity = calculate_function(df=F2_GFP_df_1, values='Intensity_IntegratedIntensity_GFP_cell', aggregation_func='mean')
well_treatment_counts = F2_GFP_df_1.groupby(['Metadata_Well', 'Treatment']).size().reset_index(name='RowCount')
CN = calculate_function(df=F2_GFP_df_1, values='Math_CN_GFP_cyto', aggregation_func='mean')

Correlation = calculate_function(df=F2_GFP_df_1, values='Correlation_Correlation_GFP_Hoechst_cell', aggregation_func='mean')
#mScarlet = calculate_function(df=treatment_df, values='Intensity_IntegratedIntensity_mscarlet_cell', aggregation_func='mean')
Cells_GFP = calculate_function(df=F2_GFP_df_1, values='Intensity_IntegratedIntensity_GFP_cell', aggregation_func='size')
Stats_GFP_df = pd.concat([GFP_Intensity, Correlation, Cells_GFP,well_treatment_counts], axis=0)
print (Stats_GFP_df)
Stats_GFP_df.to_csv("Filtered_GFP_stats.csv")

plot_average_cell_counts_with_numbers(Cells_GFP)
plt.hist(['Intensity_IntegratedIntensity_GFP_cell'], bins=50, alpha=0.6)
plot_KDE(F2_GFP_df_1,'Correlation_Correlation_rawDNA_rawGFP_cell', list_constructs2, dict_combined)
plot_correlation_bar_grouped_ordered(df = F2_GFP_df_1, column = 'Correlation_Correlation_GFP_Hoechst_cell', treatment_column='Treatment')

ax = tap2.plot.bar(x='Treatment', y='Correlation_Correlation_GFP_Hoechst', color='skyblue', legend=False)
plot_correlation_bar_grouped_ordered(df = F2_GFP_df_1 , column = 'Intensity_IntegratedIntensity_mscarlet_cell', treatment_column='Treatment')

plot_correlation_bar_grouped_ordered(df = F2_GFP_df_1, column = 'Correlation_Correlation_rawDNA_rawGFP_cell', treatment_column='Treatment')

plot_violin_grouped_with_lines(allreps,'Treatment','Correlation_Correlation_GFP_Hoechst_cell',x_order=x_order)


