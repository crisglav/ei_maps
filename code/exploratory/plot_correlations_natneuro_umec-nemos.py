# This scripts correlates individual aperiodic exponents to six neurotransmitter receptor maps.
# We perform a spatial correlations with non-parametric statistical tests using spatial nulls from Burt et al 2020
#
# Cristina Gil Ávila, C3N, 31/08/2026

import os
import warnings
import json
import nibabel as nib
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.stats import zscore
from neuromaps import stats, images
import matplotlib.pyplot as plt
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.simplefilter('ignore', FutureWarning)

# -----------------------
# Config
# -----------------------
config_file = os.path.join('..', 'config_megtusalen.json')
config = json.load(open(config_file))

# Project root (fooof files)
project_root = config['path']['project_root']
fooof_path = config['path']['fooof']

# Participants path
participants_path = config['path']['participants']

# Receptors path
receptors_path = os.path.join('..', '..', 'data', 'prepared_receptors')

# Results path
results_folder = os.path.join('..', '..', 'results','correlations')

# Figures folder
figs_folder = os.path.join('..', '..', 'figs','correlations')
os.makedirs(figs_folder, exist_ok=True)

# Parameters for statistical tests
parcellation_file = os.path.join('..', '..', 'data', 'templates', 'parcellation.nii')

# Dataset
dataset = 'UMEC'

if dataset == 'NEMOS':
    groups = ['HC', 'MCI', 'AD']
    plot_groups = True

if dataset == 'UMEC':
    groups = ['HC', 'SCD', 'MCI']
    plot_groups = True

group_colors = {
    # Glutamate
    "HC": "#43A047",
    "SCD": "#FDD835",
    "MCI": "#FB8C00",
    "AD": "#8B0000"
}


# -----------------------
# Load participants metadata
# -----------------------
participants = pd.read_excel(participants_path)

# Select participants for this dataset
participants = participants[participants['participant_id'].astype(str).str.startswith(dataset)].copy()

# Discard participants with poor model fit
participants = participants[participants['fooofok']==True].copy()
print(f'Filtering: keeping {len(participants)} {dataset} participants')

# Create dictionary
participant_info = (participants.set_index('participant_id')[['session']].to_dict('index'))

# -----------------------
# Brain mask and parcellation for spatial nulls
# -----------------------
parcellation_img = nib.load(parcellation_file)
brain_mask = parcellation_img.get_fdata() != 0

# -----------------------
# Locate apexp files
# -----------------------
apexp_files = {}

for pid, info in participant_info.items():
    session = info['session']

    apexp_folder = os.path.join(project_root, session, fooof_path)

    files = [
        os.path.join(apexp_folder, f)
        for f in os.listdir(apexp_folder)
        if f.endswith('imp.mat')
        and f.split('_')[0] == pid
    ]

    apexp_files[pid] = files[0] if files else None

# -----------------------
# Load receptors
# -----------------------
resampled_receptors = {}
for fname in os.listdir(receptors_path):
    if fname.endswith('.nii') or fname.endswith('.nii.gz'):
        name = fname.replace('.nii.gz', '').replace('.nii', '')
        path = os.path.join(receptors_path, fname)
        resampled_receptors[name] = nib.load(path)

print(f'Loaded {len(resampled_receptors)} receptors')

# Reorder receptors
receptor_order = [
    'NMDA',
    'mGluR5',
    'GABA_flumazenil',
    'GABA_a5',
    'ACh_a4b2',
    'ACh_M1'
]

resampled_receptors = {
    name: resampled_receptors[name]
    for name in receptor_order
}

# -----------------------
# Load individual apexp files
# -----------------------
# Load apexp data (1D, Nsources)
apexp_data ={}
for pid, apexp_file in apexp_files.items():
    fooofdata = sio.loadmat(apexp_file, squeeze_me=True, struct_as_record=False)
    apexp_data[pid] = fooofdata['apexp_imp']

# ------------------------
# Calculate group averages
# ------------------------
mean_apexp = {}
for group in groups:

    # Get participants belonging to the current group
    group_ids = participants.loc[participants['diagnosis'] == group, 'participant_id'].tolist()

    # Keep only participants with available apexp files
    group_ids = [pid for pid in group_ids if pid in apexp_data]

    # Stack participants (Nsources x Nparticipants)
    group_data = np.stack([apexp_data[pid] for pid in group_ids],axis=-1)

    # Average across participants
    mean_apexp[group] = np.nanmean(group_data, axis=-1)

    print(f'{group}: N = {len(group_ids)}')

# -----------------------
# Load correlations
# -----------------------
correlations = pd.read_csv(os.path.join(results_folder, f'corr_{dataset}_02102026.csv'))

# Apply FDR to pvalues
correlations['p_fdr'] = multipletests(correlations['p_value'],method='fdr_bh')[1]

# ------------------------
# Correlations
# ------------------------
fig, axes = plt.subplots(6, 3, sharex=True, figsize=(1.25*3, 7))
# Loop over receptors
for i, (receptor_name, receptor_img) in enumerate(resampled_receptors.items()):

    # Extract receptor data in the brain mask
    receptor_data = images.load_data(receptor_img)
    receptor_data_masked = receptor_data[brain_mask]

    # Flatten receptor data for visualization
    receptor_flat = receptor_data.flatten(order='F')

    for j, group in enumerate(groups):
        ax = axes[i, j]

        # --------------------
        # Scatter plot
        # --------------------
        ax.scatter(mean_apexp[group], receptor_flat,s=2,color='lightgray')
        if j==0:
            ax.set_ylabel(receptor_name, fontname='Roboto', fontsize=10)
        if i==5:
            ax.set_xlabel(group, fontname='Roboto', fontsize=10)

        # Linear model for this group
        x = sm.add_constant(pd.DataFrame({'apexp': mean_apexp[group]}))
        y = receptor_flat
        model = sm.OLS(y, x, missing='drop').fit()
        print(group)
        print(model.summary())

        xfit = np.linspace(np.nanmin(mean_apexp[group]), np.nanmax(mean_apexp[group]), 100)
        xpred = pd.DataFrame({'const': 1, 'apexp': xfit})
        yfit = model.predict(xpred)

        pval = correlations.loc[(correlations['receptor'] == receptor_name) & (correlations['group'] == group),'p_fdr'].values[0]
        corr = correlations.loc[(correlations['receptor'] == receptor_name) & (correlations['group'] == group),'correlation'].values[0]

        # Linear fit plot
        if pval<0.05:
            color = group_colors[group]
        else:
            color = 'gray'
        ax.plot(xfit, yfit, color=color,linewidth=1.5, label='_nolegend_')

        # R and pval
        if pval<0.001:
            txt = f'R = {corr:.2f}, p < 0.001'
        else:
            txt = f'R = {corr:.2f}, p = {pval:.3f}'

        ax.text(
            0.05, 0.95,
            txt,
            transform=ax.transAxes,
            ha='left',
            va='top',
            fontsize=7,
            fontname='Roboto'
        )

# Save figure
output_file = os.path.join(figs_folder, f'scatter_{dataset}_02102026.svg')
plt.savefig(output_file, dpi=300, transparent=True, bbox_inches='tight')
plt.close()
print(f'Saved figure: {output_file}')