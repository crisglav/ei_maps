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
from neuromaps import stats, images, nulls
import matplotlib.pyplot as plt
import statsmodels.api as sm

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
results_path = os.path.join('..', '..', 'results')
os.makedirs(results_path, exist_ok=True)

# Figures folder
results_folder = os.path.join('..', '..', 'results','correlations')
os.makedirs(results_folder, exist_ok=True)

# Parameters for statistical tests
parcellation_file = os.path.join('..', '..', 'data', 'templates', 'parcellation.nii')
n_perm = 1000
n_proc = 12
seed = 1234

# Dataset
dataset = 'UMEC'

if dataset == 'NEMOS':
    groups = ['HC', 'MCI', 'AD']
    plot_groups = True

if dataset == 'UMEC':
    groups = ['HC', 'SCD', 'MCI']
    plot_groups = True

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
# Load individual apexp files and average across diagnostic groups
# -----------------------
# Load apexp data (1D, Nsources)
apexp_data ={}
for pid, apexp_file in apexp_files.items():
    fooofdata = sio.loadmat(apexp_file, squeeze_me=True, struct_as_record=False)
    apexp_data[pid] = fooofdata['apexp_imp']



# Calculate group averages
zdata3d = {}

for group in groups:

    # Get participants belonging to the current group
    group_ids = participants.loc[participants['diagnosis'] == group, 'participant_id'].tolist()

    # Keep only participants with available apexp files
    group_ids = [pid for pid in group_ids if pid in apexp_data]

    # Stack participants (Nsources x Nparticipants)
    group_data = np.stack([apexp_data[pid] for pid in group_ids],axis=-1)

    # Average across participants
    mean_apexp = np.nanmean(group_data, axis=-1)

    # Z-score averaged aperiodic exponent
    zdata = zscore(mean_apexp, nan_policy='omit')

    # Reshape into 3D grid (x, y, z), Fortran order
    zdata3d[group] = zdata.reshape(np.shape(brain_mask), order='F')

    print(f'{group}: N = {len(group_ids)}')


# ------------------------
# Correlations
# ------------------------
results_df = pd.DataFrame(columns=['receptor', 'group', 'correlation', 'p_value'])

# Loop over receptors
for receptor_name, receptor_img in resampled_receptors.items():

    # Extract receptor data in the brain mask
    receptor_data = images.load_data(receptor_img)
    receptor_data_masked = receptor_data[brain_mask]

    # Create a spatial null for this receptor
    print(f'\nComputing nulls for receptor: {receptor_name}')
    nulls_flat = nulls.burt2020(receptor_data_masked, atlas='mni152', density='2mm', parcellation=parcellation_img,
        n_perm=n_perm, n_proc=n_proc, seed=seed)

    # Embed spatial nulls into the 3D source grid
    nulls_4d = np.zeros(brain_mask.shape + (n_perm,), dtype=nulls_flat.dtype)
    nulls_4d[brain_mask, :] = nulls_flat

    for group in groups:

        # Spatial correlation with statistical test
        corr, pval = stats.compare_images(receptor_img, zdata3d[group], nulls=nulls_4d)

        # Store results
        results_df.loc[len(results_df)] = [receptor_name, group, corr, pval]


# Save to CSV
results_df.to_csv(os.path.join(results_folder, f'corr_{dataset}_02102026.csv'), index=False)
