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
from statsmodels.stats.multitest import multipletests

warnings.simplefilter('ignore', FutureWarning)

# -----------------------
# Config
# -----------------------
config_file = os.path.join('..', 'config_megtusalen.json')
config = json.load(open(config_file))

# Receptors path
receptors = ['NMDA', 'mGluR5', 'GABA_flumazenil', 'GABA_a5', 'ACh_a4b2', 'ACh_M1']
receptors_path = os.path.join('..', '..', 'data', 'prepared_receptors')

# Results and nulls path
results_path = os.path.join('..', '..', 'results','correlations')
os.makedirs(results_path, exist_ok=True)
nulls_path = os.path.join('..', '..', 'results', 'nulls')
os.makedirs(nulls_path, exist_ok=True)

# Parcellation file
parcellation_file = os.path.join('..', '..', 'data', 'templates', 'parcellation_c_cortical.nii')

# Parameters for nulls
n_perm = 1000
n_proc = 12
seed = 1234

# Dataset
dataset = 'UMEC'

# -----------------------
# Load participants metadata
# -----------------------
participants = pd.read_excel(config['path']['participants'])
participants = participants[participants['participant_id'].astype(str).str.startswith(dataset)].copy()
participants = participants[participants['fooofok']==True].copy()
print(f'Filtering: keeping {len(participants)} {dataset} participants')

# -----------------------
# Brain mask and parcellation for spatial nulls
# -----------------------
parcellation_img = nib.load(parcellation_file)
par = nib.load(parcellation_file).get_fdata()
mask = par != 0
n_par = int(mask.sum())

# -----------------------
# Load aperiodic exponent for each participant of the dataset
# -----------------------
def apexp_vector(filepath):
    """Imputed apexp of one recording as a vector in parcel order."""
    apexp = np.asarray(sio.loadmat(filepath, squeeze_me=True)['apexp_imp'], dtype=float)
    assert apexp.size == par.size, f'{filepath}: apexp has {apexp.size} positions, grid has {par.size}'
    vec = apexp.reshape(par.shape, order='F')[mask]          # grid (Fortran) -> 3D -> parcel order
    assert np.isfinite(vec).all(), f'{filepath}: missing apexp values at cortical positions'
    return vec

apexp_files = {}

for session in participants['session'].unique():
    folder = os.path.join(config['path']['project_root'], session, config['path']['fooof'])
    for f in sorted(os.listdir(folder)):
        if f.endswith('_imp.mat'):
            key = (f.split('_')[0], session)
            assert key not in apexp_files, f'More than one imputed file for {key}'
            apexp_files[key] = os.path.join(folder, f)

keys = list(zip(participants['participant_id'].astype(str), participants['session'].astype(str)))
has_file = np.array([k in apexp_files for k in keys])
if (~has_file).any():
    print(f'WARNING: {(~has_file).sum()} participants without an imputed apexp file are left out:',
          [k[0] for k, h in zip(keys, has_file) if not h])
participants = participants[has_file].reset_index(drop=True)
keys = [k for k, h in zip(keys, has_file) if h]

apexp = np.column_stack([apexp_vector(apexp_files[k]) for k in keys])   # (n_par, n_participants)

# Z-score apexp
apexp_z = zscore(apexp, axis=0, nan_policy='omit')

# Average aperiodic exponent accross the whole dataset
mean_apexp = apexp.mean(axis=1)
mean_apexp_z = zscore(mean_apexp, axis=0, nan_policy='omit')

# -----------------------
# Load receptors
# -----------------------
receptor_vecs = {}
for rec in receptors:
    matches = [f for f in os.listdir(receptors_path) if f in (f'{rec}.nii', f'{rec}.nii.gz')]
    assert len(matches) == 1, f'Receptor file for {rec}: found {matches}'
    receptor_data = nib.load(os.path.join(receptors_path, matches[0])).get_fdata()
    vec = receptor_data[mask]
    assert np.isfinite(vec).all(), f'{rec} has missing values at cortical positions'
    receptor_vecs[rec] = vec

print(f'Loaded {len(receptor_vecs)} receptors')

# ------------------------
# Correlations
# ------------------------
subject_rows = [{'participant_id': k[0], 'session': k[1]} for k in keys]
group_rows = []

# Loop over receptors
for rec_name, rec_data in receptor_vecs.items():

    # Create a spatial null for this receptor and save to disk
    nulls_file = os.path.join(nulls_path, f'{rec_name}_burt2020_{n_perm}perm_seed{seed}.npy')
    if os.path.exists(nulls_file):
        rec_nulls = np.load(nulls_file)
        print(f'{rec_name}: loaded nulls from {nulls_file}')
    else:
        print(f'{rec_name}: computing {n_perm} nulls...')
        rec_nulls = nulls.burt2020(rec_data, atlas='mni152', density='2mm', parcellation=parcellation_img,
                                   n_perm=n_perm, n_proc=n_proc, seed=seed)
        np.save(nulls_file, rec_nulls)
    assert rec_nulls.shape == (n_par, n_perm), f'{rec_name}: nulls have shape {rec_nulls.shape}'

    # Loop over participants
    for j, row in enumerate(subject_rows):
        r, p = stats.compare_images(rec_data, apexp_z[:, j], nulls=rec_nulls)
        row[f'corr_{rec_name}'] = r
        row[f'pval_{rec_name}'] = p

    # Average across all participants
    r, p = stats.compare_images(rec_data, mean_apexp_z, nulls=rec_nulls)
    group_rows.append({'group': 'all', 'receptor': rec_name, 'n_participants': len(keys),
                       'n_positions': n_par, 'r': r, 'p': p})
    print(f'  average | r = {r:.3f}, p = {p:.4g}')

# FDR across receptors
group_df = pd.DataFrame(group_rows)
group_df['p_fdr'] = multipletests(group_df['p'], method='fdr_bh')[1]
group_df['n_perm'] = n_perm
group_df['seed'] = seed

# -----------------------
# Save
# -----------------------
subjects_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_subjects_20261221.csv')
pd.DataFrame(subject_rows).to_csv(subjects_file, index=False)

group_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_groupavg_20261221.csv')
group_df.to_csv(group_file, index=False)

maps_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_maps_20261221.csv')
maps = pd.DataFrame({'parcel': np.arange(1, n_par + 1),
                     'apexp_all': mean_apexp})    # mean exponent
for name, rec in receptor_vecs.items():
    maps[f'receptor_{name}'] = rec
maps.to_csv(maps_file, index=False)

print(f'\nSaved:\n  {subjects_file}\n  {group_file}\n  {maps_file}')
