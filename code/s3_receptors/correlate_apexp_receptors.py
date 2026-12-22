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

# Dataset
dataset = 'NEMOS'

# Groups per dataset (for FAM take all participants)
groups = {'NEMOS': ['HC', 'MCI', 'AD'],
          'UMEC': ['HC', 'SCD', 'MCI'],
          'FAM': None}[dataset]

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
# Load apexp files and extract apexp values in mask positions
def apexp_vector(filepath, pid):
    apexp_struct = sio.loadmat(filepath, squeeze_me=True)
    assert str(apexp_struct['subject']) == pid, f'{filepath}: file contains subject {d["subject"]}, expected {pid}'
    apexp = np.asarray(apexp_struct['apexp_imp'], dtype=float)
    assert apexp.size == par.size, f'{filepath}: apexp has {apexp.size} positions, grid has {par.size}'
    vec = apexp.reshape(par.shape, order='F')[mask]          # grid (Fortran) -> 3D -> parcel order
    assert np.isfinite(vec).all(), f'{filepath}: missing apexp values at cortical positions'
    return vec

# Dictionary with (participant id, session) tuple as key obtained from fooof files, and path to fooof file
apexp_files = {}
for session in participants['session'].unique():
    folder = os.path.join(config['path']['project_root'], session, config['path']['fooof'])
    for f in sorted(os.listdir(folder)):
        if f.endswith('_imp.mat'):
            key = (f.split('_')[0], session)
            assert key not in apexp_files, f'More than one imputed file for {key}'
            apexp_files[key] = os.path.join(folder, f)

# (Participant id, session) keys as in participants' excel
keys_p = list(zip(participants['participant_id'].astype(str), participants['session'].astype(str)))

# Check that all participants in the excel file have fooof files
has_file = np.array([k in apexp_files for k in keys_p])
if (~has_file).any():
    print(f'WARNING: {(~has_file).sum()} participants without an imputed apexp file are left out:',
          [k[0] for k, h in zip(keys_p, has_file) if not h])
participants = participants[has_file].reset_index(drop=True)
keys_f = [k for k, h in zip(keys_p, has_file) if h]

# Check that participants keys and fooof files keys match
assert keys_f == keys_p, 'Participants and apexp keys are out of sync'

# Load apexp data at cortical positions and stack them accross participants
apexp = np.column_stack([apexp_vector(apexp_files[k], k[0]) for k in keys_f])   # (n_par, n_participants)

# Z-score apexp accross cortical positions for each participant
apexp_z = zscore(apexp, axis=0, nan_policy='omit')

# Average aperiodic exponent per group (NEMOS, UMEC) of for the whole dataset (FAM)
if groups:
    diagnosis = participants['diagnosis'].astype(str).to_numpy()
    other = sorted(set(diagnosis) - set(groups))
    if other:
        print(f'WARNING: participants in groups {other} are not in any group average')
    group_sel = {g: diagnosis == g for g in groups}
else:
    group_sel = {'all': np.ones(len(keys), dtype=bool)}

mean_apexp = {}
for g, sel in group_sel.items():
    assert sel.any(), f'No participants in group {g}'
    mean_apexp[g] = apexp[:, sel].mean(axis=1)
    print(f'{g}: N = {sel.sum()}')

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
subject_rows = [{'participant_id': k[0], 'session': k[1]} for k in keys_f]
group_rows = []

# Loop over receptors
for rec_name, rec_data in receptor_vecs.items():

    # Create a spatial null for this receptor and save to disk, or load saved null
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

    # Loop over participants, and correlate with individual axpep maps
    for j, row in enumerate(subject_rows):
        r, p = stats.compare_images(rec_data, apexp_z[:, j], nulls=rec_nulls)
        row[f'corr_{rec_name}'] = r
        row[f'pval_{rec_name}'] = p

    # Loop over groups, and correlate with group-averaged apexp maps. For FAM uses the average across all participants
    for g, sel in group_sel.items():
        r, p = stats.compare_images(rec_data, zscore(mean_apexp[g]), nulls=rec_nulls)
        group_rows.append({'group': g, 'receptor': rec_name, 'n_participants': int(sel.sum()),
                           'n_positions': n_par, 'r': r, 'p': p})
        print(f'  {g:>4} | r = {r:.3f}, p = {p:.4g}')

# FDR across receptors
group_df = pd.DataFrame(group_rows)
group_df['p_fdr'] = multipletests(group_df['p'], method='fdr_bh')[1]

# -----------------------
# Save
# -----------------------
subjects_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_subjects_20261221.csv')
pd.DataFrame(subject_rows).to_csv(subjects_file, index=False)

group_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_groupavg_20261221.csv')
group_df.to_csv(group_file, index=False)

maps_file = os.path.join(results_path, f'corr_apexp_receptors_{dataset}_maps_20261221.csv')
maps = pd.DataFrame({'parcel': np.arange(1, n_par + 1)})
for g in group_sel:
    maps[f'apexp_{g}'] = mean_apexp[g]                    # z-scored mean
for name, rec in receptor_vecs.items():
    maps[f'receptor_{name}'] = rec
maps.to_csv(maps_file, index=False)

print(f'\nSaved:\n  {subjects_file}\n  {group_file}\n  {maps_file}')
