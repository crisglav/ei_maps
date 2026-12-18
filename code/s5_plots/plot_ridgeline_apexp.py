# This script plots a ridgeline of the average aperiodic exponent per participant,
# averaged across the whole cortex (all cortical sources) for every dataset.
# Values are z-scored against the healthy control (HC) group of each dataset,
# so datasets are comparable: z = (x - mean_HC) / sd_HC
#
# Cristina Gil Avila

import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.io as sio
from scipy.stats import gaussian_kde

# -----------------------
# Config
# -----------------------
# Datasets, in plotting order (top to bottom)
datasets = ['FAM', 'UMEC', 'NEMOS']

# Colors per dataset and group (keys = values of the 'diagnosis' column)
group_colors = {
    "FAM": {
        "HC": "#43A047",
        "FH": "#7EBC01"
    },
    "UMEC": {
        "HC": "#43A047",
        "SCD": "#FDD835",
        "MCI": "#FB8C00"
    },
    "NEMOS": {
        "HC": "#43A047",
        "MCI": "#FB8C00",
        "AD": "#8B0000"
    }
}

# Names shown on the plot (groups not listed keep their diagnosis name)
display_labels = {
    'HC': 'Healthy',
    'FH': 'Healthy - FH',
}

# Reference group for the z-score (same name in every dataset)
REFERENCE_GROUP = 'HC'

# Ridgeline layout
ROW_STEP = 1.0       # vertical distance between ridges of the same dataset
DATASET_GAP = 0.9    # extra space between datasets
RIDGE_HEIGHT = 0.6   # peak height of each density (in ROW_STEP units); keep < 1 to leave room for the dots
TEXT_COLOR = '#9d9d9c'

# Individual participants ("rain") under each ridge
RAIN_OFFSET = 0.1    # gap between the ridge baseline and the top of the dots
RAIN_SPREAD = 0.25   # vertical band (jitter) the dots are scattered in
RAIN_SIZE = 8        # marker size
RAIN_ALPHA = 0.6
rng = np.random.default_rng(42)  # reproducible jitter

# Output
figs_folder = os.path.join('..', '..', 'figs', 'all_brain')
output_name = 'ridgeline_apexp_FAM_UMEC_NEMOS_20261216.svg'


# -----------------------
# Functions
# -----------------------
def find_apexp_file(pid, session, project_root, fooof_path):
    apexp_folder = os.path.join(project_root, session, fooof_path)
    files = [
        os.path.join(apexp_folder, f)
        for f in os.listdir(apexp_folder)
        if f.endswith('imp.mat') and f.split('_')[0] == pid
    ]
    return files[0] if files else None


def load_dataset(dataset, participants_all, project_root, fooof_path):
    """Return a dataframe with participant_id, dataset, diagnosis and cortex_avg."""

    # Select participants for this dataset with good model fit
    participants = participants_all[
        participants_all['participant_id'].astype(str).str.startswith(dataset)
        & (participants_all['fooofok'] == True)
    ].copy()
    print(f'{dataset}: keeping {len(participants)} participants')

    cortex_avg = []
    for _, row in participants.iterrows():
        pid = row['participant_id']
        apexp_file = find_apexp_file(pid, row['session'], project_root, fooof_path)

        if apexp_file is None:
            print(f'Warning: no apexp file for {pid}')
            cortex_avg.append(np.nan)
            continue

        apexp = sio.loadmat(apexp_file, squeeze_me=True, struct_as_record=False)['apexp_imp']

        # Average across the whole cortex
        cortex_avg.append(np.nanmean(apexp))

    participants['cortex_avg'] = cortex_avg
    participants['dataset'] = dataset
    return participants[['participant_id', 'dataset', 'diagnosis', 'cortex_avg']]


def zscore_to_reference(results, value_col='cortex_avg', ref_group=REFERENCE_GROUP):
    """Add column 'apexp_z': deviation from the reference group of the same dataset,
    in units of that group's standard deviation."""
    results = results.copy()
    results['apexp_z'] = np.nan

    for dataset, data in results.groupby('dataset'):
        ref = data.loc[data['diagnosis'] == ref_group, value_col].dropna()
        if len(ref) < 2:
            raise ValueError(f'{dataset}: fewer than 2 {ref_group} participants, cannot z-score')

        ref_mean = ref.mean()
        ref_sd = ref.std(ddof=1)
        results.loc[data.index, 'apexp_z'] = (data[value_col] - ref_mean) / ref_sd
        print(f'{dataset}: {ref_group} mean = {ref_mean:.3f}, sd = {ref_sd:.3f} (n = {len(ref)})')

    return results


def plot_ridgeline(results, output_file, value_col='apexp_z',
                   xlabel='Aperiodic exponent (z-score vs. Healthy)'):
    """Ridgeline: one density per dataset/group, datasets separated by a small gap."""

    # Build the list of rows (top to bottom) with their baseline y position
    rows = []
    y = 0.0
    for d, dataset in enumerate(datasets):
        if d > 0:
            y -= DATASET_GAP
        for group, color in group_colors[dataset].items():
            values = results.loc[
                (results['dataset'] == dataset) & (results['diagnosis'] == group),
                value_col
            ].dropna().values
            label = display_labels.get(group, group)
            rows.append(dict(dataset=dataset, group=group, label=label,
                             color=color, values=values, y=y))
            y -= ROW_STEP

    # Common x grid for all densities
    all_values = np.concatenate([r['values'] for r in rows if len(r['values'])])
    pad = 0.25 * (all_values.max() - all_values.min())
    xgrid = np.linspace(all_values.min() - pad, all_values.max() + pad, 500)

    n_rows = len(rows)
    fig, ax = plt.subplots(figsize=(4, 0.45 * n_rows + 0.8))

    # Reference line at the HC mean (z = 0)
    if value_col == 'apexp_z':
        ax.axvline(0, color=TEXT_COLOR, linewidth=0.8, linestyle='--', zorder=100)

    for k, r in enumerate(rows):
        base = r['y']
        z = 10 + k  # lower ridges drawn on top of upper ones

        if len(r['values']) < 2:
            print(f"Warning: {r['dataset']} {r['group']} has < 2 values, skipping density")
            continue

        density = gaussian_kde(r['values'])(xgrid)
        density = density / density.max() * RIDGE_HEIGHT * ROW_STEP

        # Filled density with white outline so overlapping ridges stay readable
        ax.fill_between(xgrid, base, base + density, color=r['color'], alpha=0.8,
                        linewidth=0, zorder=z)
        ax.plot(xgrid, base + density, color='white', linewidth=1.2, zorder=z + 0.1)
        ax.plot(xgrid, np.full_like(xgrid, base), color=TEXT_COLOR, linewidth=0.6, zorder=z + 0.1)

        # Median marker
        med = np.median(r['values'])
        med_h = np.interp(med, xgrid, density)
        ax.plot([med, med], [base, base + med_h], color='#5A5A5A', linewidth=1.2, zorder=z + 0.2)

        # Individual participants below the baseline, jittered vertically
        rain_y = base - RAIN_OFFSET - rng.uniform(0, RAIN_SPREAD, size=len(r['values']))
        ax.scatter(r['values'], rain_y, s=RAIN_SIZE, color=r['color'], alpha=RAIN_ALPHA,
                   edgecolors='none', zorder=z + 0.3)

    # Group labels (with n) on the y axis
    ax.set_yticks([r['y'] for r in rows])
    ax.set_yticklabels([f"{r['label']} (n={len(r['values'])})" for r in rows])

    # Dataset labels to the left of each block
    for dataset in datasets:
        ys = [r['y'] for r in rows if r['dataset'] == dataset]
        ax.annotate(dataset, xy=(0, np.mean(ys)), xycoords=('axes fraction', 'data'),
                    xytext=(-145, 0), textcoords='offset points',   # was (-95, 0)
                    ha='left', va='center', fontsize=10, fontweight='bold',   # was ha='right'
                    color='#5A5A5A', annotation_clip=False)

    ax.set_xlim(xgrid[0], xgrid[-1])
    ax.set_ylim(rows[-1]['y'] - RAIN_OFFSET - RAIN_SPREAD - 0.1,rows[0]['y'] + RIDGE_HEIGHT * ROW_STEP + 0.1)
    ax.set_xlabel(xlabel, fontsize=10, color=TEXT_COLOR)

    for side in ['top', 'right', 'left']:
        ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color(TEXT_COLOR)
    ax.tick_params(axis='x', colors=TEXT_COLOR)
    ax.tick_params(axis='y', length=0, colors=TEXT_COLOR)

    plt.savefig(output_file, dpi=300, transparent=True, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved figure: {output_file}')


# -----------------------
# Main
# -----------------------
if __name__ == '__main__':
    plt.rcParams['font.family'] = 'Roboto'
    plt.rcParams['font.size'] = 10

    config_file = os.path.join('..', 'config_megtusalen.json')
    config = json.load(open(config_file))
    project_root = config['path']['project_root']
    fooof_path = config['path']['fooof']
    participants_path = config['path']['participants']

    os.makedirs(figs_folder, exist_ok=True)

    participants_all = pd.read_excel(participants_path)

    results = pd.concat(
        [load_dataset(ds, participants_all, project_root, fooof_path) for ds in datasets],
        ignore_index=True
    )

    # Z-score against the HC group of each dataset
    results = zscore_to_reference(results)

    plot_ridgeline(results, os.path.join(figs_folder, output_name))

    # To plot the raw (non-standardised) values instead:
    # plot_ridgeline(results, os.path.join(figs_folder, 'ridgeline_apexp_raw.svg'),
    #                value_col='cortex_avg', xlabel='Aperiodic exponent')
