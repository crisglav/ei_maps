#!/usr/bin/env python3
# Figures for the spatial correlations between the aperiodic exponent and receptor maps.
# Reads the outputs of correlations_compute.py; computes nothing new apart from the fit lines.
#
#   1. scatter_<dataset>_average.svg      mean apexp map vs. each receptor map
#   2. individual_<dataset>.svg            each participant's r per receptor, by group
#
# Cristina Gil Ávila, C3N, 10/09/2026 (merged version 21/12/2026)

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import json

# -----------------------
# Settings
# -----------------------
DATASET = 'FAM'

# Groups for the individual plot (column 'diagnosis' of the participants file).
# None: all participants in one box.
GROUPS = {'NEMOS': ['HC', 'MCI', 'AD'],
          'UMEC': ['HC', 'SCD', 'MCI'],
          'FAM': None}[DATASET]

GROUP_RECEPTORS = ['NMDA', 'mGluR5', 'GABA_flumazenil', 'GABA_a5']   # panels of the group plot
GROUP_COLORS = {'HC': '#43A047', 'SCD': '#FDD835', 'MCI': '#FB8C00', 'AD': '#8B0000'}
GROUP_YLIM = (-0.25, 0.45)

P_COLUMN = 'p'
ALPHA = 0.05

YLIM = {
    'mGluR5': [-0.1, 0.4],
    'NMDA': [-0.1, 0.4],
    'GABA_flumazenil': [-0.1, 0.4],
    'GABA_a5': [-0.2, 0.5],
    'ACh_a4b2': [-0.2, 0.2],
    'ACh_M1': [-0.2, 0.2],
}

RESULTS = os.path.join( '..', '..', 'results','correlations')
FIGS = os.path.join('..', '..', 'figs', 'correlations')
os.makedirs(FIGS, exist_ok=True)

# Glboal plotting settings
plt.rcParams['font.family'] = ['Roboto', 'DejaVu Sans']   # falls back if Roboto is not installed
plt.rcParams['font.size'] = 10
plt.rcParams['svg.fonttype'] = 'none'                     # keep text editable in the SVG

# -----------------------
# Load results
# -----------------------
avg = pd.read_csv(os.path.join(RESULTS, f'corr_apexp_receptors_{DATASET}_groupavg_20261221.csv'))
maps = pd.read_csv(os.path.join(RESULTS, f'corr_apexp_receptors_{DATASET}_maps_20261221.csv'))
subjects = pd.read_csv(os.path.join(RESULTS, f'corr_apexp_receptors_{DATASET}_subjects_20261221.csv'))
receptors = list(dict.fromkeys(avg['receptor']))          # order as computed

# =======================
# 1a. Scatter - Participants' average apexp map vs. receptors (FAM)
# =======================
if not GROUPS:
    fig, axes = plt.subplots(len(receptors), 1, sharex=True, figsize=(2.5, 1.65 * len(receptors)))
    x = maps['apexp_all'].to_numpy()

    for ax, name in zip(axes, receptors):
        y = maps[f'receptor_{name}'].to_numpy()
        row = avg[avg['receptor'] == name].iloc[0]
        p = row[P_COLUMN]

        ax.scatter(x, y, s=2, color='lightgray', rasterized=True)
        slope, intercept = np.polyfit(x, y, 1)            # least-squares line, for display only
        xfit = np.array([x.min(), x.max()])
        ax.plot(xfit, intercept + slope * xfit, color='#F06292' if p < ALPHA else 'gray', lw=1.5)

        p_txt = 'p < 0.001' if p < 0.001 else f'p = {p:.3f}'
        ax.text(0.05, 0.95, f"r = {row['r']:.2f}, {p_txt}", transform=ax.transAxes, ha='left', va='top')
        ax.set_ylabel(name)

# =======================
# 1b. Scatter - Group average apexp map vs. receptors (UMEC, NEMOS)
# =======================
if GROUPS:
    fig, axes = plt.subplots(len(receptors), len(GROUPS), sharex=True, figsize=(1.25 * len(GROUPS), 7))

    for i, name in enumerate(receptors):
        y = maps[f'receptor_{name}'].to_numpy()

        for j, group in enumerate(GROUPS):
            ax = axes[i, j]

            x = maps[f'apexp_{group}'].to_numpy()
            row = avg[(avg['receptor'] == name) & (avg['group'] == group)]
            assert len(row) == 1, f'No average result for {name}, {group}'
            corr = row['r'].iloc[0]
            p = row[P_COLUMN].iloc[0]

            ax.scatter(x, y, s=2, color='lightgray')

            # Linear fit (least squares, for display only)
            slope, intercept = np.polyfit(x, y, 1)
            xfit = np.linspace(x.min(), x.max(), 100)
            yfit = intercept + slope * xfit
            color = GROUP_COLORS[group] if p < ALPHA else 'gray'
            ax.plot(xfit, yfit, color=color, linewidth=1.5, label='_nolegend_')

            # r and p value
            txt = f'r = {corr:.2f}, p < 0.001' if p < 0.001 else f'r = {corr:.2f}, p = {p:.3f}'
            ax.text(0.05, 0.95, txt, transform=ax.transAxes, ha='left', va='top', fontsize=7)
            if j == 0:
                ax.set_ylabel(name)
            if i == len(receptors) - 1:
                ax.set_xlabel(group)

out_file = os.path.join(FIGS, f'scatter_{DATASET}_20261221.svg')
plt.savefig(out_file, dpi=300, transparent=True, bbox_inches='tight')
plt.close()
print(f'Saved figure: {out_file}')

# =======================
# 2a. Boxplots - Individual correlations, all participants (FAM)
# =======================
np.random.seed(42)
def check_ylim(receptor, y, lim):
    clipped = int(((y < lim[0]) | (y > lim[1])).sum())
    if clipped:
        print(f'WARNING: {receptor}: {clipped} participants outside the y-limits are not shown')

if not GROUPS:
    fig, axes = plt.subplots(6, 1, sharex=True, figsize=(2.5, 10))

    for ax, receptor in zip(axes, receptors):
        x = np.random.normal(loc=1, scale=0.05, size=len(subjects))
        y = subjects[f'corr_{receptor}']
        pvals = subjects[f'pval_{receptor}']

        significant = pvals < 0.05
        non_significant = pvals >= 0.05

        # Boxplot
        ax.boxplot(
            y,
            positions=[1],
            widths=0.1,
            patch_artist=True,
            showfliers=False,
            boxprops=dict(facecolor='none', edgecolor='#5A5A5A', linewidth=1.5),
            medianprops=dict(color='#5A5A5A', linewidth=3),
            whiskerprops=dict(color='#5A5A5A', linewidth=1.5),
            capprops=dict(color='#5A5A5A', linewidth=1.5),
        )

        # Non-significant points
        ax.scatter(x[non_significant], y[non_significant], color='lightgray',
                   edgecolors='none', alpha=0.4, zorder=1)

        # Significant points
        ax.scatter(x[significant], y[significant], color='#F06292',
                   edgecolors='none', alpha=0.4, zorder=1)

        # Horizontal line
        ax.axhline(0, color='gray', linewidth=1, linestyle='--')

        # Axis limits (warn if points fall outside)
        ax.set_ylim(YLIM[receptor])
        check_ylim(receptor, y, YLIM[receptor])

        # X axis
        ax.set_xticks([])
        ax.set_xlabel('')
        ax.tick_params(axis='x', length=0)

    # Legend
    axes[-1].scatter([], [], color='#F06292', alpha=0.7, label='p < 0.05')
    axes[-1].scatter([], [], color='lightgray', alpha=0.7, label='p ≥ 0.05')
    axes[-1].legend(frameon=True, loc='upper center', bbox_to_anchor=(0.5, -0.08), labelcolor='black',
                    prop={'size': 10, 'family': 'Roboto'}, ncol=2, columnspacing=0.8, handletextpad=0.2)
    plt.subplots_adjust(left=0.25)

# =======================
# 2b. Boxplots - Individual correlations per group (UMEC, NEMOS)
# =======================

if GROUPS:
    with open(os.path.join('..', 'config_megtusalen.json')) as f:
        config = json.load(f)
    participants = pd.read_excel(config['path']['participants'])[['participant_id', 'session', 'diagnosis']]
    subjects = subjects.merge(participants, on=['participant_id', 'session'], how='left')
    assert subjects['diagnosis'].notna().all(), 'Some participants have no diagnosis'
    other = sorted(set(subjects['diagnosis']) - set(GROUPS))
    if other:
        print(f'WARNING: groups not plotted: {other}')

    fig, axes = plt.subplots(len(GROUP_RECEPTORS), 1, figsize=(3, 7.5), sharex=True, sharey=True)
    positions = np.arange(len(GROUPS)) + 1

    for ax, receptor in zip(axes, GROUP_RECEPTORS):

        for i, group in enumerate(GROUPS):
            subset = subjects[subjects['diagnosis'] == group]

            xpos = positions[i]
            x = np.random.normal(loc=xpos, scale=0.05, size=len(subset))
            y = subset[f'corr_{receptor}']
            pvals = subset[f'pval_{receptor}']

            significant = pvals < 0.05
            non_significant = pvals >= 0.05

            # Boxplot
            ax.boxplot(
                y,
                positions=[xpos],
                widths=0.2,
                patch_artist=True,
                showfliers=False,
                boxprops=dict(facecolor='none', edgecolor='#5A5A5A', linewidth=1.5),
                medianprops=dict(color='#5A5A5A', linewidth=3),
                whiskerprops=dict(color='#5A5A5A', linewidth=1.5),
                capprops=dict(color='#5A5A5A', linewidth=1.5),
            )

            # Non-significant points
            ax.scatter(x[non_significant], y[non_significant], color='lightgray',
                       edgecolors='none', alpha=0.4, zorder=1)

            # Significant points (group color)
            ax.scatter(x[significant], y[significant], color=GROUP_COLORS.get(group, 'black'),
                       edgecolors='none', alpha=0.4, zorder=1)

            check_ylim(f'{receptor} {group}', y, GROUP_YLIM)

        # Horizontal line
        ax.axhline(0, color='gray', linewidth=1, linestyle='--')

        # X axis
        ax.set_xticks([])
        ax.set_xlabel('')
        ax.tick_params(axis='x', length=0)

        # Group names at x axis
        axes[-1].set_xticks(positions)
        axes[-1].set_xticklabels(GROUPS, fontname='Roboto', fontsize=10, color='black')

        for label in ax.get_yticklabels():
            label.set_fontname('Roboto')
            label.set_fontsize(10)

        # Axis limits
        ax.set_ylim(*GROUP_YLIM)

        ax.set_title(receptor)

    plt.subplots_adjust(left=0.22, right=0.98, bottom=0.04, top=0.96, hspace=0.25, wspace=0)
    fig.supylabel('Spatial correlation (R)', fontsize=12)

# Save figure
output_file = os.path.join(FIGS, f'individual_{DATASET}_20262112.svg')
plt.savefig(output_file, dpi=300)
plt.close()
print(f'Saved figure: {output_file}')


