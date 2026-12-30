# This script correlates average apexp at significant cluster with mmse values
#
# Cristina Gil Avila

import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
import scipy.io as sio
import statsmodels.api as sm
from scipy.stats import pearsonr
from scipy import stats
from statsmodels.formula.api import ols
import statsmodels.stats.anova as anova

# -----------------------
# Config
# -----------------------
config_file = os.path.join('..', 'config_megtusalen.json')
config = json.load(open(config_file))

# Project root (fooof files)
project_root = config['path']['project_root']
fooof_path = config['path']['fooof']

# Figures folder
figs_folder = os.path.join('..', '..', 'figs', 'neuropsycho')
os.makedirs(figs_folder, exist_ok=True)

# Dataset
dataset = 'NEMOS'

# Variable
variable = 'apoe'

# Participants file
participants_path = config['path']['participants_ageL1']

# Stats file
statsfile = f'stats_convancova_NEMOS_MCIconv-MCIstable'

# Define colors
group_colors = {
    "MCIstable": "#FB8C00",
    "MCIconv": "#795548"
}
group_label = {'non-converter', 'converter'}

# -----------------------
# Load participants metadata
# -----------------------
participants = pd.read_excel(participants_path)

# Select participants for this dataset
participants = participants[participants['participant_id'].astype(str).str.startswith(dataset)].copy()

# Filter participants with MCI and information about converstion
participants = participants[(participants['diagnosis']=='MCI') & (participants['converter'].isin([0,1]))].copy()
print(f'Filtering: keeping {len(participants)} {dataset} participants')

# Discard participants with poor model fit
participants = participants[participants['fooofok']==True].copy()
print(f'Filtering: keeping {len(participants)} {dataset} participants')

# Create a new column
participants['converter_name'] = np.where(participants['converter'] == 0, 'MCIstable','MCIconv')

# Create dictionary
participant_info = (participants.set_index('participant_id')[['diagnosis','session']].to_dict('index'))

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
# Load matlab stats
# -----------------------
stats_folder = os.path.join('..', '..', 'results', 'stats', 'ttest')
stats_file = [f for f in os.listdir(stats_folder) if f'convttest_{dataset}' in f]
stats_file = os.path.join(stats_folder, stats_file[0])
statdata = sio.loadmat(stats_file, squeeze_me=True, struct_as_record=False)

# Get the cluster significant positions
sigmask = getattr(statdata['stats'],'prob')
sigmask = sigmask < 0.1


# -----------------------
# Load apexp data and average cluster significant values
# -----------------------
cluster_avg = {
    pid: {'participant_id': pid}
    for pid in participants['participant_id']
}

for pid, apexp_file in apexp_files.items():

    # Load apexp data (1D, Nsources)
    fooofdata = sio.loadmat(apexp_file, squeeze_me=True, struct_as_record=False)
    apexp = fooofdata['apexp_imp']

    # Extract apexp in significant cluster and average across positions
    apexp_sig = apexp[sigmask]
    cluster_avg[pid] = np.nanmean(apexp_sig, axis=0)

# Dict to dataframe
cluster_avg = pd.DataFrame(cluster_avg.items(), columns=['participant_id', 'cluster_avg'])

# Merge cluster_avg with participants
results = participants.merge(cluster_avg,on='participant_id',how='left')

# -----------------
# Linear model between cluster_avg and 'variable'
# ------------------
if variable in ['mmse_adj', 'LM_immediate_units', 'LM_delayed_units']:
    fig, ax = plt.subplots(figsize=(3, 2.5))

    # x = sm.add_constant(results[[variable, 'age']])
    # y = results['cluster_avg']
    formula = f"cluster_avg ~ {variable} * (C(converter_name, Treatment(reference='MCIstable')) + age)"

    model = ols(formula=formula, data=results)
    res = model.fit()
    print(res.summary())

    for group, subset in results.groupby('converter_name'):

        xfit = np.linspace(subset[variable].min(), subset[variable].max(), 100)
        xpred = pd.DataFrame({'const': 1, variable: xfit, 'age': subset['age'].mean(), 'converter_name': group})
        yfit = res.predict(xpred)

        label = {
            'MCIstable': 'non-conv',
            'MCIconv': 'conv'
        }.get(group, group)

        # Scatter plot
        plt.scatter(
            subset[variable],
            subset['cluster_avg'],
            color=group_colors.get(group, 'gray'),
            edgecolors='none',
            alpha=0.4,
            s = 40,
            label=label
        )

        # Linear fit plot
        plt.plot(xfit, yfit, color=group_colors.get(group, 'gray'),
                 linewidth=2, label='_nolegend_')

        # Text
        ax.text(
            0.05, 0.95,
            f'R² = {res.rsquared:.2f}, p = {res.f_pvalue:.3f}',
            transform=ax.transAxes,
            ha='left',
            va='top',
            fontsize=10,
            fontname='Roboto'
            # bbox=dict(facecolor='white',edgecolor='none',alpha=0.8,boxstyle='round,pad=0.3')
        )

    plt.xlabel(variable, fontname='Roboto', fontsize=12)
    plt.ylabel('Aperiodic exponent', fontname='Roboto', fontsize=12)
    plt.legend(frameon=True, loc='lower left')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#9d9d9c')
    ax.spines['bottom'].set_color('#9d9d9c')
    ax.tick_params(axis='both', colors='#9d9d9c')


if variable == 'conversion_time':
    fig, ax = plt.subplots(figsize=(3, 2.5))

    subset = results[results['converter']==1]
    group = 'MCIconv'

    x = sm.add_constant(subset[[variable,'age']])
    y = subset['cluster_avg']

    # Linear model for this group
    model = sm.OLS(y,x, missing='drop').fit()
    print(group)
    print(model.summary())

    xfit = np.linspace(subset[variable].min(), subset[variable].max(), 100)
    xpred = pd.DataFrame({'const':1, variable:xfit, 'age':subset['age'].mean()})
    yfit = model.predict(xpred)

    # Scatter plot
    plt.scatter(
        subset[variable],
        subset['cluster_avg'],
        color=group_colors.get(group, 'gray'),
        edgecolors='none',
        alpha=0.7,
        s = 40,
        label=group_label
    )

    # Linear fit plot
    plt.plot(xfit, yfit, color=group_colors.get(group, 'gray'),
             linewidth=2, label='_nolegend_')

    # Text
    ax.text(
        0.05, 0.95,
        f'R² = {model.rsquared:.2f}, p = {model.f_pvalue:.3f}',
        transform=ax.transAxes,
        ha='left',
        va='top',
        fontsize=10,
        fontname='Roboto'
        # bbox=dict(facecolor='white',edgecolor='none',alpha=0.8,boxstyle='round,pad=0.3')
    )


    plt.xlabel('Conversion time (months)', fontname='Roboto', fontsize=12)
    plt.ylabel('Aperiodic exponent', fontname='Roboto', fontsize=12)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#9d9d9c')
    ax.spines['bottom'].set_color('#9d9d9c')
    ax.tick_params(axis='both', colors='#9d9d9c')


# -----------------
# Differences between apexp and 'apoe'
# ------------------
if variable == 'apoe':

    apoe_status = ['E4-', 'E4+']
    fig, axes = plt.subplots(1,2, figsize=(3, 2.5), sharey='row')

    groups = list(group_colors.keys())

    spacing = 0.3
    positions = np.arange(len(apoe_status)) * spacing + 1

    # --------------------------------------------------
    # Prepare data for ANOVA
    # --------------------------------------------------

    anova_data = results.copy()

    # Binary code apoe status
    anova_data['APOE_group'] = np.where(anova_data['APOE'].astype(str).str.contains('4'),'E4+','E4-')

    # Remove missing values
    anova_data = anova_data.dropna(subset=['cluster_avg', 'APOE_group', 'converter_name'])

    # Make categorical variables
    anova_data['APOE_group'] = pd.Categorical(anova_data['APOE_group'],categories=apoe_status)
    anova_data['converter_name'] = pd.Categorical(anova_data['converter_name'],categories=groups)

    # --------------------------------------------------
    # Two-way ANOVA
    # --------------------------------------------------
    model = ols('cluster_avg ~ C(APOE_group) * C(converter_name)', data=anova_data).fit()
    anova_table = sm.stats.anova_lm(model, typ=2)
    print('\nTwo-way ANOVA')
    print(anova_table)


    for ax, group in zip(axes, groups):

        subset = results[results['converter_name'] == group].copy()

        # Binary code apoe status
        subset['APOE_group'] = np.where(subset['APOE'].astype(str).str.contains('4'), 'E4+', 'E4-')
        box_data = [subset.loc[subset['APOE_group'] == apoe, 'cluster_avg'] for apoe in apoe_status]
        print(subset['APOE_group'].value_counts().sort_index())

        # # T-test between E4- and E4+
        # t, p = stats.ttest_ind(box_data[0], box_data[1], equal_var=False)
        # print(f"ttest E4- vs E4+: t = {t:.3f}, p = {p:.4g}")


        # Boxplot
        bp = ax.boxplot(
            box_data,
            positions=positions,
            labels=apoe_status,
            widths=0.15,
            patch_artist=True,
            showfliers=False,
            boxprops=dict(facecolor='none', edgecolor='#5A5A5A', linewidth=1.5),
            medianprops=dict(color='#5A5A5A', linewidth=3),
            whiskerprops=dict(color='#5A5A5A', linewidth=1.5),
            capprops=dict(color='#5A5A5A', linewidth=1.5),
        )

        # Raw scattered data
        for i, apoe in enumerate(apoe_status):
            y = subset.loc[subset['APOE_group'] == apoe, 'cluster_avg']
            # Jittered x positions
            x = np.random.normal(loc=positions[i], scale=0.05, size=len(y))
            ax.scatter(x, y,
                color=group_colors.get(group, 'gray'),
                edgecolors='none',
                alpha=0.7,
                s = 40,
                zorder=1,
            )

        ax.set_xmargin(-0.2)

        ax.title.set_text(group)

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(False)
        ax.spines['left'].set_color('#9d9d9c')
        ax.tick_params(axis='both', colors='#9d9d9c')

    fig.supylabel('Aperiodic exponent', fontname='Roboto', fontsize=12)
    fig.supxlabel('APOE status', fontname='Roboto', fontsize=12)
    # fig.suptitle(dataset)
    plt.tight_layout()

# Save figure
output_file = os.path.join(figs_folder, f'corr_apexp_{variable}_{dataset}_conv_20261216.svg')
plt.savefig(output_file, dpi=300, transparent=True, bbox_inches='tight')
plt.close()
print(f'Saved figure: {output_file}')