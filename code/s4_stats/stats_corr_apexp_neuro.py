# This script predicts average apexp at significant cluster from age and neuropsychological variables
#
# Cristina Gil Avila

import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.io as sio
import statsmodels.api as sm
from statsmodels.formula.api import ols
from datetime import date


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

# Variable ('mmse_extended', 'LM_immediate_units', 'LM_delayed_units', 'apoe')
variable = 'LM_immediate_units'

# Participants file
participants_path = config['path']['participants']

# Stats file
statsfile = f'stats_ancova_{dataset}'

# Define colors
group_colors = {
    "NEMOS": {
        "HC": "#43A047",
        "MCI": "#FB8C00",
        "AD": "#8B0000"
    },
    "UMEC": {
        "HC": "#43A047",
        "SCD": "#FDD835",
        "MCI": "#FB8C00"
    },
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
stats_folder = os.path.join('..', '..', 'results', 'stats', 'ancova')
stats_file = [f for f in os.listdir(stats_folder) if f.startswith(statsfile)]
stats_file = os.path.join(stats_folder, stats_file[0])
statdata = sio.loadmat(stats_file, squeeze_me=True, struct_as_record=False)

# Get the cluster significant positions
sigmask = getattr(statdata['stats'],'mask')
sigmask = sigmask == 1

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

# Create dataframe for the linear model

# -----------------
# Linear model between cluster_avg and 'variable'
# ------------------
if variable in ['mmse_adj','mmse_extended', 'LM_immediate_units', 'LM_delayed_units']:
    fig, ax = plt.subplots(figsize=(3, 2.5))

    # Drop participants with nan in variable
    d = results[['cluster_avg', variable, 'diagnosis', 'age']].dropna().copy()
    print(f'Analysed: {len(d)}')
    print(d['diagnosis'].value_counts())

    # Center age and variable for model interpretability
    d[f'{variable}_c'] = d[variable] - d[variable].mean()
    d['age_c'] = d['age'] - d['age'].mean()

    # Model with interactions
    formula = f"cluster_avg ~ {variable}_c * (C(diagnosis, Treatment('HC')) + age_c)"
    res = ols(formula, data=d).fit()
    print(res.summary())

    # Analysis of variance Type II F test
    aov = sm.stats.anova_lm(res, typ=2)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', None)
    print(aov)
    inter = [r for r in aov.index if ':' in r and 'diagnosis' in r][0]
    p_int = aov.loc[inter, 'PR(>F)']

    # Main effect of variable (model without interactions).
    # Note: if there were no significant interactions, the pvalue of the main effect here should be very similar to the pvalue
    # of the main effect of the model with interactions. The df of the model change because interactions are excluded and hence the denominator of the F ratio.
    res_main = ols(f"cluster_avg ~ {variable}_c + C(diagnosis, Treatment('HC')) + age_c", data=d).fit()
    beta = res_main.params[f'{variable}_c']
    lo, hi = res_main.conf_int().loc[f'{variable}_c']
    p = res_main.pvalues[f'{variable}_c']
    print(f'Main effect: beta = {beta:.4f}, 95% CI [{lo:.4f}, {hi:.4f}], p = {p:.3f}, '
          f'N = {int(res_main.nobs)}, df = {int(res_main.df_resid)}')

    # -----------------
    # Scatter plots
    # ------------------
    plt.rcParams.update({'font.family': 'Roboto', 'font.size': 10})
    var_labels = {
        'mmse_extended': 'MMSE',
        'LM_delayed_units': 'Delayed Logical Memory',
        'LM_immediate_units': 'Immediate Logical Memory',
        'apoe': 'APOE carrier',
    }
    var_labels_short = {
        'mmse_extended': 'MMSE',
        'LM_delayed_units': 'dLM',
        'LM_immediate_units': 'iLM',
        'apoe': 'APOE',
    }
    vname = var_labels.get(variable, variable)
    vname_short = var_labels_short.get(variable, variable)
    var_mean = d[variable].mean()
    age_mean = d['age'].mean()

    ig, ax = plt.subplots(figsize=(3, 2.5))

    for group, subset in d.groupby('diagnosis'):
        color = group_colors[dataset].get(group, 'gray')

        xfit = np.linspace(subset[variable].min(), subset[variable].max(), 100)
        xpred = pd.DataFrame({f'{variable}_c': xfit - var_mean,
                              'age_c': subset['age'].mean() - age_mean,
                              'diagnosis': group})
        yfit = res.predict(xpred)

        ax.scatter(subset[variable], subset['cluster_avg'], color=color,
                   edgecolors='none', alpha=0.4, s=40, label=group)
        ax.plot(xfit, yfit, color=color, linewidth=2, label='_nolegend_')

    ax.text(0.05, 0.95, f'{vname_short} × group: p = {p_int:.3f}',
            transform=ax.transAxes, ha='left', va='top')

    ax.set_xlabel(vname, fontsize=12)
    ax.set_ylabel('Aperiodic exponent', fontsize=12)
    ax.legend(ncol=len(d['diagnosis'].unique()), frameon=True,
              loc='lower center', bbox_to_anchor=(0.5, 1.0),
              handletextpad=0.2, columnspacing=1.0, borderaxespad=0.2)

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
    fig, axes = plt.subplots(1,3, figsize=(4, 2.5), sharey='row')

    groups = list(group_colors[dataset].keys())

    spacing = 0.3
    positions = np.arange(len(apoe_status)) * spacing + 1

    # --------------------------------------------------
    # Prepare data for ANCOVA
    # --------------------------------------------------
    anova_data = results.copy()

    # Binary code apoe status
    anova_data['APOE_group'] = np.where(anova_data['APOE'].astype(str).str.contains('4'),'E4+','E4-')

    # Remove missing values
    anova_data = anova_data.dropna(subset=['cluster_avg', 'APOE_group', 'diagnosis','age'])

    # Make categorical variables
    anova_data['APOE_group'] = pd.Categorical(anova_data['APOE_group'],categories=apoe_status)
    anova_data['diagnosis'] = pd.Categorical(anova_data['diagnosis'],categories=groups)

    # --------------------------------------------------
    # Two-way ANOVA
    # --------------------------------------------------
    model = ols('cluster_avg ~ C(APOE_group) * C(diagnosis) + age', data=anova_data).fit()
    anova_table = sm.stats.anova_lm(model, typ=2)
    print('\nTwo-way ANOVA')
    print(anova_table)


    for ax, group in zip(axes, groups):

        subset = results[results['diagnosis'] == group].copy()

        # Binary code apoe status
        subset['APOE_group'] = np.where(subset['APOE'].astype(str).str.contains('4'), 'E4+', 'E4-')
        box_data = [subset.loc[subset['APOE_group'] == apoe, 'cluster_avg'] for apoe in apoe_status]
        print(subset['APOE_group'].value_counts().sort_index())

        # Boxplot
        bp = ax.boxplot(
            box_data,
            positions=positions,
            labels=['ε4-', 'ε4+'],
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
                color=group_colors[dataset].get(group, 'gray'),
                edgecolors='none',
                alpha=0.4,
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
    plt.tight_layout()

# Save figure
output_file = os.path.join(figs_folder, f'corr_apexp_{variable}_{dataset}_{date.today():%Y%m%d}.svg')
plt.savefig(output_file, dpi=300, transparent=True, bbox_inches='tight')
plt.close()
print(f'Saved figure: {output_file}')