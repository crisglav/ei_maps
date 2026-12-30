# Aperiodic exponent as an E/I proxy in health and AD

Code to reproduce the analyses and figures of the paper:

> **Aperiodic neural activity co-localizes with excitatory and inhibitory receptors and changes non-linearly accross the Alzheimer's disease continuum**
> Cristina Gil Ávila, Ricardo Bruña Fernández, María Eugenia López, Fernando Maestú [DOI]

 The pipeline computes source-level power spectra from MEG data, estimates aperiodic exponents, correlates them with receptor maps and runs group statistics.

## Contents

- [Data requirements](#data-requirements)
- [Installation](#installation)
- [Running the analysis](#running-the-analysis)
- [Reproducing the figures](#reproducing-the-figures)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

## Data requirements

The minimum data needed to re-create the figures are:

| Data | Location |
|---|---|
| Participant spreadsheets | `data/participants/participants_20260717.xlsx`<br>`data/participants/participants_L1_20260717.xlsx` |
| Preprocessed MEG data | `<project_root>/<session>/data/segments/` |
| LCMV beamformers for source reconstruction | `<project_root>/<session>/data/sources/lcmv/` |

### Getting the data

Given the data are sensitive and subject to data protection regulations, they are available under reasonable request for research purposes only. A data use agreement must be signed before the data are shared.

## Installation

### MATLAB

Tested on MATLAB R2025b. Requires:

- Image Processing Toolbox
- Statistics and Machine Learning Toolbox
- [FieldTrip](https://www.fieldtriptoolbox.org/) (tested on revision `ce82b2c4f`)

### Python

The dependencies are listed in `pysurfer_env.yml`:

```bash
conda env create -f pysurfer_env.yml
conda activate pysurfer_env
```

## Running the analyses

Run the steps in order. Where a script takes a `dataset` or `var` setting, the accepted values are listed with it.

### Setting `dataset` and `var`

Set these by editing the script before running it. Change the value assigned to the variable, save the file and run the script. Repeat for each value you need.

In Python scripts:

```python
dataset = 'UMEC'
var = 'mmse_extended'
```

In MATLAB scripts:

```matlab
dataset = 'UMEC';
```

### 1. Source power spectra (`s1_power`)

| Script | Description | Output                                         |
|---|---|------------------------------------------------|
| `get_power_sources.m` | Computes power spectra at each source position of the source model, from the preprocessed MEG data and beamformers | `<project_root>/<session>/data/sources/power/` |

### 2. Aperiodic exponents (`s2_fooof`)

Estimates the aperiodic exponents from each individual's power spectra.

| Script | Settings               | Output |
|---|------------------------|---|
| `fit_fooof.py` |  | `<project_root>/<session>/data/sources/fooof_py/` |
| `check_fooof.py` | `l1_flag`: `True`,`False` | Adds a column to the participant spreadsheets marking participants to discard because of poor fit |

### 3. Receptor correlations (`s3_receptors`)

| Script | Settings | Output |
|---|---|---|
| `prepare_receptors.py` | | `data/prepared_receptors/` |
| `create_parcellation.m` | | `data/templates/parcellation_c_cortical.nii` |
| `correlate_apxep_receptors.py` | `dataset`: `FAM`, `NEMOS`, `UMEC` | `results/nulls/`<br>`results/correlations/` |

### 4. Statistics (`s4_stats`)

#### Demographics and aperiodic exponent correlation with receptors

| Script | Description                                                              | Output |
|---|--------------------------------------------------------------------------|---|
| `stats_demographics.py` | Group comparisons of demographic variables in each dataset               | Printed to screen |
| `stats_correlations.py` | Group comparisons of the apexp-receptors R distributions in each dataset | Printed to screen |

#### Aperiodic exponent - group analyses

| Script | Settings | Output |
|---|---|---|
| `cbpt_apexp.m` |`dataset`: `FAM`, `NEMOS`, `UMEC` | `results/stats/ancova/`<br>`results/stats/ttest/` |
| `stats_cluster_avg.py` | `dataset`: `NEMOS`, `UMEC` | Printed to screen |
| `stats_corr_apexp_neuro.py` | `dataset`: `NEMOS`, `UMEC`<br>`var`: `mmse_extended`, `LM_delayed_units`, `LM_immediate_unites`, `APOE` | Printed to screen |

#### Aperiodic exponent - converters analyses

| Script | Settings                                                                           | Output |
|---|------------------------------------------------------------------------------------|---|
| `cbpt_apexp_conv.m` |  | `results/stats/ttest/` |
| `stats_cluster_avg_conv.py` | `dataset`: `NEMOS`                                                                 | Printed to screen |
| `stats_corr_apexp_neuro_conv.py` | `var`: `mmse_extended`, `LM_delayed_units`, `LM_immediate_unites`, `APOE`, `conversion_years` | Printed to screen |

## Reproducing the figures

Plotting scripts are in `s5_plots`, except where another folder is given.

### Figure 1

| Script | Settings | Output |
|---|---|---|
| `plot_demographics.py` | `dataset`: `FAM` | `figs/demographics/` |

### Figure 2

| Script | Settings | Output |
|---|---|---|
| `plot_brain_apexp.py` | `dataset`: `FAM` | `figs/brainmaps/apexp/` |
| `plot_brain_apexp_individual.py` | `dataset`: `FAM` | `figs/brainmaps/apexp/individual/` |
| `plot_brain_receptors.py` | | `figs/brainmaps/receptors/` |
| `plot_correlations.py` | `dataset`: `FAM` | `figs/correlations/` |

### Figure 3

| Script | Settings | Output |
|---|---|---|
| `plot_brain_apexp.py` | `dataset`: `UMEC` | `figs/brainmaps/apexp/` |
| `s4_stats/plot_cbpt.m` | See below | `figs/stats/ancova/` |
| `plot_cluster_avg.py` | `dataset`: `UMEC` | `figs/cluster_avg/` |
| `plot_corr_apexp_neuro.py` | `dataset`: `UMEC`<br>`var`: `mmse_extended`, `LM_delayed_units` | `figs/neuropsycho/` |

Settings for `plot_cbpt.m` (replace `<date>` with the date in your results file name):

```matlab
config.path.stats = fullfile('..', '..', 'results', 'stats', 'ancova');
config.path.figs  = fullfile('..', '..', 'figs', 'stats', 'ancova');
config.path.patt  = 'stats_ancova_UMEC_SCDneg-SCDpos-MCI_<date>.mat';
```

### Figure 4

| Script | Settings | Output |
|---|---|---|
| `plot_brain_apexp.py` | `dataset`: `NEMOS` | `figs/brainmaps/apexp/` |
| `s4_stats/plot_cbpt.m` | See below | `figs/stats/ancova/` |
| `plot_cluster_avg.py` | `dataset`: `NEMOS` | `figs/cluster_avg/` |
| `plot_corr_apexp_neuro.py` | `dataset`: `NEMOS`<br>`var`: `mmse_extended`, `LM_delayed_units` | `figs/neuropsycho/` |

Settings for `plot_cbpt.m`:

```matlab
config.path.stats = fullfile('..', '..', 'results', 'stats', 'ancova');
config.path.figs  = fullfile('..', '..', 'figs', 'stats', 'ancova');
config.path.patt  = 'stats_ancova_NEMOS_MCIneg-MCI-AD_<date>.mat';
```

### Figure 5

| Script | Settings | Output |
|---|---|---|
| `plot_correlations.py` | `dataset`: `UMEC`, `NEMOS` | `figs/correlations/` |

### Figure 6

| Script | Settings | Output |
|---|---|---|
| `plot_brain_apexp_conv.py` | `dataset`: `NEMOS` | `figs/brainmaps/apexp/` |
| `s4_stats/plot_cbpt_conv.m` | See below | `figs/stats/ancova/` |
| `plot_cluster_avg_conv.py` | `dataset`: `NEMOS` | `figs/cluster_avg/` |
| `plot_corr_apexp_neuro_conv.py` | `dataset`: `NEMOS`<br>`var`: `mmse_extended`, `LM_delayed_units` | `figs/neuropsycho/` |

Settings for `plot_cbpt_conv.m`:

```matlab
config.path.stats = fullfile('..', '..', 'results', 'stats', 'ttest');
config.path.figs  = fullfile('..', '..', 'figs', 'stats', 'ttest');
config.path.patt  = 'stats_ttest_NEMOS_MCIstable-MCIconv_<date>.mat';
```

### Figure 7

| Script | Output |
|---|---|
| `plot_ridgeline_apexp.py` | `figs/all_brain/` |
| `plot_ridgeline_apexp_conv.py` | `figs/all_brain/` |

## Citation

If you use this code, please cite:

```bibtex
@article{[citation_key],
  title   = {[Paper title]},
  author  = {[Authors]},
  journal = {[Journal]},
  year    = {[Year]},
  doi     = {[DOI]}
}
```

## License

The code in this repository is released under the GNU General Public License v3.0. See [`LICENSE`](LICENSE.txt) for details.
 
The license covers the code only. The data are not included and are shared only under a data use agreement (see [Getting the data](#getting-the-data)).

## Contact

For questions about the code or data, contact Cristina Gil Ávila (cgilavila@ucm.es), Universidad Complutense de Madrid, or open an issue in this repository.
