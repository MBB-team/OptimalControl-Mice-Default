# README

# **When mice think twice: optimal control explains when and how mice overcome default biases**

---

This repository contains the MATLAB code and data used in :

> When mice think twice: optimal control explains when and how mice overcome default biases
K. Barc, C. Schreiweis, M. Euvrard, J. Mattout, E. Burguière, J. Daunizeau
bioRxiv 2023.01.04.522806; doi: [https://doi.org/10.1101/2023.01.04.522806](https://doi.org/10.1101/2023.01.04.522806)
> 

## Repository structure

```matlab
.
├── README.md
├── stat_analyses/          # Data preprocessing and statistical analyses
├── model_analyses/         # MDP specification, simulations and model fitting
├── data/
│   ├── DECIMOTIV_wt_20220705.xlsx #raw dataset, used as input to stat. analyses
│   ├── summary_data_table_allvalid_v3.mat #summary table, for model fitting
│   ├── preprocessing/       # Preprocessed, filtered and corrected data
└── VBA_04122024/            # VBA toolbox snapshot used for the analyses:
```

## `stat_analyses/` — Data preprocessing and model-free statistical analyses

The statistical analyses use mouse-level estimates and group-level general linear model (GLM) contrasts, including t- and F-tests. The preprocessing and analysis scripts expose flags for selecting trial subsets and RT corrections. Congruent trials are those on which the cue and the default favor the same response; incongruent trials are those on which they favor opposite responses.

### Running the analyses

### 1. Data preprocessing

Execute the following scripts in order:

```matlab
preprocess_and_organize_data
filter_and_correct_data
```

Before running preprocessing, ensure that the Excel filename in `preprocess_and_organize_data.m` refers to `data/DECIMOTIV_wt_20220705.xlsx`.

`filter_and_correct_data.m` must be run with the trial-selection and correction flags corresponding to the datasets required by each downstream analysis. In particular, the main model-free scripts select valid, valid-following, non-corrective and non-ambiguous-difficulty trials by default. To regenerate those files, enable `only_valid_flag`, `only_prevalid_flag`, `only_non_corrective_flag` and `exclude_max_difficulty_flag`, as well as the mean and cue-side RT corrections where required. The extended global analysis additionally requires filtered datasets containing all selected trials and corrective trials separately.

### 2. Model-free behavioral and statistical analyses

With the appropriate preprocessed datasets available, execute the desired scripts individually:

```matlab
analyze_global_dynamics
analyze_all_global_dynamics
analyze_interference_effects
analyze_motivational_interference_effects
analyze_RT_response_effects
```

The scripts compute experimental behavioral summaries, and perform statistical tests.

## `model_analyses/` — Computational model

The model describes decision-making as an optimal stopping problem in which the expected benefit of further evidence accumulation is balanced against the cost of continued processing. It incorporates a default response preference and allows the optimal policy to depend on reward and evidence strength.

### Running the computational model analyses

Open `demo_maxVal.m` in MATLAB and run its sections in sequence. The initial sections display example value functions and optimal stopping thresholds, and simulate behavior under different reward and evidence conditions. The later sections implement empirical Bayesian model inversion, using `summary_data_table_allvalid_v3.mat` .

The simulation sections can be used independently of empirical model fitting. Model inversion requires the complete VBA dependencies and `read_summaryTable.m`

## `data/` — Datasets and analysis outputs

## `VBA_04122024/` — Variational Bayesian Analysis toolbox

This directory contains the archived version of the [VBA toolbox](https://github.com/MBB-team/VBA-toolbox) used in the analysis. It provides the Bayesian inversion routines as well as statistical and visualization utilities used by the repository. The bundled snapshot should be preferred over a different toolbox version when reproducing the analyses.

### Requirements and setup

- MATLAB 2025b.
- MATLAB Statistics and Machine Learning Toolbox is recommended for the statistical and percentile-based routines, including legacy functions such as `nanmean` and `nanstd` where applicable.
- The supplied VBA toolbox and any additional analysis helpers (including `GLM_contrast`, `sign_star_fun`, `VBA_plotxy`, `sig`, `vec` and `getSubplots`) must be available on the MATLAB path.

Set MATLAB’s current folder to the repository root and add the code directories to the path:

```matlab
% Run from the repository root
addpath(fullfile(pwd, 'stat_analyses'));
addpath(fullfile(pwd, 'model_analyses'));
addpath(genpath(fullfile(pwd, 'VBA_04122024')));
```

Keep the current folder at the repository root when executing the scripts, since many input and output paths are relative to that directory.

<em>Repository created and edited by K. Barc.</em>
