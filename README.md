# Naturalistic Distractor Sound Statistics Jointly Shape Alpha and Beta Dynamics, Evoked Response Potentials, and Speech-in-Noise Task Performance

This repository contains analysis and figure-generation code for the manuscript:

> Harlow, T.J.†, Almotwaly, L.†, Viswanath, A.M., Chrobak, J.J., & Read, H.L.  
> **Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance**  
> (Manuscript submitted to *eNeuro*)  
> †Shared first authors.

The project combines a naturalistic speech-in-noise task with 64-channel EEG to investigate how **background sound statistics** (acoustic stationarity and foreground-background cosine similarity) shape speech-in-noise performance and neural dynamics.

## Repository contents

This repository is organized around two main folders:

- `eNeuro Scripts/` — end-to-end analysis scripts (MATLAB + R)
- `eNeuro utils/` — reusable helper functions used by analysis scripts

Raw and preprocessed participant data are not currently included in this repository.  
For access, contact: **tylor.harlow@uconn.edu**

## `eNeuro Scripts` (current files)

### Preprocessing and QC

| Script | Purpose |
|---|---|
| `ProcessEEG_eNeuro.m` | Loads raw EEG, applies referencing/filtering/ICA setup, and saves cleaned subject files. |
| `CleanICA_eNeuro.m` | Runs ICLabel-based component rejection and finalizes ICA-cleaned datasets. |
| `CheckAlignment_eNeuro.m` | Verifies behavioral trial indices vs usable EEG trials and exports alignment summaries. (`p3dBdatasummary.mat/.csv`). |

### Sound statistics and behavior

| Script | Purpose |
|---|---|
| `SoundProcesses_eNeuro.m` | Computes trial-level cosine-similarity and stationarity-style sound statistics from full foreground/background sounds. |
| `SoundProcessesDigit_eNeuro.m` | Computes digit-window sound statistics for digit-level analyses. |
| `FindOutliers_eNeuro.m` | Computes per-subject/per-condition behavioral performance, performs outlier screening. |
| `PerformanceBinomialRegressionDigit_eNeuro.m` | Fits digit-level binomial mixed-effects model linking performance to sound statistics. |

### TRF + GED pipeline

| Script | Purpose |
|---|---|
| `GetTRFs_eNeuro.m` | Builds background/foreground stimulus features, cross-validates mTRF regularization, trains TRFs. |
| `PlotTRFs_eNeuro.m` | Aggregates and visualizes background/foreground TRFs, LOOCV distributions, and related topographic summaries. |
| `GEDbyTRF_eNeuro.m` | Performs TRF-informed generalized eigendecomposition (GED) to derive subject spatial filters/components. |
| `GEDbyTRFspectrograms_eNeuro.m` | Projects data through GED component and computes evoked/induced time-frequency summaries. |
| `BuildTRFgamm_eNeuro.m` | Builds long-format trial-time tablefor GAMM analyses of GED-projected TRF responses. |
| `UpdatedTRFGAMM_eNeuro.R` | Fits GAMMs for GED-TRF time courses and exports fitted curves, PPC diagnostics, and model-summary CSVs. |

### Alpha/Beta spectral and trial-level modeling

| Script | Purpose |
|---|---|
| `AlphaBetaFOOOF2win_eNeuro.m` | Computes multitaper spectra, removes aperiodic structure with FOOOF, and identifies alpha/beta electrode clusters across time windows. |
| `ClusterSpectrograms_eNeuro.m` | Extracts cluster-based alpha/beta time-frequency features.|
| `AlphaBetaGAMM_eNeuro.R` | Fits GAMMs for cluster-level alpha/beta trajectories vs stationarity, exports prediction/model-comparison tables. |
| `ERDtoN300_eNeuro.m` | Extracts single-trial left alpha/beta ERD and GED-derived N300 metrics, then fits mixed-effects regressions. |

### Other file in folder

| File | Note |
|---|---|
| `PlotTRFs_eNeuro.asv` | Generate resulting figures from TRF analyses. |

## `eNeuro utils` (current files)

### Core utility functions

| Function | Purpose |
|---|---|
| `initialize.m` | Initializes default analysis parameters and processing options. |
| `loadEEG.m` | Loads subject/block EEG data (BrainVision format). |
| `reference.m` | Applies EEG re-referencing and optional detrending. |
| `filterEEG.m` | Resamples/filter-processes EEG and prepares ICA-friendly filtered copy. |
| `runICA.m` | Runs ICA decomposition and stores ICA weights. |
| `cleanICA.m` | Interactive ICLabel-based cleanup helper (component review/rejection). |
| `get_stim_mrkrs.m` | Detects background and foreground stimulus onset markers from stim channel. |
| `epoch.m` | Epochs EEG around background/foreground events and returns ERP/filtered segments. |
| `processSNRTrials.m` | Parses behavioral files and computes trial- or digit-level correctness indices. |
| `GetGoodTrials.m` | Identifies usable vs missing/artifact-contaminated trials. |
| `npperm.m` | Non-parametric permutation testing helper for time-series comparisons. |

### Utility data/support files

| File | Purpose |
|---|---|
| `Channels.mat` | Channel/location support data. |
| `p3dBdatasummary.mat` | Saved trial-alignment summary artifact. |

## Dependencies

### MATLAB

- MATLAB R2024b (or compatible)
- Signal Processing Toolbox
- Statistics and Machine Learning Toolbox
- Audio Toolbox (for `gammatoneFilterBank`)
- EEGLAB (including ICLabel workflow)
- mTRF Toolbox (Crosse et al., 2016)
- FOOOF MATLAB/Python wrapper (Python environment configured in script)

### R

- R >= 4.0
- `mgcv`
- `tidyverse`
- `dplyr`
- `tidyr`
- `modelr`
- `DHARMa`
- `ggplot2`
- `egg`
- `bayesplot`
- `readr`

## Reproducibility notes

- Scripts assume execution from repository root (e.g., `/Applications/Toolbox/DIN`) and use relative paths such as `./data2/`, `./preprocessed2/`, and `./sounds/`.
- Some scripts expect intermediate outputs from earlier steps (TRF, GED, and cluster files).
- Recommended order is: sound statistics -> EEG preprocessing -> TRF estimation -> GED -> alpha/beta clustering -> GAMM/GLME analyses.

## Citation

If you use this code, please cite the manuscript above (or the final published article once available).
