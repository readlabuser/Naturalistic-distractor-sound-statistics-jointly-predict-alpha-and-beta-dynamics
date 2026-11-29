# Naturalistic Distractor Sound Statistics Jointly Predict Alpha and Beta Dynamics, Evoked Response Potentials, and Speech-in-Noise Task Performance

This repository contains analysis and figure-generation code for the manuscript:

> Harlow, T.J.†, Almotwaly, L.†, Viswanath, A.M., Chrobak, J.J., & Read, H.L.  
> **Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance**  
> (Manuscript submitted to *eNeuro*)  
> †Shared first authors.

The project combines a naturalistic speech-in-noise task with 64-channel EEG to investigate how background sound statistics (acoustic stationarity and foreground-background cosine similarity) shape speech-in-noise performance and neural dynamics.

## Repository contents

This repository is organized around two main folders:

- `Scripts/` — contains major analysis scripts (MATLAB + R)
- `utils/` — helper functions used by analysis scripts

Raw and preprocessed participant data are not currently included in this repository.  
For access, contact: **tylor.harlow@uconn.edu and laila.almotwaly@uconn.edu**

## `Scripts` (current files)

### Preprocessing and Quality Check

| Script | Purpose |
|---|---|
| `ProcessEEG_eNeuro.m` | Loads raw EEG, applies referencing/filtering/ICA setup, and saves cleaned subject files. |
| `CleanICA_eNeuro.m` | Runs ICLabel-based component rejection and finalizes ICA-cleaned datasets. |
| `CheckAlignment_eNeuro.m` | Verifies behavioral trial indices vs usable EEG trials, exports alignment summaries (`p3dBdatasummary.mat/.csv`) and the list of excluded participants (`Exclude.mat`). |

### Sound statistics and behavior

| Script | Purpose |
|---|---|
| `SoundProcessesDigit_eNeuro.m` | Computes digit-window sound statistics for digit-level analyses. |
| `FindOutliers_eNeuro.m` | Computes per-subject/per-condition behavioral performance, performs outlier screening. |
| `PerformanceBinomialRegressionDigit_eNeuro.m` | Fits digit-level binomial mixed-effects models linking performance to stationarity and cosine similarity (random effects simplified in a fixed order). |
| `StationarityDistribution_eNeuro.m` | Plots the stationarity distribution of each background sound category. |

### TRF + GED pipeline

| Script | Purpose |
|---|---|
| `GetTRFs_eNeuro.m` | Builds background/foreground stimulus features, cross-validates mTRF regularization, trains TRFs. |
| `PlotTRFs_eNeuro.m` | Aggregates and visualizes background/foreground TRFs, LOOCV distributions, and related topographic summaries. |
| `GEDbyTRF_eNeuro.m` | Performs TRF-informed generalized eigendecomposition (GED) to derive subject spatial filters/components. |
| `GEDbyTRFspectrograms_eNeuro.m` | Projects data through GED component and computes evoked/induced time-frequency summaries. |
| `BuildTRFgamm_eNeuro.m` | Builds long-format trial-time tablefor GAMM analyses of GED-projected TRF responses. |
| `UpdatedTRFGAMM_eNeuro.R` | Fits GAMMs for GED-TRF time courses (stationarity; stationarity + cosine similarity), runs item-level shuffle tests, and exports fitted curves, simultaneous bands, PPC diagnostics, and model-summary CSVs. |
| `TRFShuffleNull_eNeuro.m` | Permutation null for the mTRF LOOCV correlation (shuffled EEG/stimulus pairing). |
| `TRFFigure_eNeuro.m` | Plots foreground and background mTRFs, LOOCV accuracy against the null, inter-subject consistency and topographies. |
| `PlotTRFs_eNeuro.asv` | Generate resulting figures from TRF analyses. |

### Alpha/Beta spectral and trial-level modeling

| Script | Purpose |
|---|---|
| `AlphaBetaFOOOF2win_eNeuro.m` | Computes multitaper spectra, removes aperiodic structure with FOOOF (also saving the aperiodic exponent), and identifies alpha/beta electrode clusters across time windows. |
| `PeriodicTopographies_eNeuro.m` | Plots periodic alpha and beta power and the aperiodic exponent per window. |
| `PeriodicSpectraWindows_eNeuro.m` | Plots periodic spectra and the window comparison for the left alpha, right alpha and central beta clusters. |
| `ClusterSpectrograms_eNeuro.m` | Extracts cluster-based time-frequency features for left and right alpha (midline electrodes excluded) and central beta.|
| `AlphaBetaGAMM_eNeuro.R` | Fits GAMMs for left alpha, right alpha and central beta trajectories vs stationarity, runs item-level shuffle tests, exports prediction/model-comparison tables. |
| `GAMMFigures_eNeuro.m` | Plots the behavioral model curves and the alpha/beta and GED-TRF GAMM results. |
| `ERDtoN300_eNeuro.m` | Extracts digit-level alpha (left and right clusters), central beta and GED-derived N300 metrics, then fits mixed-effects regressions. |

## `utils` (current files)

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
| `digitEpochMap.m` | Maps good trials to their digit epochs by marker. |
| `trfFilter.m` | Returns a subject's TRF-GED spatial filter in microvolt units. |
| `keepIncluded.m` | Keeps the files of included participants. |
| `groupMapSign.m` | Sign-free group map for aligning participants' GED maps. |
| `fitSimplify.m` | Fits a (G)LME and simplifies its random effects in a fixed order. |
| `al_goodplot.m` | Violin and box plots of data distributions. |
| `itemperm.R` | Item-level shuffle test, tested window and band time grid for the GAMM analyses. |
| `pfigs.R` | Plots of GAMM effect curves and shuffle-test t curves. |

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
