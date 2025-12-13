# Naturalistic Distractor Sound Statistics Jointly Shape Alpha and Beta Dynamics, Evoked Response Potentials, and Speech-in-Noise Performance

This repository contains analysis and figure-generation code for the manuscript:

> Harlow, T.J.†, Almotwaly, L.†, Viswanath, A.M., Chrobak, J.J., & Read, H.L.  
> **Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise performance.**  
> (Manuscript submitted to *The Journal of Neuroscience*)
†Shared first authors.

The project combines a naturalistic speech-in-noise task with 64-channel EEG to test how **trial-by-trial background sound statistics** — acoustic stationarity and foreground–background cosine similarity. If you use this code in your work, please cite the manuscript above once published.

## Repository contents

The repo is organized around the major analyses reported in the paper, with the provded scripts being located in the "Scripts" content folder. Given the size of raw and preprocessed data, this are not provided at present. However, they are readily available by contacting first authors: tylor.harlow@uconn.edu & laila.almotwaly@uconn.edu

### Key MATLAB analysis scripts

- **`FindOutliers.m`**  
  Loads behavioral data, applies inclusion/exclusion criteria, and computes per-subject and per-condition performance (proportion correct) in the digit-in-noise task. Used to identify low-performing subjects and summarize the behavioral effects reported in Table 1 and Table 2.

- **`ForegroundOnsets.m`**  
  Verifies the **jittered onset times** of the three foreground digits on each trial. Extracts foreground envelopes, detects onset/offset peaks, and reproduces the onset distributions shown in Fig. 1C.

- **`AllSpectrograms.m`**  
  Computes **broadband time–frequency spectrograms**  using mortlet wavelets for background-locked EEG, including:
  - Total, evoked, and induced power,
  - Spectrograms averaged over subjects and conditions,
  - Time windows corresponding to the “background only” and “divided attention” periods.  
  This script underlies the broadband spectrogram panels in Fig. 3 and Fig. 5.

- **`ForegroundSpectrograms.m`**  
  Computes **digit-locked spectrograms** for EEG activity aligned to foreground digit onsets, separated by background statistics as needed. Used to visualize the alpha/beta/theta dynamics surrounding digit onsets (Fig. 5).

- **`AlphaBetaFOOOF.m`**  
  Runs **spectral parametrization** (FOOOF) on single-subject EEG data to separate periodic alpha/beta peaks from the aperiodic 1/f component.  
  - Estimates aperiodic exponent and band-limited power for each channel,
  - Exports detrended alpha and beta power used in Fig. 4 (left/right hemisphere comparisons).

- **`GetTRFs.m`**  
  Uses the **mTRF Toolbox** (Crosse et al., 2016) to estimate temporal response functions (TRFs) mapping background and foreground sound envelopes to EEG:
  - Computes lag-embedded stimulus matrices,
  - Performs ridge regression with leave-one-out cross-validation to select λ,
  - Saves background and foreground TRFs for later analysis and plotting (Fig. 7).

- **`GEDbyTRF3.m`**  
  Implements **stimulus-informed spatial filtering** via generalized eigendecomposition (GED) using TRF-predicted EEG activity:
  - Constructs covariance matrices for stimulus-predicted vs broadband EEG,
  - Solves the generalized eigenvalue problem to obtain spatial weights,
  - Applies the leading GED component to trial-wise EEG to obtain **single-trial, stimulus-informed “source” time series** (Fig. 8A).

- **`ERDtoN300.m`**  
  Extracts **single-trial summary measures** for:
  - Left-hemispheric alpha and beta desynchronization (ERD) in defined post-digit windows,
  - Stimulus-informed N300 component amplitude from the GED-projected time series.  
  Outputs the trial-wise data used in the linear mixed-effects models relating beta ERD → N300 and N300 → alpha ERD (Table 3).

### R scripts

- **`AlphaBetaGAMM.R`**  
  Fits **generalized additive mixed-effects models (GAMMs)** relating:
  - Time-resolved alpha and beta power (left/right clusters),
  - Stimulus-informed ERP amplitudes,  
  to **background stationarity (SI)** and **cosine similarity (CS)**.  

  The script uses `mgcv::bam()` with:
  - Smooths over time,
  - Factor-smooths for subjects (`bs = 'fs'`),
  - `by = Stat` and `by = Dist` terms for stationarity and similarity.  

  It outputs model summaries and predictions used in Fig. 6 and Fig. 8B–C.

---

## Dependencies

### MATLAB
- MATLAB R202x (tested with R2024b)
- Toolboxes:
  - Signal Processing Toolbox (recommended)
  - Statistics and Machine Learning Toolbox (for `kmeans`, etc.)
- External toolboxes / code:
  - **EEGLAB** (for preprocessing & ICA, not fully included here)
  - **FOOOF** MATLAB/Python wrapper (for spectral parametrization)
  - **mTRF Toolbox** (Crosse et al., 2016) for TRF estimation
  - In-lab functions for processing data, located in the "Utilities" folder
    
### R
- R (≥ 4.0 recommended)
- Packages:
  - `mgcv`
  - `tidyverse`
  - `modelr`
  - `DHARMa`
  - `ggplot2`
  - `egg`
  - `bayesplot`
  - `readr`
