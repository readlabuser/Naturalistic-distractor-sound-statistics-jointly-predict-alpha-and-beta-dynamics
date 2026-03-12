## Part of code created for Manuscript titled:
#  "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
# Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
#
# Written Tylor J Harlow 3/12/2026

# Load packages
library(mgcv)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(DHARMa)
library(bayesplot)

# Set current directory
setwd("/Applications/Toolbox/DIN")

# Load and format data
dat <- read_csv("./preprocessed2/GEDgamByTRF_eNeuro.csv", show_col_types = FALSE) %>%
  mutate(
    Subject = factor(gsub("^sub_", "", Subject)),
    Trial   = as.integer(Trial),
    Time    = as.numeric(Time),
    TRF     = as.numeric(TRF),
    Stat    = as.numeric(Stat),
    Dist    = as.numeric(Dist),
    Correct = as.integer(Correct),
    ARStart = as.logical(ARStart)
  ) %>%
  arrange(Subject, Trial, Time) %>%
  mutate(
    Stat_z = as.numeric((Stat)),
    Dist_z = as.numeric((Dist))
  )

# Basic model and get estimated auto-correlations
m0 <- bam(
  TRF ~ s(Time, k = 60) + s(Subject, m = 1,bs = "fs"),
  data = dat, family = gaussian(), method = "fREML", discrete = TRUE
)
rho <- as.numeric(acf(resid(m0), plot = FALSE)$acf[2])
rho <- max(0, min(rho, 0.95))

# Stationarity based-model with t-distributed residuals
mdl <- bam(
  TRF ~ s(Time, k = 60) + s(Time, by = Stat_z, k = 60) + s(Subject,m = 1, bs = "fs"),
  data = dat,
  family = scat(),
  method = "fREML",
  discrete = TRUE,
  rho = rho,
  AR.start = dat$ARStart
)

# Cosine Similarity added-model with t-distributed residuals
mdl2 <- bam(
  TRF ~ s(Time, k = 60) + s(Time, by = Stat_z, k = 60) + s(Time, by = Dist_z, k = 60)+ s(Subject, m = 1,bs = "fs"),
  data = dat,
  family = scat(),
  method = "fREML",
  discrete = TRUE,
  rho = rho,
  AR.start = dat$ARStart
)

# Output directory
out_dir <- "./preprocessed2/R_exports"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Get quantiles of stationarity and cosine similarity levels
stat_levels <- quantile(dat$Stat_z, probs = c(.05, .5, 0.95), na.rm = TRUE)

# Build new data matrix
newdat <- tidyr::crossing(
  Time = seq(min(dat$Time), max(dat$Time), length.out = 200),
  Stat_z = stat_levels
) %>%
  mutate(
    Subject = levels(dat$Subject)[1],
    StatLevel = factor(round(Stat_z, 2))
  )

# Convert to struct for predictions
pred <- predict(
  mdl,
  newdata = newdat,
  se.fit = TRUE,
  unconditional = FALSE,
  exclude = "s(Subject)"
)
plot_df <- newdat %>%
  mutate(
    fit = as.numeric(pred$fit),
    se.fit = as.numeric(pred$se.fit)
  )


# Plot
p1 <- ggplot(plot_df, aes(Time, fit, colour = StatLevel, group = StatLevel)) +
  geom_ribbon(aes(ymin = fit - 1.96 * se.fit, ymax = fit + 1.96 * se.fit, fill = StatLevel),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(x = "Time (s)", y = "TRF (a.u.)", colour = "Stat (z)", fill = "Stat (z)") +
  theme_minimal(base_size = 11)
print(p1)


# DHARMa checks
set.seed(1)

# sample whole trials
keep_trials <- dat %>%
  distinct(Subject, Trial) %>%
  group_by(Subject) %>%
  mutate(.rand = runif(dplyr::n())) %>%
  arrange(.rand, .by_group = TRUE) %>%
  slice_head(n = 15) %>%   # tune 20-60
  ungroup() %>%
  select(Subject, Trial)

dat_diag <- dat %>%
  semi_join(keep_trials, by = c("Subject","Trial")) %>%
  arrange(Subject, Trial, Time)

mdl_diag <- bam(
  TRF ~ s(Time, k = 80) + s(Time, by = Stat_z, k = 80) + s(Subject, bs = "re"),
  data = dat_diag,
  family = scat(),
  method = "fREML",
  discrete = TRUE,
  rho = rho,
  AR.start = dat_diag$ARStart
)

# Simulate residuals
sim <- simulateResiduals(fittedModel = mdl_diag, n = 100)

# PPC-like density overlay (visual subset only)
y_obs <- sim$observedResponse
sim_mat <- sim$simulatedResponse
y_rep <- if (nrow(sim_mat) == length(y_obs)) t(sim_mat) else sim_mat

idx <- sample(seq_len(nrow(y_rep)), min(50, nrow(y_rep)))              # draws
obs_idx <- sample(seq_len(length(y_obs)), min(20000, length(y_obs)))   # observations

p <- bayesplot::ppc_dens_overlay(
  y = y_obs[obs_idx],
  yrep = y_rep[idx, obs_idx, drop = FALSE],
  alpha = 0.20,
  size = 0.35
)
print(p + coord_cartesian(xlim = c(-10, 10)))


# ----------------- # 
# Exports to MATLAB
out_dir <- "./preprocessed2/R_exports"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# (1) PPC outputs: observed + replicated density curves (+ raw subset)
xlim_ppc <- c(-10, 10)
x_grid_n <- 512

# density of observed subset
d_obs <- density(
  y_obs[obs_idx],
  from = xlim_ppc[1], to = xlim_ppc[2], n = x_grid_n, na.rm = TRUE
)
ppc_obs_curve <- tibble::tibble(
  curve = "obs",
  draw = 0L,
  x = d_obs$x,
  density = d_obs$y
)

# density curves for each replicated draw used in the figure
ppc_rep_curve <- dplyr::bind_rows(lapply(seq_along(idx), function(i) {
  d <- density(
    y_rep[idx[i], obs_idx],
    from = xlim_ppc[1], to = xlim_ppc[2], n = x_grid_n, na.rm = TRUE
  )
  tibble::tibble(
    curve = "rep",
    draw = as.integer(i),
    x = d$x,
    density = d$y
  )
}))

ppc_curve_export <- dplyr::bind_rows(ppc_obs_curve, ppc_rep_curve)
readr::write_csv(ppc_curve_export, file.path(out_dir, "GED_PPC_density_curves.csv"))

# optional raw values used for the PPC overlay
ppc_obs_vals <- tibble::tibble(
  obs_id = seq_along(obs_idx),
  source_obs_id = obs_idx,
  y_obs = y_obs[obs_idx]
)
ppc_rep_vals <- tibble::tibble(
  draw = rep(seq_along(idx), each = length(obs_idx)),
  obs_id = rep(seq_along(obs_idx), times = length(idx)),
  source_obs_id = rep(obs_idx, times = length(idx)),
  y_rep = as.vector(t(y_rep[idx, obs_idx, drop = FALSE]))
)

readr::write_csv(ppc_obs_vals, file.path(out_dir, "GED_PPC_observed_values.csv"))
readr::write_csv(ppc_rep_vals, file.path(out_dir, "GED_PPC_replicated_values.csv"))

# (2) Mean + SE for the three plotted TRF responses
trf_export <- plot_df %>%
  dplyr::mutate(
    ci_lo = fit - 1.96 * se.fit,
    ci_hi = fit + 1.96 * se.fit
  ) %>%
  dplyr::arrange(Stat_z, Time)

readr::write_csv(trf_export, file.path(out_dir, "GED_TRF_curves_long.csv"))

# optional wide format (easy MATLAB plotting)
trf_export_wide <- trf_export %>%
  dplyr::select(Time, StatLevel, fit, se.fit, ci_lo, ci_hi) %>%
  tidyr::pivot_wider(
    names_from = StatLevel,
    values_from = c(fit, se.fit, ci_lo, ci_hi),
    names_glue = "{.value}_{StatLevel}"
  )
readr::write_csv(trf_export_wide, file.path(out_dir, "GED_TRF_curves_wide.csv"))

# (3) Model summary tables
sm <- summary(mdl)
ll <- tryCatch(as.numeric(logLik(mdl)), error = function(e) NA_real_)
aic_val <- tryCatch(AIC(mdl), error = function(e) NA_real_)

model_overview <- tibble::tibble(
  model = "mdl",
  formula = deparse(formula(mdl)),
  family = mdl$family$family,
  n_obs = nrow(dat),
  n_subject = nlevels(dat$Subject),
  n_subject_trial = dplyr::n_distinct(dat$Subject, dat$Trial),
  rho = rho,
  r_sq = sm$r.sq,
  dev_expl = sm$dev.expl,
  scale = sm$scale,
  logLik = ll,
  AIC = aic_val,
  REML_score = mdl$gcv.ubre
)

smooth_table <- tibble::rownames_to_column(as.data.frame(sm$s.table), var = "term")
param_table  <- tibble::rownames_to_column(as.data.frame(sm$p.table), var = "term")

readr::write_csv(model_overview, file.path(out_dir, "GED_model_overview.csv"))
readr::write_csv(smooth_table,  file.path(out_dir, "GED_model_smooth_terms.csv"))
readr::write_csv(param_table,   file.path(out_dir, "GED_model_param_terms.csv"))

