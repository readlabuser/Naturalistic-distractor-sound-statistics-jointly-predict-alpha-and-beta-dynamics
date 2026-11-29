## Part of code created for Manuscript titled:
#  "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
# Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
#
# Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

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
nthr <- max(1L, parallel::detectCores() - 1L)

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
    Stat_z = as.numeric(scale(Stat)),
    Dist_z = as.numeric(scale(Dist)),
    Digit   = ((Trial - 1) %% 3) + 1,
    TrialID = factor(paste(Subject, ceiling(Trial / 3), sep = "_")),
    Stim    = factor(ceiling(Trial / 3)),
    Item    = factor(Trial)
  )
source("./utils/itemperm.R")
source("./utils/pfigs.R")

# Output directory
out_dir <- "./preprocessed2/R_exports"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

f_null <- TRF ~ Digit + s(Time, k = 60) + s(Time, Subject, bs = "fs", m = 1) + s(Stim, bs = "re")
f_stat <- TRF ~ Digit + s(Time, k = 60) + s(Time, Subject, bs = "fs", m = 1) + s(Stim, bs = "re") +
  ti(Time, by = Stat_z, k = 60) + s(Time, Subject, by = Stat_z, bs = "fs", m = 1, k = 10)
f_cs   <- TRF ~ Digit + s(Time, k = 60) + s(Time, Subject, bs = "fs", m = 1) + s(Stim, bs = "re") +
  ti(Time, by = Stat_z, k = 60) + s(Time, Subject, by = Stat_z, bs = "fs", m = 1, k = 10) +
  ti(Time, by = Dist_z, k = 60) + s(Time, Subject, by = Dist_z, bs = "fs", m = 1, k = 10)
re_labels <- function(m) {
  r <- Filter(function(sm) inherits(sm, "random.effect") || inherits(sm, "fs.interaction"), m$smooth)
  vapply(r, function(sm) sm$label, character(1))
}
stat_levels <- quantile(dat$Stat_z, probs = c(.05, .5, 0.95), na.rm = TRUE)
newdat <- tidyr::crossing(
  Time = seq(min(dat$Time), max(dat$Time), length.out = 200),
  Stat_z = stat_levels
) %>%
  mutate(
    Subject = levels(dat$Subject)[1],
    StatLevel = factor(round(Stat_z, 2)),
    Digit   = 2,
    TrialID = levels(dat$TrialID)[1],
    Stim    = levels(dat$Stim)[1],
    Item    = levels(dat$Item)[1],
    Dist_z  = 0
  )
dist_levels <- quantile(dat$Dist_z, probs = c(.05, .5, 0.95), na.rm = TRUE)
newdat2 <- newdat %>% dplyr::distinct(Time, .keep_all = TRUE) %>% dplyr::select(-Dist_z, -StatLevel) %>%
  dplyr::mutate(Stat_z = 0) %>% tidyr::crossing(Dist_z = dist_levels) %>% dplyr::mutate(DistLevel = factor(round(Dist_z, 2)))

simband <- function(m, var, nsim = 5000, nfam = 1, tgrid = bandgrid()) {
  set.seed(20261031)
  nd0 <- data.frame(Time = tgrid, Subject = levels(dat$Subject)[1], Stim = levels(dat$Stim)[1],
                    TrialID = levels(dat$TrialID)[1], Item = levels(dat$Item)[1], Digit = 2, Stat_z = 0, Dist_z = 0)
  nd1 <- nd0; nd1[[var]] <- 1
  X <- predict(m, nd1, type = "lpmatrix", discrete = FALSE) -
       predict(m, nd0, type = "lpmatrix", discrete = FALSE)
  for (sm in m$smooth) if (sm$label %in% re_labels(m)) X[, sm$first.para:sm$last.para] <- 0
  keep <- which(colSums(abs(X)) > 0); X <- X[, keep, drop = FALSE]
  V <- if (!is.null(m$Vc)) m$Vc else m$Vp
  V <- V[keep, keep, drop = FALSE]
  beta <- as.numeric(X %*% coef(m)[keep]); se <- sqrt(rowSums((X %*% V) * X))
  tw   <- testwin(); inw <- tgrid >= tw[1] - 1e-9 & tgrid <= tw[2] + 1e-9
  crt  <- tgrid %in% bandgrid(full = FALSE)
  dev  <- X[crt, , drop = FALSE] %*% t(mgcv::rmvn(nsim, rep(0, length(keep)), V))
  maxz <- apply(abs(dev / se[crt]), 2, max)
  crit  <- as.numeric(quantile(maxz, 0.95, type = 8))
  critF <- as.numeric(quantile(maxz, 1 - 0.05 / nfam, type = 8))
  data.frame(Var = var, Time = tgrid, beta = beta, se = se, crit = crit,
             lower = beta - crit * se, upper = beta + crit * se,
             crit_family = critF, lower_family = beta - critF * se, upper_family = beta + critF * se,
             p_global = mean(maxz >= max(abs(beta[crt] / se[crt]))), cov_type = ifelse(is.null(m$Vc), "Vp", "Vc"),
             tested = inw)
}
sig_windows <- function(b, lo = "lower", hi = "upper") {
  if ("tested" %in% names(b)) b <- b[is.na(b$tested) | b$tested, , drop = FALSE]
  sig <- b[[lo]] > 0 | b[[hi]] < 0; r <- rle(sig); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  w <- which(r$values)
  if (!length(w)) return(data.frame(Var = b$Var[1], from = NA, to = NA, sign = NA))
  data.frame(Var = b$Var[1], from = b$Time[s[w]], to = b$Time[e[w]],
             sign = ifelse(b$beta[s[w]] > 0, "positive", "negative"))
}

lite <- function(m, with_pred = FALSE, bands = character(0), newd = NULL) {
  s <- summary(m, re.test = FALSE)
  out <- list(AIC = AIC(m), BIC = BIC(m), logLik = as.numeric(logLik(m)), edf = sum(m$edf),
              s.table = s$s.table, p.table = s$p.table, r.sq = s$r.sq, dev.expl = s$dev.expl,
              scale = s$scale, formula = deparse(formula(m)), family = m$family$family,
              gcv.ubre = m$gcv.ubre)
  if (with_pred) {
    out$pred <- predict(m, newdata = newdat, se.fit = TRUE, unconditional = FALSE,
                        exclude = re_labels(m), discrete = FALSE)
  }
  if (!is.null(newd)) out$pred2 <- predict(m, newdata = newd, se.fit = TRUE, unconditional = FALSE,
                                          exclude = re_labels(m), discrete = FALSE)
  if (length(bands)) out$bands <- do.call(rbind, lapply(bands, function(v) simband(m, v)))
  out
}

TW <- testwin()
P <- list(
  itemperm(dat, "TRF", "Stat_z", twin = TW),
  itemperm(dat, "TRF", "Stat_z", nuis = "Dist_z", twin = TW),
  itemperm(dat, "TRF", "Dist_z", nuis = "Stat_z", twin = TW))
PB <- list(
  itemperm(dat, "TRF", "Stat_z", twin = TW, baseline = c(-Inf, -1e-9)),
  itemperm(dat, "TRF", "Stat_z", nuis = "Dist_z", twin = TW, baseline = c(-Inf, -1e-9)),
  itemperm(dat, "TRF", "Dist_z", nuis = "Stat_z", twin = TW, baseline = c(-Inf, -1e-9)))

m0 <- bam(f_null, data = dat, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = nthr)
rho <- max(0, min(as.numeric(acf(resid(m0), plot = FALSE)$acf[2]), 0.95))
rm(m0); gc()

mdl0 <- lite(bam(f_null, data = dat, family = scat(), method = "fREML",
  discrete = TRUE, nthreads = nthr, rho = rho, AR.start = dat$ARStart))

mdl <- lite(bam(f_stat, data = dat, family = scat(), method = "fREML",
  discrete = TRUE, nthreads = nthr, rho = rho, AR.start = dat$ARStart), with_pred = TRUE,
  bands = "Stat_z")

mdl2 <- lite(bam(f_cs, data = dat, family = scat(), method = "fREML",
  discrete = TRUE, nthreads = nthr, rho = rho, AR.start = dat$ARStart), with_pred = TRUE, bands = c("Stat_z", "Dist_z"),
  newd = newdat2)

pred <- mdl$pred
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
  slice_head(n = 15) %>%
  ungroup() %>%
  select(Subject, Trial)

dat_diag <- dat %>%
  semi_join(keep_trials, by = c("Subject","Trial")) %>%
  arrange(Subject, Trial, Time)

mdl_diag <- bam(
  TRF ~ Digit + s(Time, k = 80) + s(Time, Subject, bs = "fs", m = 1) + s(Stim, bs = "re") +
    ti(Time, by = Stat_z, k = 80) + s(Time, Subject, by = Stat_z, bs = "fs", m = 1, k = 10),
  data = dat_diag,
  family = scat(),
  method = "fREML",
  discrete = TRUE, nthreads = nthr,
  rho = rho,
  AR.start = dat_diag$ARStart
)

# Simulate residuals
sim <- simulateResiduals(fittedModel = mdl_diag, n = 100)

# PPC-like density overlay (visual subset only)
y_obs <- sim$observedResponse
sim_mat <- sim$simulatedResponse
y_rep <- if (nrow(sim_mat) == length(y_obs)) t(sim_mat) else sim_mat

idx <- sample(seq_len(nrow(y_rep)), min(50, nrow(y_rep)))
obs_idx <- sample(seq_len(length(y_obs)), min(20000, length(y_obs)))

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

# (2) Mean + SE for the three plotted TRF responses
trf_export <- plot_df %>%
  dplyr::mutate(
    ci_lo = fit - 1.96 * se.fit,
    ci_hi = fit + 1.96 * se.fit
  ) %>%
  dplyr::arrange(Stat_z, Time)

readr::write_csv(trf_export, file.path(out_dir, "GED_TRF_curves_long.csv"))
if (!is.null(mdl2$pred2)) readr::write_csv(newdat2 %>% dplyr::mutate(fit = as.numeric(mdl2$pred2$fit),
  se.fit = as.numeric(mdl2$pred2$se.fit), ci_lo = fit - 1.96 * se.fit, ci_hi = fit + 1.96 * se.fit) %>%
  dplyr::arrange(Dist_z, Time), file.path(out_dir, "GED_TRF_curves_CS_long.csv"))
if (!is.null(mdl2$pred)) readr::write_csv(newdat %>% dplyr::mutate(fit = as.numeric(mdl2$pred$fit),
  se.fit = as.numeric(mdl2$pred$se.fit), ci_lo = fit - 1.96 * se.fit, ci_hi = fit + 1.96 * se.fit) %>%
  dplyr::arrange(Stat_z, Time), file.path(out_dir, "GED_TRF_curves_SI_joint_long.csv"))

# optional wide format (easy MATLAB plotting)
trf_export_wide <- trf_export %>%
  dplyr::select(Time, StatLevel, fit, se.fit, ci_lo, ci_hi) %>%
  tidyr::pivot_wider(
    names_from = StatLevel,
    values_from = c(fit, se.fit, ci_lo, ci_hi),
    names_glue = "{.value}_{StatLevel}"
  )

# (3) Model summary tables
sm <- mdl
ll <- mdl$logLik
aic_val <- mdl$AIC

model_overview <- tibble::tibble(
  model = "mdl",
  formula = paste(mdl$formula, collapse = " "),
  family = mdl$family,
  n_obs = nrow(dat),
  n_subject = nlevels(dat$Subject),
  n_subject_trial = dplyr::n_distinct(dat$Subject, dat$Trial),
  rho = as.numeric(rho)[1],
  r_sq = as.numeric(sm$r.sq)[1],
  dev_expl = as.numeric(sm$dev.expl)[1],
  scale = as.numeric(sm$scale)[1],
  logLik = as.numeric(ll)[1],
  AIC = as.numeric(aic_val)[1],
  REML_score = if (is.null(mdl$gcv.ubre)) NA_real_ else as.numeric(mdl$gcv.ubre)[1]
)

drop_p <- function(s) as.data.frame(s)
smooth_table <- tibble::rownames_to_column(drop_p(sm$s.table), var = "term")
param_table  <- tibble::rownames_to_column(as.data.frame(sm$p.table), var = "term")

readr::write_csv(model_overview, file.path(out_dir, "GED_model_overview.csv"))
readr::write_csv(smooth_table,  file.path(out_dir, "GED_model_smooth_terms.csv"))
readr::write_csv(param_table,   file.path(out_dir, "GED_model_param_terms.csv"))

cmp <- tibble::tibble(
  model  = c("null (eq.7)", "stationarity (eq.8)", "stationarity + cosine similarity"),
  AIC    = c(mdl0$AIC, mdl$AIC, mdl2$AIC),
  BIC    = c(mdl0$BIC, mdl$BIC, mdl2$BIC),
  logLik = c(mdl0$logLik, mdl$logLik, mdl2$logLik),
  edf    = c(mdl0$edf, mdl$edf, mdl2$edf)
)
readr::write_csv(cmp, file.path(out_dir, "GED_model_comparison.csv"))
readr::write_csv(tibble::rownames_to_column(drop_p(mdl2$s.table), var = "term"),
                 file.path(out_dir, "GED_model2_smooth_terms.csv"))
readr::write_csv(tibble::rownames_to_column(as.data.frame(mdl2$p.table), var = "term"),
                 file.path(out_dir, "GED_model2_param_terms.csv"))
print(cmp); print(mdl$p.table); print(mdl2$p.table)
cat("\nModel T smooth terms (valid smooth-term p for the SI/CS curves):\n"); print(mdl$s.table); print(mdl2$s.table)

bands <- dplyr::bind_rows(cbind(Model = "stationarity", mdl$bands),
                          cbind(Model = "stationarity + cosine similarity", mdl2$bands))
bands$note <- "model T: conservative (0/500 false positives); reported windows = shuffle test"
readr::write_csv(bands, file.path(out_dir, "GED_beta_simultaneous_bands.csv"))
win <- do.call(rbind, lapply(split(bands, list(bands$Model, bands$Var), drop = TRUE),
                             function(b) cbind(Model = b$Model[1], sig_windows(b), p_global = b$p_global[1],
                                               crit = b$crit[1], cov_type = b$cov_type[1])))
readr::write_csv(win, file.path(out_dir, "GED_beta_significant_windows.csv"))
print(win)

pm <- c("stationarity", "stationarity + cosine similarity", "stationarity + cosine similarity")
pw <- do.call(rbind, Map(function(x, m) cbind(Model = m, x$windows), P, pm))
pw$p_Holm_within_model <- ave(pw$p_uncorrected, pw$Model, FUN = function(p) p.adjust(p, "holm"))
readr::write_csv(pw, file.path(out_dir, "GED_itemperm_windows.csv"))
readr::write_csv(do.call(rbind, Map(function(x, m) cbind(Model = m, x$curve), P, pm)),
                 file.path(out_dir, "GED_itemperm_curves.csv"))
cat("\nItem-level shuffle test (main test):\n"); print(pw)

figs <- list(
  list(key = "SI",        b = subset(mdl$bands,  Var == "Stat_z"), i = 1, lab = "Stationarity (SI)"),
  list(key = "SI_givenCS", b = subset(mdl2$bands, Var == "Stat_z"), i = 2, lab = "SI given CS"),
  list(key = "CS_givenSI", b = subset(mdl2$bands, Var == "Dist_z"), i = 3, lab = "Cosine similarity (CS) given SI"))
for (f in figs) {
  w <- subset(pw, Model == pm[f$i] & Var == P[[f$i]]$windows$Var[1])
  w$p_holm <- w$p_Holm_within_model
  ggsave(file.path(out_dir, sprintf("GED_%s_Tcurve.png", f$key)),
         fig_T(f$b, w, paste("TRF:", f$lab), "TRF change per +1 SD (a.u.)"), width = 7, height = 4.5, dpi = 300)
  ggsave(file.path(out_dir, sprintf("GED_%s_Pcurve.png", f$key)),
         fig_P(P[[f$i]]$curve, w, paste("TRF:", f$lab)), width = 7, height = 4.5, dpi = 300)
  wt <- P[[f$i]]$windows_tfce; names(wt)[names(wt) == "p_min"] <- "p_uncorrected"
  ggsave(file.path(out_dir, sprintf("GED_%s_PcurveTFCE.png", f$key)),
         fig_P(P[[f$i]]$curve, wt, paste("TRF:", f$lab, "(TFCE windows, sensitivity)")), width = 7, height = 4.5, dpi = 300)
}

glob <- do.call(rbind, Map(function(x, m) cbind(Model = m, x$global), P, pm))
readr::write_csv(glob, file.path(out_dir, "GED_itemperm_global.csv"))
wtf  <- do.call(rbind, Map(function(x, m) cbind(Model = m, x$windows_tfce), P, pm))
readr::write_csv(wtf, file.path(out_dir, "GED_itemperm_TFCE_windows.csv"))
cat("\nSensitivity -- global (window-average) shuffle test:\n"); print(glob)
cat("\nSensitivity -- TFCE windows:\n"); print(wtf)

pwB <- do.call(rbind, Map(function(x, m) cbind(Model = m, x$windows), PB, pm))
pwB$p_Holm_within_model <- ave(pwB$p_uncorrected, pwB$Model, FUN = function(p) p.adjust(p, "holm"))
readr::write_csv(pwB, file.path(out_dir, "GED_itemperm_windows_baselined.csv"))
cat("\nSensitivity -- shuffle test after subtracting each sound's pre-digit mean:\n")
print(pwB[, c("Model", "Var", "from", "to", "sign", "p_uncorrected", "p_Holm_within_model")])
