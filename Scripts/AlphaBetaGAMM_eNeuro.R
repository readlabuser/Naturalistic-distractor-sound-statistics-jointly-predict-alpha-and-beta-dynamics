## Part of code created for Manuscript titled:
#  "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
# Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
#
# Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

# Load in packages
library(mgcv)
library(tidyverse)
library(modelr)
library(dplyr)
library(ggplot2)
library(DHARMa)
library(egg)
library(bayesplot)
library(readr)

# Set current directory
setwd("/Applications/Toolbox/DIN")
nthr <- max(1L, parallel::detectCores() - 1L)

# Load in data
data <- read_csv('./preprocessed2/AlphaBetaGAMM_eNeuro.csv', show_col_types = FALSE)
data$Subject <- gsub("sub_","",data$Subject)
data$Subject <- as.factor(data$Subject)
data$ARStart <- as.logical(data$ARStart)
data <- data %>%
  arrange(Subject, Trial, Time) %>%
  mutate(
    Stat_z = as.numeric(scale(Stat)),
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

# ----------------- #

ab_out <- function(x) file.path(out_dir, paste0("AlphaBeta_", x))

stat_levels <- quantile(data$Stat_z, probs = c(.05,.5,.95), na.rm = TRUE)
grid_stat <- tidyr::expand_grid(
  Time    = seq(-0.25, 0.700, length.out = 150),
  Stat_z  = stat_levels,
  Subject = levels(data$Subject)[1],
  Digit   = 2,
  TrialID = levels(data$TrialID)[1],
  Stim    = levels(data$Stim)[1],
  Item    = levels(data$Item)[1]
)
re_labels <- function(m) {
  r <- Filter(function(sm) inherits(sm, "random.effect") || inherits(sm, "fs.interaction"), m$smooth)
  vapply(r, function(sm) sm$label, character(1))
}
simband <- function(m, nsim = 5000, nfam = length(bands), tgrid = bandgrid()) {
  set.seed(20261031)
  nd0 <- data.frame(Time = tgrid, Subject = levels(data$Subject)[1], Stim = levels(data$Stim)[1],
                    TrialID = levels(data$TrialID)[1], Item = levels(data$Item)[1], Digit = 2, Stat_z = 0)
  nd1 <- nd0; nd1$Stat_z <- 1
  X <- predict(m, nd1, type = "lpmatrix", discrete = FALSE) - predict(m, nd0, type = "lpmatrix", discrete = FALSE)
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
  data.frame(Time = tgrid, beta = beta, se = se, crit = crit, lower = beta - crit * se, upper = beta + crit * se,
             crit_family = critF, lower_family = beta - critF * se, upper_family = beta + critF * se,
             p_global = mean(maxz >= max(abs(beta[crt] / se[crt]))), cov_type = ifelse(is.null(m$Vc), "Vp", "Vc"),
             tested = inw, stringsAsFactors = FALSE)
}
sig_windows <- function(b, lo, hi) {
  if ("tested" %in% names(b)) b <- b[is.na(b$tested) | b$tested, , drop = FALSE]
  sig <- b[[lo]] > 0 | b[[hi]] < 0; r <- rle(sig); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  w <- which(r$values)
  if (!length(w)) return(data.frame(from = NA, to = NA, sign = NA))
  data.frame(from = b$Time[s[w]], to = b$Time[e[w]], sign = ifelse(b$beta[s[w]] > 0, "positive", "negative"))
}
lite_ab <- function(m, with_pred = FALSE) {
  s <- summary(m, re.test = FALSE)
  out <- list(AIC = AIC(m), logLik = as.numeric(logLik(m)), s.table = s$s.table, p.table = s$p.table,
              dev.expl = s$dev.expl, r.sq = s$r.sq)
  if (with_pred) {
    out$pred <- predict(m, newdata = grid_stat, unconditional = TRUE, se.fit = TRUE,
                        exclude = re_labels(m), discrete = FALSE)
    out$band <- simband(m)
  }
  class(out) <- "gamlite"
  out
}
summary.gamlite <- function(object, ...) object
AIC.gamlite     <- function(object, ...) object$AIC
logLik.gamlite  <- function(object, ...) object$logLik
predict.gamlite <- function(object, ...) object$pred
anova.gamlite   <- function(object, ...) object$anova

fit_band <- function(y) {
  f0 <- as.formula(paste(y, "~ Digit + s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Stim,bs='re')"))
  f1 <- as.formula(paste(y, "~ Digit + s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Stim,bs='re') +",
                         "ti(Time,by=Stat_z,k=60) + s(Time,Subject,by=Stat_z,bs='fs',m=1,k=10)"))
  m0   <- bam(f0, data = data, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = nthr)
  rho  <- max(0, min(as.numeric(acf(resid(m0), plot = FALSE)$acf[2]), 0.95))
  rm(m0); gc()
  base <- bam(f0, data = data, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = nthr,
              rho = rho, AR.start = data$ARStart)
  stat <- bam(f1, data = data, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = nthr,
              rho = rho, AR.start = data$ARStart)
  av     <- anova(base, stat, test = "Chisq")
  base_l <- lite_ab(base); base_l$anova <- av
  stat_l <- lite_ab(stat, with_pred = TRUE)
  rm(base, stat); gc()
  list(rho = rho, base = base_l, stat = stat_l)
}

bands <- c("AlphaL", "AlphaR", "Beta")

PAB <- lapply(bands, function(b) itemperm(data, b, "Stat_z", twin = testwin()))
sndT <- read_csv("./preprocessed2/DigitTiming.csv", show_col_types = FALSE) %>% distinct(Trial, BackSound)
bsL  <- sort(unique(sndT$BackSound))
dataS <- data %>% mutate(Dist_z = as.numeric(scale(Dist)),
                         BackSound = factor(sndT$BackSound[match(Trial, sndT$Trial)], levels = bsL))
for (j in 2:length(bsL)) dataS[[paste0("Snd", j)]] <- as.numeric(dataS$BackSound == bsL[j])
sndN <- paste0("Snd", 2:length(bsL))
runsS <- list(list("SI | Sound", "Stat_z", sndN), list("SI | CS + Sound", "Stat_z", c("Dist_z", sndN)),
              list("CS | SI + Sound", "Dist_z", c("Stat_z", sndN)))
PABs <- lapply(bands, function(b) lapply(runsS, function(r)
  itemperm(dataS, b, r[[2]], nuis = r[[3]], twin = testwin())))

res <- list()
for (b in bands) res[[b]] <- fit_band(b)

lvl_order <- sort(unique(round(stat_levels, 2)))
df_stat <- lapply(names(res), function(b) {
  pr <- predict(res[[b]]$stat)
  cbind(grid_stat, fit = as.numeric(pr$fit), se = as.numeric(pr$se.fit)) %>%
    mutate(Level = factor(round(Stat_z, 2), levels = lvl_order), Band = b, Model = "mdl1", Effect = "Stat_z") %>%
    arrange(Level, Time)
}); names(df_stat) <- names(res)

for (b in names(res)) {
  print(ggplot(df_stat[[b]], aes(Time, fit, colour = Level, fill = Level, group = Level)) +
    geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
    geom_line(linewidth = 0.9) +
    labs(title = paste0(b, " ROI: conditional effect of stationarity"), colour = "Stat_z", fill = "Stat_z") +
    theme_minimal(base_size = 12))
}
p_stat <- bind_rows(df_stat) %>%
  ggplot(aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~Band, scales = "free_y") +
  labs(title = "Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)
print(p_stat)
ggsave(ab_out("StatEffect_AllBands.png"), p_stat, width = 8, height = 6, dpi = 300)

# Model comparison: base vs stationarity
cmp <- bind_rows(lapply(names(res), function(b) {
  s0 <- summary(res[[b]]$base); s1 <- summary(res[[b]]$stat)
  tibble(Band = b, Model = c("base", "stat"), AIC = c(AIC(res[[b]]$base), AIC(res[[b]]$stat)),
         logLik = c(as.numeric(logLik(res[[b]]$base)), as.numeric(logLik(res[[b]]$stat))),
         dev_expl = c(s0$dev.expl, s1$dev.expl), r_sq = c(s0$r.sq, s1$r.sq))
})) %>% group_by(Band) %>%
  mutate(delta_AIC = AIC - min(AIC), delta_logLik_vs_base = logLik - logLik[Model == "base"][1]) %>% ungroup()
write_csv(cmp, ab_out("model_comparison_base_vs_stat.csv"))

cmp_anova <- bind_rows(lapply(names(res), function(b)
  rownames_to_column(as.data.frame(anova(res[[b]]$base)), var = "term") %>% mutate(Band = b)))
cmp_anova <- cmp_anova[, setdiff(colnames(cmp_anova), "Pr(>Chi)")]
write_csv(cmp_anova, ab_out("model_comparison_anova_base_vs_stat.csv"))

export_one <- function(df) df %>% mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
for (b in names(res)) write_csv(export_one(df_stat[[b]]), sprintf("./preprocessed2/GED_%s.csv", b))
pred_long <- bind_rows(lapply(df_stat, export_one)) %>%
  select(Band, Model, Effect, Level, Time, Stat_z, fit, se, ci_lo, ci_hi) %>% arrange(Band, Level, Time)
write_csv(pred_long, ab_out("Stat_effect_curves_long.csv"))
pred_wide <- pred_long %>%
  select(Band, Model, Effect, Level, Time, fit, se, ci_lo, ci_hi) %>%
  pivot_wider(names_from = Level, values_from = c(fit, se, ci_lo, ci_hi), names_glue = "{.value}_{Level}")

nR <- length(res)
bandsAB <- dplyr::bind_rows(lapply(names(res), function(b) cbind(Band = b, res[[b]]$stat$band)))
bandsAB$note <- "model T: conservative (0/500 false positives); reported windows = shuffle test"
write_csv(bandsAB, ab_out("beta_simultaneous_bands.csv"))
winAB <- do.call(rbind, lapply(names(res), function(b) {
  x <- res[[b]]$stat$band
  rbind(cbind(Band = b, correction = "none (per ROI)", sig_windows(x, "lower", "upper")),
        cbind(Band = b, correction = sprintf("Bonferroni across %d ROIs", nR), sig_windows(x, "lower_family", "upper_family")))
}))
pg <- sapply(names(res), function(b) res[[b]]$stat$band$p_global[1])
winAB$p_global_uncorrected <- pg[winAB$Band]
winAB$p_global_Holm        <- p.adjust(pg, "holm")[winAB$Band]
write_csv(winAB, ab_out("beta_significant_windows.csv"))
print(winAB)

# Smooth + param terms (base/stat)
terms_of <- function(field) bind_rows(lapply(names(res), function(b) bind_rows(
  rownames_to_column(as.data.frame(summary(res[[b]]$base)[[field]]), var = "term") %>% mutate(Band = b, Model = "base"),
  rownames_to_column(as.data.frame(summary(res[[b]]$stat)[[field]]), var = "term") %>% mutate(Band = b, Model = "stat"))))
smooth_terms <- terms_of("s.table"); param_terms <- terms_of("p.table")
write_csv(smooth_terms, ab_out("model_smooth_terms_base_vs_stat.csv"))
cat("\nModel T smooth terms (valid smooth-term p for ti(Time):Stat_z):\n"); print(smooth_terms)
write_csv(param_terms,  ab_out("model_param_terms_base_vs_stat.csv"))

if (!exists("PABs")) PABs <- NULL
givS <- c("Sound", "CS + Sound", "SI + Sound")
PAll <- list()
for (i in seq_along(bands)) {
  x <- PAB[[i]]; x$Band <- bands[i]; x$given <- "-"; PAll[[length(PAll) + 1]] <- x
  if (!is.null(PABs)) for (j in seq_along(runsS)) {
    x <- PABs[[i]][[j]]; x$Band <- bands[i]; x$given <- givS[j]; PAll[[length(PAll) + 1]] <- x }
}
labP <- function(x, tab) cbind(Band = x$Band, given = x$given, tab)
pwAB <- do.call(rbind, lapply(PAll, function(x) labP(x, x$windows)))
pwAB$p_Holm_across_ROIs <- ave(pwAB$p_uncorrected, pwAB$given, FUN = function(p) p.adjust(p, "holm"))
write_csv(pwAB, ab_out("itemperm_windows.csv"))
write_csv(do.call(rbind, lapply(PAll, function(x) labP(x, x$curve))),
          ab_out("itemperm_curves.csv"))
cat("\nItem-level shuffle test (main test):\n"); print(pwAB)

for (i in seq_along(bands)) {
  b <- bands[i]; w <- subset(pwAB, Band == b & given == "-"); w$p_holm <- w$p_Holm_across_ROIs
  if (b %in% names(res))
    ggsave(ab_out(sprintf("%s_SI_Tcurve.png", b)),
           fig_T(res[[b]]$stat$band, w, paste(b, "ROI: stationarity (SI)"), "Power change per +1 SD SI (a.u.)"),
           width = 7, height = 4.5, dpi = 300)
  ggsave(ab_out(sprintf("%s_SI_Pcurve.png", b)),
         fig_P(PAB[[i]]$curve, w, paste(b, "ROI: stationarity (SI)")), width = 7, height = 4.5, dpi = 300)
  wt <- PAB[[i]]$windows_tfce; names(wt)[names(wt) == "p_min"] <- "p_uncorrected"
  ggsave(ab_out(sprintf("%s_SI_PcurveTFCE.png", b)),
         fig_P(PAB[[i]]$curve, wt, paste(b, "ROI: SI (TFCE windows, sensitivity)")), width = 7, height = 4.5, dpi = 300)
}

globAB <- do.call(rbind, lapply(PAll, function(x) labP(x, x$global)))
globAB$p_Holm_across_ROIs <- ave(globAB$p_uncorrected, globAB$given, FUN = function(p) p.adjust(p, "holm"))
write_csv(globAB, ab_out("itemperm_global.csv"))
wtfAB <- do.call(rbind, lapply(PAll, function(x) labP(x, x$windows_tfce)))
write_csv(wtfAB, ab_out("itemperm_TFCE_windows.csv"))
cat("\nSensitivity -- global (window-average) shuffle test:\n"); print(globAB)
cat("\nSensitivity -- TFCE windows:\n"); print(wtfAB)
