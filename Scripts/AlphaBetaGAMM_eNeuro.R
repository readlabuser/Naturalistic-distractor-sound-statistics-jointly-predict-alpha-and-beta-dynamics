## Part of code created for Manuscript titled:
#  "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
# Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
#
# Written Tylor J Harlow 3/12/2026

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

# Load in data
data <- read_csv('/Applications/Toolbox/DIN/preprocessed2/AlphaBetaGAMM_eNeuro.csv', show_col_types = FALSE)
data$Subject <- gsub("sub_","",data$Subject)
data$Subject <- as.factor(data$Subject)
data$ARStart <- as.logical(data$ARStart)
data <- data %>%
  arrange(Subject, Trial, Time) %>%
  mutate(
    Stat_z = as.numeric(Stat)
  )

# Output directory
out_dir <- "/Applications/Toolbox/DIN/preprocessed2/R_exports"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------- #
# Base models (gaussian) for rho estimate

la0 <- bam(lAlpha ~ s(Time,k = 60) + s(Time,Subject,m = 1,bs = 'fs'),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE)
ra0 <- bam(rAlpha ~ s(Time,k = 60) + s(Time,Subject,m = 1,bs = 'fs'),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE)
lb0 <- bam(lBeta  ~ s(Time,k = 60) + s(Time,Subject,m = 1,bs = 'fs'),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE)
fb0 <- bam(fBeta  ~ s(Time,k = 60) + s(Time,Subject,m = 1,bs = 'fs'),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE)

# Unpack autocorrelation estimates
rholA <- max(0, min(as.numeric(acf(resid(la0), plot = FALSE)$acf[2]), 0.95))
rhorA <- max(0, min(as.numeric(acf(resid(ra0), plot = FALSE)$acf[2]), 0.95))
rholB <- max(0, min(as.numeric(acf(resid(lb0), plot = FALSE)$acf[2]), 0.95))
rhofB <- max(0, min(as.numeric(acf(resid(fb0), plot = FALSE)$acf[2]), 0.95))

# ----------------- #
# Base models in scat() for fair comparison (base vs stat)

la_base <- bam(lAlpha ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs'),
               data = data, family = gaussian(), method = "fREML", discrete = TRUE,
               rho = rholA, AR.start = data$ARStart)

ra_base <- bam(rAlpha ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs'),
               data = data, family = gaussian(), method = "fREML", discrete = TRUE,
               rho = rhorA, AR.start = data$ARStart)

lb_base <- bam(lBeta ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs'),
               data = data, family = gaussian(), method = "fREML", discrete = TRUE,
               rho = rholB, AR.start = data$ARStart)

fb_base <- bam(fBeta ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs'),
               data = data, family = gaussian(), method = "fREML", discrete = TRUE,
               rho = rhofB, AR.start = data$ARStart)

# ----------------- #
# Add stationarity effects (mdl1)

la1 <- bam(lAlpha ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Time,by=Stat_z,k=60),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE,
           rho = rholA, AR.start = data$ARStart)

ra1 <- bam(rAlpha ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Time,by=Stat_z,k=60),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE,
           rho = rhorA, AR.start = data$ARStart)

lb1 <- bam(lBeta ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Time,by=Stat_z,k=60),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE,
           rho = rholB, AR.start = data$ARStart)

fb1 <- bam(fBeta ~ s(Time,k=60) + s(Time,Subject,m=1,bs='fs') + s(Time,by=Stat_z,k=60),
           data = data, family = gaussian(), method = "fREML", discrete = TRUE,
           rho = rhofB, AR.start = data$ARStart)

# ----------------- #
# Grid for conditional stationarity effects

stat_levels <- quantile(data$Stat_z, probs = c(.05,.5,.95), na.rm = TRUE)
grid_stat <- tidyr::expand_grid(
  Time    = seq(-0.25, 0.700, length.out = 150),
  Stat_z  = stat_levels,
  Subject = levels(data$Subject)[1]
)

# Get conditional stationarity predictions
pred_la1 <- predict(la1, newdata = grid_stat, unconditional = TRUE, se.fit = TRUE, exclude = c("s(Time,Subject)"))
pred_ra1 <- predict(ra1, newdata = grid_stat, unconditional = TRUE, se.fit = TRUE, exclude = c("s(Time,Subject)"))
pred_lb1 <- predict(lb1, newdata = grid_stat, unconditional = TRUE, se.fit = TRUE, exclude = c("s(Time,Subject)"))
pred_fb1 <- predict(fb1, newdata = grid_stat, unconditional = TRUE, se.fit = TRUE, exclude = c("s(Time,Subject)"))

# Generate dataframes of predictions
lvl_order <- sort(unique(round(stat_levels,2)))

df_la1 <- cbind(grid_stat, fit = as.numeric(pred_la1$fit), se = as.numeric(pred_la1$se.fit)) %>%
  mutate(Level = factor(round(Stat_z,2), levels = lvl_order), Band = "lAlpha", Model = "mdl1", Effect = "Stat_z") %>%
  arrange(Level, Time)

df_ra1 <- cbind(grid_stat, fit = as.numeric(pred_ra1$fit), se = as.numeric(pred_ra1$se.fit)) %>%
  mutate(Level = factor(round(Stat_z,2), levels = lvl_order), Band = "rAlpha", Model = "mdl1", Effect = "Stat_z") %>%
  arrange(Level, Time)

df_lb1 <- cbind(grid_stat, fit = as.numeric(pred_lb1$fit), se = as.numeric(pred_lb1$se.fit)) %>%
  mutate(Level = factor(round(Stat_z,2), levels = lvl_order), Band = "lBeta", Model = "mdl1", Effect = "Stat_z") %>%
  arrange(Level, Time)

df_fb1 <- cbind(grid_stat, fit = as.numeric(pred_fb1$fit), se = as.numeric(pred_fb1$se.fit)) %>%
  mutate(Level = factor(round(Stat_z,2), levels = lvl_order), Band = "fBeta", Model = "mdl1", Effect = "Stat_z") %>%
  arrange(Level, Time)

# ----------------- #
# Preliminary figures for each cluster/location

p_la1 <- ggplot(df_la1, aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Left Alpha: Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)

p_ra1 <- ggplot(df_ra1, aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Right Alpha: Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)

p_lb1 <- ggplot(df_lb1, aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Left Beta: Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)

p_fb1 <- ggplot(df_fb1, aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Frontal Beta: Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)

print(p_la1); print(p_ra1); print(p_lb1); print(p_fb1)

# Combined preliminary figure
p_stat <- bind_rows(df_la1, df_ra1, df_lb1, df_fb1) %>%
  ggplot(aes(Time, fit, colour = Level, fill = Level, group = Level)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~Band, scales = "free_y") +
  labs(title = "Conditional effect of Stationarity", colour = "Stat_z", fill = "Stat_z") +
  theme_minimal(base_size = 12)

print(p_stat)
ggsave(file.path(out_dir, "AlphaBeta_StatEffect_AllBands.png"), p_stat, width = 8, height = 6, dpi = 300)

# ----------------- #
# Model comparison: base vs stationarity

sm_la0 <- summary(la_base); sm_la1 <- summary(la1)
sm_ra0 <- summary(ra_base); sm_ra1 <- summary(ra1)
sm_lb0 <- summary(lb_base); sm_lb1 <- summary(lb1)
sm_fb0 <- summary(fb_base); sm_fb1 <- summary(fb1)

cmp <- bind_rows(
  tibble(Band="lAlpha",  Model=c("base","stat"), AIC=c(AIC(la_base),AIC(la1)), logLik=c(as.numeric(logLik(la_base)),as.numeric(logLik(la1))), dev_expl=c(sm_la0$dev.expl,sm_la1$dev.expl), r_sq=c(sm_la0$r.sq,sm_la1$r.sq)),
  tibble(Band="rAlpha",  Model=c("base","stat"), AIC=c(AIC(ra_base),AIC(ra1)), logLik=c(as.numeric(logLik(ra_base)),as.numeric(logLik(ra1))), dev_expl=c(sm_ra0$dev.expl,sm_ra1$dev.expl), r_sq=c(sm_ra0$r.sq,sm_ra1$r.sq)),
  tibble(Band="lBeta",   Model=c("base","stat"), AIC=c(AIC(lb_base),AIC(lb1)), logLik=c(as.numeric(logLik(lb_base)),as.numeric(logLik(lb1))), dev_expl=c(sm_lb0$dev.expl,sm_lb1$dev.expl), r_sq=c(sm_lb0$r.sq,sm_lb1$r.sq)),
  tibble(Band="fBeta",   Model=c("base","stat"), AIC=c(AIC(fb_base),AIC(fb1)), logLik=c(as.numeric(logLik(fb_base)),as.numeric(logLik(fb1))), dev_expl=c(sm_fb0$dev.expl,sm_fb1$dev.expl), r_sq=c(sm_fb0$r.sq,sm_fb1$r.sq))
) %>%
  group_by(Band) %>%
  mutate(
    delta_AIC = AIC - min(AIC),
    delta_logLik_vs_base = logLik - logLik[Model=="base"][1]
  ) %>%
  ungroup()

write_csv(cmp, file.path(out_dir, "AlphaBeta_model_comparison_base_vs_stat.csv"))

# Optional nested tests (same family for valid comparison)
cmp_anova <- bind_rows(
  rownames_to_column(as.data.frame(anova(la_base, la1, test="Chisq")), var="term") %>% mutate(Band="lAlpha"),
  rownames_to_column(as.data.frame(anova(ra_base, ra1, test="Chisq")), var="term") %>% mutate(Band="rAlpha"),
  rownames_to_column(as.data.frame(anova(lb_base, lb1, test="Chisq")), var="term") %>% mutate(Band="lBeta"),
  rownames_to_column(as.data.frame(anova(fb_base, fb1, test="Chisq")), var="term") %>% mutate(Band="fBeta")
)
write_csv(cmp_anova, file.path(out_dir, "AlphaBeta_model_comparison_anova_base_vs_stat.csv"))

# ----------------- #
# Export prediction tables for MATLAB

export_one <- function(df) df %>% mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)

write_csv(export_one(df_la1), "/Applications/Toolbox/DIN/preprocessed2/GED_LeftAlpha.csv")
write_csv(export_one(df_ra1), "/Applications/Toolbox/DIN/preprocessed2/GED_RightAlpha.csv")
write_csv(export_one(df_lb1), "/Applications/Toolbox/DIN/preprocessed2/GED_LeftBeta.csv")
write_csv(export_one(df_fb1), "/Applications/Toolbox/DIN/preprocessed2/GED_FrontalBeta.csv")

pred_long <- bind_rows(
  export_one(df_la1), export_one(df_ra1), export_one(df_lb1), export_one(df_fb1)
) %>%
  select(Band, Model, Effect, Level, Time, Stat_z, fit, se, ci_lo, ci_hi) %>%
  arrange(Band, Level, Time)

write_csv(pred_long, file.path(out_dir, "AlphaBeta_Stat_effect_curves_long.csv"))

pred_wide <- pred_long %>%
  select(Band, Model, Effect, Level, Time, fit, se, ci_lo, ci_hi) %>%
  pivot_wider(names_from = Level, values_from = c(fit,se,ci_lo,ci_hi), names_glue = "{.value}_{Level}")

write_csv(pred_wide, file.path(out_dir, "AlphaBeta_Stat_effect_curves_wide.csv"))

# Smooth + param terms (base/stat)
smooth_terms <- bind_rows(
  rownames_to_column(as.data.frame(sm_la0$s.table), var="term") %>% mutate(Band="lAlpha",Model="base"),
  rownames_to_column(as.data.frame(sm_la1$s.table), var="term") %>% mutate(Band="lAlpha",Model="stat"),
  rownames_to_column(as.data.frame(sm_ra0$s.table), var="term") %>% mutate(Band="rAlpha",Model="base"),
  rownames_to_column(as.data.frame(sm_ra1$s.table), var="term") %>% mutate(Band="rAlpha",Model="stat"),
  rownames_to_column(as.data.frame(sm_lb0$s.table), var="term") %>% mutate(Band="lBeta",Model="base"),
  rownames_to_column(as.data.frame(sm_lb1$s.table), var="term") %>% mutate(Band="lBeta",Model="stat"),
  rownames_to_column(as.data.frame(sm_fb0$s.table), var="term") %>% mutate(Band="fBeta",Model="base"),
  rownames_to_column(as.data.frame(sm_fb1$s.table), var="term") %>% mutate(Band="fBeta",Model="stat")
)

param_terms <- bind_rows(
  rownames_to_column(as.data.frame(sm_la0$p.table), var="term") %>% mutate(Band="lAlpha",Model="base"),
  rownames_to_column(as.data.frame(sm_la1$p.table), var="term") %>% mutate(Band="lAlpha",Model="stat"),
  rownames_to_column(as.data.frame(sm_ra0$p.table), var="term") %>% mutate(Band="rAlpha",Model="base"),
  rownames_to_column(as.data.frame(sm_ra1$p.table), var="term") %>% mutate(Band="rAlpha",Model="stat"),
  rownames_to_column(as.data.frame(sm_lb0$p.table), var="term") %>% mutate(Band="lBeta",Model="base"),
  rownames_to_column(as.data.frame(sm_lb1$p.table), var="term") %>% mutate(Band="lBeta",Model="stat"),
  rownames_to_column(as.data.frame(sm_fb0$p.table), var="term") %>% mutate(Band="fBeta",Model="base"),
  rownames_to_column(as.data.frame(sm_fb1$p.table), var="term") %>% mutate(Band="fBeta",Model="stat")
)

write_csv(smooth_terms, file.path(out_dir, "AlphaBeta_model_smooth_terms_base_vs_stat.csv"))
write_csv(param_terms,  file.path(out_dir, "AlphaBeta_model_param_terms_base_vs_stat.csv"))
