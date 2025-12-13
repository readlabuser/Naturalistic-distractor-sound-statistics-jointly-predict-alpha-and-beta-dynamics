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

# Load in data
data <- read.csv('/Applications/Toolbox/DIN/preprocessed2/GEDgamBack2.csv')
data$Subject <- gsub("sub_","",data$Subject)
data$Subject <- as.factor(data$Subject)
data$ARStart <- as.logical(data$ARStart)

ds = 0
if (ds){
  
  # Downsample factor
  fs_target <- 100
  dt <- 1 / fs_target  # 0.01 s = 10 ms
  
  # Get downsampled data structure for faster model fitting
  data <- data %>%
    arrange(Subject, Trial, Time) %>%
    mutate(Time_ds = round(Time / dt) * dt) %>%          # snap to 10 ms grid
    group_by(Subject, Trial, Time_ds) %>%                # <-- key: include Time_ds
    summarise(
      TRF  = mean(TRF, na.rm = TRUE),                    # average within 10 ms bin
      across(any_of(c("Stat","Dist","Correct")), ~ first(.)),  # keep trial-constants
      .groups = "drop"
    ) %>%
    arrange(Subject, Trial, Time_ds) %>%
    group_by(Subject, Trial) %>%
    mutate(ARStart = row_number() == 1) %>%              # first sample of trial
    ungroup() %>%
    rename(Time = Time_ds) %>%
    mutate(Time = round(Time, 3)) 
}

# Fit basic model
m0 <- bam(TRF ~  s(Time,k = 60) + 
                 s(Time,Subject,m = 1,bs = 'fs'),
                 data = data, family = gaussian(), 
                 method = "fREML", discrete = TRUE)

# Get comparative models
mdl1 <- bam(TRF ~  s(Time,k = 60) + 
                   s(Time,Subject,m = 1,bs = 'fs') +    
                   s(Time,by = Stat,k = 60),
                   data=data, family = gaussian(), 
                   method="fREML", discrete=TRUE)

mdl2 <- bam(TRF ~ s(Time,k = 60) + 
                  s(Time,Subject,m = 1,bs = 'fs') + 
                  s(Time,by = Stat,k = 60) + 
                  s(Time,by = Dist,k = 60),
                  data = data, family = gaussian(), 
                  method = "fREML", discrete = TRUE)

# Which Model
mdl <- mdl2

# Setup baselines for stat and dist
ref_Stat <- 0   
ref_Dist <- 0    

# Condition on stationarity
grid_stat <- tidyr::expand_grid(
  Time    = seq(min(data$Time), max(data$Time), length.out = 150),
  Stat    = c(-3,-2,-1,0,1),
  Dist    = ref_Dist,
  Subject = levels(data$Subject)[1]   # existing level
)

# Get conditional statioanrity predicitions
pred_stat <- predict(mdl1, newdata = grid_stat,
                     unconditional = TRUE, se.fit = TRUE,
                     exclude = c("s(Subject)")) 
# Generate dataframe of predicitons
df_stat <- cbind(grid_stat,
                 fit = as.numeric(pred_stat$fit),
                 se  = as.numeric(pred_stat$se.fit)) %>%
  mutate(StatF = factor(Stat, levels=c(-3,-2,-1,0,1))) %>%
  arrange(StatF, Time)

# Allocate plot for stationarity
p_stat <- ggplot(df_stat, aes(Time, fit, colour = StatF, group = StatF, fill=StatF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Stat (Dist fixed)",
       colour = "Stat", fill = "Stat") +
  theme_minimal(base_size = 12)

# Conditional grid for Cosine distance
grid_dist <- tidyr::expand_grid(
  Time    = seq(min(data$Time), max(data$Time), length.out = 150),
  Stat    = ref_Stat,
  Dist    = c(-3,-2,-1,0,1),
  Subject = levels(data$Subject)[1]
)

# Snatch predictions
pred_dist <- predict(mdl, newdata = grid_dist,
                     unconditional = TRUE, se.fit = TRUE,
                     exclude = c("s(Subject)"))

# Export to dataframe
df_dist <- cbind(grid_dist,
                 fit = as.numeric(pred_dist$fit),
                 se  = as.numeric(pred_dist$se.fit)) %>%
  mutate(DistF = factor(Dist, levels=c(-3,-2,-1,0,1))) %>%
  arrange(DistF, Time)

# Allocate plot
p_dist <- ggplot(df_dist, aes(Time, fit, colour = DistF, group = DistF, fill=DistF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Dist (Stat fixed)",
       colour = "Dist", fill = "Dist") +
  theme_minimal(base_size = 12)

# Plot plots
p_stat
p_dist

# Export predicitons for final plots in MATLAB
df_stat <- df_stat %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_stat,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_Stat.csv")

df_dist <- df_dist %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_dist,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_Dist.csv")

# Collect stats functio
mdl_stats <- function(g, name, dat) {
  s <- summary(g)
  # Intercept if present (may be absent if formula has only smooths)
  intercept <- NA_real_
  if (!is.null(s$p.table) && any(rownames(s$p.table) == "(Intercept)")) {
    intercept <- s$p.table["(Intercept)", "Estimate"]
  }
  # overall predictions for R2s
  y <- dat$TRF
  yhat_marg <- as.numeric(predict(g, newdata = dat, exclude = c("s(Subject)")))
  yhat_cond <- as.numeric(predict(g, newdata = dat))
  r2_fun <- function(y, yh) 1 - sum((y - yh)^2) / sum((y - mean(y))^2)
  
  tibble(
    model         = name,
    intercept     = intercept,
    dev_expl      = s$dev.expl,          # ~ overall pseudo-R^2
    AIC           = AIC(g),              # info criterion
    logLik        = as.numeric(logLik(g)),
    REML_score    = g$gcv.ubre,          # lower is better for fREML
    scale_sigma2  = g$sig2,
    edf_total     = sum(s$edf),
    R2_marginal   = r2_fun(y, yhat_marg),
    R2_conditional= r2_fun(y, yhat_cond)
  )
}

# Setup
comp_tab <- dplyr::bind_rows(
  mdl_stats(m0,   "m0: s(Time)+RE",                 data),
  mdl_stats(mdl1, "mdl1: + s(Time,by=Stat)",        data),
  mdl_stats(mdl2, "mdl2: + s(Time,by=Stat)+by=Dist",data)
) %>%
  mutate(
    dAIC = AIC - min(AIC),
    dREML= REML_score - min(REML_score)
  )

print(comp_tab, n=Inf)

readr::write_csv(comp_tab,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_model_comparison.csv")

