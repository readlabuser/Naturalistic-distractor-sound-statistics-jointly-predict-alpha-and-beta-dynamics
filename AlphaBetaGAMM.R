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
data <- read.csv('/Applications/Toolbox/DIN/preprocessed2/GEDgamAlphaBeta.csv')
data$Subject <- gsub("sub_","",data$Subject)
data$Subject <- as.factor(data$Subject)
data$ARStart <- as.logical(data$ARStart)

# Fit basic models
la0 <- bam(lAlpha ~  s(Time,k = 75) + 
                     s(Time,Subject,m = 1,k = 5,bs = 'fs'),
                     data = data, family = gaussian(), 
                     method = "fREML", discrete = TRUE)
ra0 <- bam(rAlpha ~  s(Time,k = 75) + 
                     s(Time,Subject,m = 1,k = 5,bs = 'fs'),
                     data = data, family = gaussian(), 
                     method = "fREML", discrete = TRUE)

lb0 <- bam(lBeta ~  s(Time,k = 75) + 
                    s(Time,Subject,m = 1,k = 5,bs = 'fs'),
                    data = data, family = gaussian(), 
                    method = "fREML", discrete = TRUE)
rb0 <- bam(rBeta ~  s(Time,k = 75) + 
                    s(Time,Subject,m = 1,k = 5,bs = 'fs'),
                    data = data, family = gaussian(), 
                    method = "fREML", discrete = TRUE)

# Add stationarity effects
la1 <- bam(lAlpha ~  s(Time,k = 75) + 
                     s(Time,Subject,m = 1,k = 5,bs = 'fs') + 
                     s(Time,by = Stat,k = 75),
                     data = data, family = gaussian(), 
                     method = "fREML", discrete = TRUE)
ra1 <- bam(rAlpha ~  s(Time,k = 75) + 
                     s(Time,Subject,m = 1,k = 5,bs = 'fs') + 
                     s(Time,by = Stat,k = 75),
                     data = data, family = gaussian(), 
                     method = "fREML", discrete = TRUE)

lb1 <- bam(lBeta ~  s(Time,k = 75) + 
                    s(Time,Subject,m = 1,k = 5,bs = 'fs') + 
                    s(Time,by = Stat,k = 75),
                    data = data, family = gaussian(), 
                    method = "fREML", discrete = TRUE)
rb1 <- bam(rBeta ~  s(Time,k = 75) + 
                    s(Time,Subject,m = 1,k = 5,bs = 'fs') + 
                    s(Time,by = Stat,k = 75),
                    data = data, family = gaussian(), 
                    method = "fREML", discrete = TRUE)

# Get grid for predicted responses
grid_stat <- tidyr::expand_grid(
    Time    = seq(-0.25, 0.750, length.out = 150),
    Stat    = c(-3,-2,-1,0,1),
    Dist    = 0,
    Subject = levels(data$Subject)[1]  
)

# Get conditional stationarity predictions
pred_la1 <- predict(la1, newdata = grid_stat,
                    unconditional = TRUE, se.fit = TRUE,
                    exclude = c("s(Subject)")) 
pred_ra1 <- predict(ra1, newdata = grid_stat,
                    unconditional = TRUE, se.fit = TRUE,
                    exclude = c("s(Subject)")) 
pred_lb1 <- predict(lb1, newdata = grid_stat,
                    unconditional = TRUE, se.fit = TRUE,
                    exclude = c("s(Subject)")) 
pred_rb1 <- predict(rb1, newdata = grid_stat,
                    unconditional = TRUE, se.fit = TRUE,
                    exclude = c("s(Subject)")) 

# Generate dataframes of predictions
df_la1 <- cbind(grid_stat,
                 fit = as.numeric(pred_la1$fit),
                 se  = as.numeric(pred_la1$se.fit)) %>%
  mutate(StatF = factor(Stat, levels=c(-3,-2,-1,0,1))) %>%
  arrange(StatF, Time)
df_ra1 <- cbind(grid_stat,
                fit = as.numeric(pred_ra1$fit),
                se  = as.numeric(pred_ra1$se.fit)) %>%
  mutate(StatF = factor(Stat, levels=c(-3,-2,-1,0,1))) %>%
  arrange(StatF, Time)

df_lb1 <- cbind(grid_stat,
               fit = as.numeric(pred_lb1$fit),
               se  = as.numeric(pred_lb1$se.fit)) %>%
  mutate(StatF = factor(Stat, levels=c(-3,-2,-1,0,1))) %>%
  arrange(StatF, Time)
df_rb1 <- cbind(grid_stat,
               fit = as.numeric(pred_rb1$fit),
               se  = as.numeric(pred_rb1$se.fit)) %>%
  mutate(StatF = factor(Stat, levels=c(-3,-2,-1,0,1))) %>%
  arrange(StatF, Time)

# Allocate plot for stationarity
p_la1 <- ggplot(df_la1, aes(Time, fit, colour = StatF, group = StatF, fill=StatF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Stat (Dist fixed)",
       colour = "Stat", fill = "Stat") +
  theme_minimal(base_size = 12)
p_ra1 <- ggplot(df_ra1, aes(Time, fit, colour = StatF, group = StatF, fill=StatF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Stat (Dist fixed)",
       colour = "Stat", fill = "Stat") +
  theme_minimal(base_size = 12)

p_lb1 <- ggplot(df_lb1, aes(Time, fit, colour = StatF, group = StatF, fill=StatF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Stat (Dist fixed)",
       colour = "Stat", fill = "Stat") +
  theme_minimal(base_size = 12)

p_rb1 <- ggplot(df_rb1, aes(Time, fit, colour = StatF, group = StatF, fill=StatF)) +
  geom_ribbon(aes(ymin = fit - 1.96*se, ymax = fit + 1.96*se),
              alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.9) +
  labs(title = "Conditional effect of Stat (Dist fixed)",
       colour = "Stat", fill = "Stat") +
  theme_minimal(base_size = 12)

# Plots
p_la1
p_ra1
p_lb1
p_rb1

# Export predictions for final plots in MATLAB
df_la1 <- df_la1 %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_la1,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_LeftAlpha.csv")
df_ra1 <- df_ra1 %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_ra1,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_RightAlpha.csv")

df_lb1 <- df_lb1 %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_lb1,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_LeftBeta.csv")
df_rb1 <- df_rb1 %>%
  mutate(ci_lo = fit - 1.96*se, ci_hi = fit + 1.96*se)
readr::write_csv(df_rb1,
                 "/Applications/Toolbox/DIN/preprocessed2/GED_RightBeta.csv")



