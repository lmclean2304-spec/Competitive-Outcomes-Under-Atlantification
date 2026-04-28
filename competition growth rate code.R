#load the T4 competition data
T4 <- T4_competition_data


# load packages
library(remotes)
library(growthTools)
library(ggplot2)
library(dplyr)
library(tidyr)
library(reshape2)

# plot raw data
plot(fluorescence ~ day(), data = T4)

# Filter out non-positive fluorescence values
data_clean <- T4 %>%
  filter(fluorescence > 0)

# Fit log-linear regression per replicate and extract growth rate (slope)
T4_growth_rates <- data_clean %>%
  group_by(replicate) %>%
  filter(n() >= 2) %>%
  summarise(
    model       = list(lm(log(fluorescence) ~ day)),
    growth_rate = coef(model[[1]])[["day"]],
    r_squared   = summary(model[[1]])$r.squared,
    n_points    = n(),
    .groups = "drop"
  ) %>%
  select(-model)

print(T4_growth_rates)

#T5 GROWTH RATES
#load T5 competition data
T5 <- T5_competition_data


# Filter out non-positive fluorescence values
data_clean <- T5 %>%
  filter(fluorescence > 0)

# Fit log-linear regression per replicate and extract growth rate (slope)
T5_growth_rates <- data_clean %>%
  group_by(replicate) %>%
  filter(n() >= 2) %>%
  summarise(
    model       = list(lm(log(fluorescence) ~ day)),
    growth_rate = coef(model[[1]])[["day"]],
    r_squared   = summary(model[[1]])$r.squared,
    n_points    = n(),
    .groups = "drop"
  ) %>%
  select(-model)

print(T5_growth_rates)

