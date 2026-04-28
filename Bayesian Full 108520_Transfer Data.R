library(brms)
library(tidyverse)
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages({
  library(tidybayes)
  library(dplyr)
})
#set plotting defaults
theme_set(
  theme_bw(base_size = 15)+
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
)

# Read in data and check (this is the dataset we will use below)

temperate <-  Temperate_Transfer_1_2  

dat_20 <- subset(
  temperate,
  strain== '1085/20'
)


dat_20

dat_20 <- dat_20 %>%
  mutate(temp_sc = temperature/10)          # keep the divide-by-10 version

priors <- 
  prior(lognormal(log(0.02), 0.8), nlpar = "a",    lb = 0) +
  prior(normal(0.5 , 0.5),         nlpar = "b"             ) +   # 0.05·10
  prior(normal(2.715 , 0.1),         nlpar = "tmax", lb = 2.5) +   # 27.15/10
  prior(normal(0.4 , 0.5),         nlpar = "tmin", ub = 0.6)     #  4/10

init_fun <- function() list(a = 0.02, b = 0.5, tmax = 2.715, tmin = 0.4)

fit_20 <- brm(
  bf(mu ~ a * exp(b*temp_sc) * (tmax - temp_sc) * (temp_sc - tmin),
     a + b + tmax + tmin ~ 1, nl = TRUE),
  data   = dat_20,
  prior  = priors,
  iter   = 4000,
  warmup = 1000,
  chains = 4,
  cores  = 4,
  seed   = 1581,
  init   = init_fun,
  control = list(adapt_delta = 0.99, max_treedepth = 20, stepsize = 0.1)
)

plot(fit_20)
pp_check(fit_20)
fit_20



# Extract model coefficients
cfs <- fixef(fit_20, robust = TRUE)[,1]

# Note that robust = TRUE (the default in brms) will extract the median parameter value from the posteriors.
# This will usually not differ much from the posterior means if your data quality is good, but it can be.
# Median is a reasonable default, but choose what is best for your question.

# Create a new dataset just for plotting. - with the unscaled temperatures
newdat <- tibble(temperature = seq(-10, 40, 0.1),
                 temp_sc = temperature/10
)
#Draws on the new data grid
newdat_draws <- add_linpred_draws(fit_20, newdata = newdat, ndraws = 400)


ggplot(newdat_draws,
       aes(x = temperature,        # <- ❷ real °C on the axis
           y = .linpred)) +
  geom_line(aes(group = .draw),
            colour = "skyblue", alpha = 0.15) +
  
  geom_point(data = dat_20,
             aes(x = temperature, y = mu),
             colour = "orange", size = 2,
             inherit.aes = FALSE) +
  
  coord_cartesian(ylim = c(-1, 3)) +     # <- ❸ keeps the nice y-range
  labs(x = "Temperature (°C)",
       y = "Specific growth rate (day⁻¹)")

#Create the posterior dataframe
post <- as_draws_df(fit_20) %>%
  transmute(                         # keep only what we need
    a_sc    = b_a_Intercept,
    b_sc    = b_b_Intercept,
    tmax_sc = b_tmax_Intercept,
    tmin_sc = b_tmin_Intercept,
    
    # back-transform to real °C
    tmax_c  = tmax_sc * 10,
    tmin_c  = tmin_sc * 10,
    b_c     = b_sc    / 10          # see previous explanation
  )
select(post, .draw, tmax_sc, tmax_c) %>% head()


#write the analytical form of the TPC in real units
norberg_mod_real <- function(temp, a, b_scaled, tmax_scaled, tmin_scaled){
  temp_sc <- temp / 10
  (a * exp(b_scaled * temp_sc) *
      (tmax_scaled - temp_sc) *
      (temp_sc     - tmin_scaled))
}

#Draw the final plot in degrees Celsius
ggplot() +
  geom_line(data = newdat_draws,
            aes(x = temperature, y = .linpred, group = .draw),    
            colour = "darkred", alpha = 0.03, linewidth = 0.4) + #bootstrapped posteriors
  stat_function(                  #posterior-median TPC
    fun  = function(x)
      norberg_mod_real(
        x,
        cfs["a_Intercept"],     # a
        cfs["b_Intercept"],     # b (scaled)
        cfs["tmax_Intercept"],  # tmax (scaled)
        cfs["tmin_Intercept"]   # tmin (scaled)
      ),
    colour = "darkred", size = 1.2, alpha = 2,
  ) +
  geom_point(data = dat_20,
             aes(x = temperature, y = mu),   #raw growth rates
             colour = "orange", size = 2) +
  
  coord_cartesian(ylim = c(-0.5, 3)) +
  labs(x = "Temperature (°C)",
       y = "Specific growth rate μ (day⁻¹)") +
  xlim(-10,35) +
  ylim(-0.5, 2.5) +
theme_bw(base_size = 15) +
  theme(panel.grid = element_blank())


#Topt calculations
## 1.  One self-contained function: μ(T) in real °C

norberg_mod_parameterised <- function(temp_c){     # temp_c = temperature (°C)
  norberg_mod_real(
    temp_c,
    a            = cfs["a_Intercept"],
    b_scaled     = cfs["b_Intercept"],
    tmax_scaled  = cfs["tmax_Intercept"],
    tmin_scaled  = cfs["tmin_Intercept"]
  )
}

optfunc <- optimise(norberg_mod_parameterised, maximum = TRUE, interval = c(10,40))
topt <- optfunc$maximum
print(paste('The best estimate of the optimum temperature for growth is', round(topt, 2)))

maxgrowth  <- optfunc$objective
print(paste('The best estimate of the maximum growthrate is', round(maxgrowth, 2)))

# Estimating uncertainties in T_opt and maximum growth rate from draws from the posteriors
draws_real <- fit_20 %>%
  spread_draws(b_a_Intercept, 
               b_b_Intercept, 
               b_tmax_Intercept, 
               b_tmin_Intercept, 
               ndraws = 1000) %>%
  mutate(
    a_unscaled = b_a_Intercept / 100,
    b_unscaled = b_b_Intercept / 10,
    tmax_unscaled = b_tmax_Intercept * 10,
    tmin_unscaled = b_tmin_Intercept *10
  )

norberg_mod_unscaled <- function(T, a, b, tmax, tmin){
  a * exp(b * T) * (tmax - T) * (T - tmin)
}
#locate optimum per draw
opt_results <- draws_real %>% 
  mutate(
    opt = pmap(                                    # list of four scalars
      list(a_unscaled, b_unscaled, tmax_unscaled, tmin_unscaled),
      ~ optimise(function(x) norberg_mod_unscaled(x, ..1, ..2, ..3, ..4),
                 interval = c(10, 40), maximum = TRUE)
    ),
    Topt  = map_dbl(opt, "maximum"),
    mumax = map_dbl(opt, "objective")
  )
#summarise
summary_wide_20 <- opt_results %>% 
  summarise(
    Topt_median  = median(Topt),
    Topt_lci     = quantile(Topt,  .025),
    Topt_uci     = quantile(Topt,  .975),
    mumax_median = median(mumax),
    mumax_lci    = quantile(mumax, .025),
    mumax_uci    = quantile(mumax, .975), 
    tmax_median  = median(tmax_unscaled),
    tmax_lci     = quantile(tmax_unscaled,  .025),
    tmax_uci     = quantile(tmax_unscaled,  .975),
    tmin_median  = median(tmin_unscaled),
    tmin_lci     = quantile(tmin_unscaled,  .025),
    tmin_uci     = quantile(tmin_unscaled,  .975)
  )
results_108520 <- summary_wide_20 %>%
  pivot_longer(
    cols = everything(),
    names_to = c("parameter", "stat"),
    names_sep = "_",
    values_to = "value"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)
results_108520

