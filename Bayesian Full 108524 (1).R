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

arctic <-  Arctic_TPC_data  

dat <- subset(
  arctic,
  strain== '1085/24'
)
dat_24 <- subset(
 dat, 
  rsqr >= 0.1
)
dat_24

dat_24 <- dat_24 %>%
  mutate(temp_sc = temperature/10)          # keep the divide-by-10 version

priors <- 
  prior(lognormal(log(0.02), 0.8), nlpar = "a",    lb = 0) +
  prior(normal(0.5 , 0.5),         nlpar = "b"             ) +   # 0.05·10
  prior(normal(1.6 , 0.3),         nlpar = "tmax", lb = 0.5) +   # 16/10
  prior(normal(0.2 , 0.5),         nlpar = "tmin", ub = 0.3)     #  2/10

init_fun <- function() list(a = 0.02, b = 0.5, tmax = 1.6, tmin = 0.2)

fit_24 <- brm(
  bf(mu ~ a * exp(b*temp_sc) * (tmax - temp_sc) * (temp_sc - tmin),
     a + b + tmax + tmin ~ 1, nl = TRUE),
  data   = dat_24,
  prior  = priors,
  iter   = 4000,
  warmup = 1000,
  chains = 4,
  cores  = 4,
  seed   = 1581,
  init   = init_fun,
  control = list(adapt_delta = 0.99, max_treedepth = 15)
)

plot(fit_24)
pp_check(fit_24)
fit_24



# Extract model coefficients
cfs <- fixef(fit_24, robust = TRUE)[,1]

# Note that robust = TRUE (the default in brms) will extract the median parameter value from the posteriors.
# This will usually not differ much from the posterior means if your data quality is good, but it can be.
# Median is a reasonable default, but choose what is best for your question.

# Create a new dataset just for plotting. - with the unscaled temperatures
newdat <- tibble(temperature = seq(-10, 30, 0.1),
                 temp_sc = temperature/10
                 )
#Draws on the new data grid
newdat_draws <- add_linpred_draws(fit_24, newdata = newdat, ndraws = 400)


ggplot(newdat_draws,
       aes(x = temperature,        # <- ❷ real °C on the axis
           y = .linpred)) +
  geom_line(aes(group = .draw),
            colour = "skyblue", alpha = 0.15) +
  
  geom_point(data = dat_24,
             aes(x = temperature, y = mu),
             colour = "orange", size = 2,
             inherit.aes = FALSE) +
  
  coord_cartesian(ylim = c(-1, 1)) +     # <- ❸ keeps the nice y-range
  labs(x = "Temperature (°C)",
       y = "Specific growth rate (day⁻¹)")

#Create the posterior dataframe
post <- as_draws_df(fit_24) %>%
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
          colour = "darkblue", alpha = 0.03, linewidth = 0.3) + #bootstrapped posteriors
stat_function(                  #posterior-median TPC
  fun  = function(x)
    norberg_mod_real(
      x,
      cfs["a_Intercept"],     # a
      cfs["b_Intercept"],     # b (scaled)
      cfs["tmax_Intercept"],  # tmax (scaled)
      cfs["tmin_Intercept"]   # tmin (scaled)
    ),
  colour = "darkblue", size = 1.2, linewidth = 1.5,
) +
geom_point(data = dat_24,
           aes(x = temperature, y = mu),   #raw growth rates
           colour = "orange", size = 2) +
  
  coord_cartesian(ylim = c(-0.5, 1)) +
  labs(x = "Temperature (°C)",
       y = "Specific growth rate μ (day⁻¹)") +
  xlim(-10,30) +
  ylim(-0.5, 1)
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
  draws_real <- fit_24 %>%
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
summary_wide_24 <- opt_results %>% 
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
CCAP108524_results <- summary_wide_24 %>%
  pivot_longer(
    cols = everything(),
    names_to = c("parameter", "stat"),
    names_sep = "_",
    values_to = "value"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)
CCAP108524_results 

