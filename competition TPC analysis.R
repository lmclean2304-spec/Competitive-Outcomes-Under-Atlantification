strains_to_show <- c("1085/20", "UIO 483", "K1912")   # ← 1) names in the data
fits  <- list(`1085/20` = fit_20,                     # ← 2) fitted brms models
              `UIO 483` = fit_483,
              `K1912`   = fit_K)
nd    <- 400    


library(tidyverse)
library(brms)          # for add_linpred_draws()
library(tidybayes)     # supplies the function

# ──────────────────────────────────────────────
# 1. temperature grid (°C) for prediction
# ──────────────────────────────────────────────
newdat <- tibble(
  temperature = seq(-10, 40, by = 0.25),
  temp_sc     = temperature / 10
)
newdat
# ──────────────────────────────────────────────
# 2. posterior draws on that grid  (all strains)
# ──────────────────────────────────────────────
strains_to_show <- c("1085/20", "UIO 483", "K1912")   # pick any three
fits  <- list(`1085/20` = fit_20,
              `UIO 483` = fit_483,
              `K1912`   = fit_K)

nd <- 400                     # number of spaghetti curves per strain

draws_all <- purrr::imap_dfr(
  fits[strains_to_show],
  ~ add_linpred_draws(.x, newdata = newdat, ndraws = nd) %>%
    mutate(strain = .y)                    # .y is the list name
)

# ──────────────────────────────────────────────
# 3. posterior mean ± 95 % CrI for smooth lines
# ──────────────────────────────────────────────
summary_TPC <- draws_all %>%
  group_by(strain, temperature) %>%
  summarise(
    mu_mean = mean(.linpred),
    mu_lwr  = quantile(.linpred, .025),
    mu_upr  = quantile(.linpred, .975),
    .groups = "drop"
  )

# ──────────────────────────────────────────────
# 4. plot
# ──────────────────────────────────────────────
my_cols <- c("1085/20" = "darkred",
             "UIO 483" = "cornflowerblue",
             "K1912"   = "darkorange2")

ggplot() +
  # light spaghetti = posterior uncertainty
  geom_line(data = draws_all,
            aes(x = temperature, y = .linpred,
                group  = interaction(strain, .draw),
                colour = strain),
            alpha = 0.03,
            linewidth = 0.3) +
  
  # thick line = posterior mean
  geom_line(data = summary_TPC,
            aes(x = temperature, y = mu_mean, colour = strain),
            size = 1.2) +
  
  
  scale_colour_manual(values = my_cols,   # ← applies to spaghetti + mean line
                      breaks = c("UIO 483", "1085/20", "K1912"),
                      labels = c("UIO 483", "CCAP 1085/20", "K1912")            # legend text
  ) +
  scale_fill_manual(
    values = my_cols,
    breaks = c("UIO 483", "1085/20", "K1912"),
    labels = c("UIO 483", "CCAP 1085/20", "K1912")
  )+
  
  coord_cartesian(ylim = c(-0.5, 2)) +
  labs(x = "Temperature (°C)",
       y = "Specific growth rate (day⁻¹)",
       colour = "Strain",
       fill   = "Strain") +
  geom_vline(xintercept = c(10.4, 13.2),
             linetype = "dashed", colour = "black") +
  annotate("text",
           x = 10.4,  y = 1.95,          # y slightly above upper limit
           label = "10.4 °C", angle = 90, vjust = -0.4, hjust = 0.5,
           size = 4) +
  annotate("text",
           x = 13.2,  y = 1.95,
           label = "13.2 °C", angle = 90, vjust = -0.4, hjust = 0.5,
           size = 4) +
  
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank())


#-------------------------------------------------------------------------------
#Extracting growth rates at 10.4 and 13.2 degrees
library(tidyverse)
library(tidybayes)     
library(purrr)
## brmsfit objects from the previous section
fits <- list(`1085/20` = fit_20,
             `UIO 483` = fit_483,
             `K1912`   = fit_K)

strains <- names(fits)               # convenience

temps_of_interest <- tibble(
  temperature = c(10.4, 13.2),
  temp_sc = temperature / 10 )  
  
  growth_draws <- purrr::imap_dfr(
    fits,
    ~ add_linpred_draws(
      .x,
      newdata = temps_of_interest,   # only 10.4 °C and 13.2 °C
      ndraws  = NULL                 # keep *all* draws for accuracy
    ) %>% mutate(strain = .y)        # .y is the list name
  )
library(tidybayes)
  
  growth_summary <- growth_draws %>%
    group_by(strain, temperature) %>%
    summarise(
      mean = mean(.linpred),
      lci  = quantile(.linpred, .025),
      uci  = quantile(.linpred, .975),
      .groups = "drop"
    )
  
  growth_summary  
 
  
  contrast_draws <- growth_draws %>%          # <- produced in the previous step
    select(.draw, temperature, strain, .linpred) %>%     # keep what we need
    pivot_wider(names_from = strain, values_from = .linpred) %>%  # one col / strain
    mutate(                                         # calculate the differences
      diff_20_483 = `1085/20` - `UIO 483`,
      diff_K_483  = `K1912`   - `UIO 483`
    ) %>% 
    pivot_longer(starts_with("diff"),               # long format again
                 names_to  = "pair",
                 values_to = "diff")

  contrast_summary <- contrast_draws %>% 
    group_by(pair, temperature) %>% 
    summarise(
      mean_diff = mean(diff),
      lci_95    = quantile(diff, 0.025),
      uci_95    = quantile(diff, 0.975),
      .groups   = "drop"
    )
  
  contrast_summary  
# contrast these growth rates for the competitons I am interested in
  
  library(dplyr)
  library(tidyr)
  library(tidybayes)
  library(ggplot2)
  library(forcats)
growth_summary
growth_draws

plot_dat <- contrast_summary %>%               # your summary tibble
  mutate(pair = recode(pair,
                       diff_20_483 = "CCAP 1085/20 – UIO 483",
                       diff_K_483  = "K1912 – UIO 483"),
         pair = fct_reorder(pair, mean_diff))
pair_cols <- c("CCAP 1085/20 – UIO 483" = "darkred",  
               "K1912 – UIO 483"   = "darkorange2")  
ggplot(plot_dat,
       aes(x = mean_diff,
           y = fct_reorder(pair, mean_diff))) +      
  geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
  geom_errorbarh(aes(xmin = lci_95, xmax = uci_95),
                 height = .25, linewidth = .9,
                 colour = "grey20") +
  geom_point(aes(colour = pair), size = 4) +
  scale_colour_manual(values = pair_cols, name = NULL) +
  facet_wrap(~ temperature,
             labeller = label_bquote(Temperature == .(temperature)~degree*C),
             ncol = 1, scales = "free_y") +
  scale_x_continuous(limits = c(-0.5, 1),
                     breaks  = seq(-0.5, 1, by = 0.25)) +
  labs(x = "Difference in specific growth rate μ (day⁻¹)", y = NULL) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid      = element_blank(),
    axis.text.x     = element_blank(),     # remove tick labels
    axis.ticks.x    = element_blank(),     # remove tick marks
    # axis.title.x  = element_blank(),     # uncomment to remove axis title too
    legend.position = "bottom",
    legend.direction = "horizontal"
  ) +
  coord_flip()


#another plot!!
pd <- position_dodge(width = 0.6)
growth_summary2 <- growth_draws %>%          # draw-level table you created
  group_by(strain, temperature) %>% 
  summarise(
    median = median(.linpred),
    lci    = quantile(.linpred, 0.025),
    uci    = quantile(.linpred, 0.975),
    .groups = "drop"
  )



library(ggplot2)

ggplot(growth_summary2,
       aes(x = strain, y = median,
           colour = strain, fill = strain)) +
  
  geom_errorbar(aes(ymin = lci, ymax = uci),
                width = 0, linewidth = 1) +
  geom_point(size = 3.5, shape = 21, stroke = 1) +
  
  scale_colour_manual(values = my_cols, guide = "none") +
  scale_fill_manual(  values = my_cols, guide = "none") +
  
  facet_grid(. ~ temperature,             # 10.4 ◀──▶ 13.2
             labeller = label_bquote(T == .(temperature)~degree*C),
             switch = "x") +              # labels below panel
  
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL,
       y = "Growth rate μ  (day⁻¹)",
       title = "Posterior median growth rate (95 % CI)") +
  
  theme_bw(base_size = 14) +
  theme(panel.grid.major.x = element_blank(),
        panel.spacing.x    = unit(2, "lines")) +
  theme(
    axis.text.x  = element_text(size = 14, colour = "black")
    )
    