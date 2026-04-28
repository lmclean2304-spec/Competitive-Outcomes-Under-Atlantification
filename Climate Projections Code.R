saveRDS(fit_20, "fit_20.rds")
saveRDS(fit_24, "fit_24.rds")
saveRDS(fit_483, "fit_483.rds")
saveRDS(fit_K, "fit_K.rds").
library(tidyr)
library(stringr)
library(ggplot2)
library(posterior)
library(purrr)
fit_20 <- stringrfit_20 <- readRDS("fit_20.rds")
fit_K <- readRDS("fit_K.rds")
fit_24 <- readRDS("fit_24.rds")
fit_483 <- readRDS("fit_483.rds")

sst <- projected_arctic_temp |>
select(Period = 1, Scenario = 2, Median, P5, P95) |>
  pivot_longer(
    cols = c(Median, P5, P95),
    names_to = "quant", 
    values_to = "temp"
  )

norberg_unscaled <- function(T, a, b, tmax, tmin){
  a * exp(b * T) * (tmax - T) * (T - tmin)
}

fits <- list(`CCAP 1085/20`  = fit_20,
             `CCAP 1085/24`  = fit_24,
             `UIO 483` = fit_483,
             `K1912`   = fit_K)



pred_draws <- imap_dfr(
  fits,
  \(fit, strain){
    as_draws_df(fit) %>%
      transmute(
        .iter  = .iteration,
        strain = strain,
        a     = b_a_Intercept  / 100,
        b     = b_b_Intercept  / 10,
        tmax  = b_tmax_Intercept * 10,
        tmin  = b_tmin_Intercept * 10
      ) %>%
      crossing(sst) %>%
      mutate(
        growth = norberg_unscaled(temp, a, b, tmax, tmin)
      )
  }
)
print(pred_draws) 


growth_summary_sst <- pred_draws |>
  group_by(strain, Period, Scenario, quant) |>
  summarise(
    mean_growth = mean(growth),
    lci_95      = quantile(growth, 0.025),
    uci_95      = quantile(growth, 0.975),
    .groups     = "drop"
  ) |>
  arrange(strain, Period, Scenario, quant)

print(growth_summary_sst, digits = 3)


plot_dat <- pred_draws %>% 
  filter(
    Scenario == "SSP2-4.5",
    Period   %in% c("Near Term (2021-2040)",
                    "Long Term (2081-2100)"),
    quant == "Median"                # use growth at median SST
  ) %>% 
  mutate(
    Period = if_else(str_detect(Period, "2021"),
                     "Near-term", "Long-term"),
    Period = factor(Period, levels = c("Near-term", "Long-term")),
    strain = factor(strain, levels = c("CCAP 1085/20", "CCAP 1085/24", "UIO 483", "K1912"))
  )

period_cols <- c("Near-term" = "blue",  
                 "Long-term" = "red")

ggplot(plot_dat,
       aes(x = strain, y = growth, fill = Period, colour = Period)) +
  geom_violin(trim = FALSE, width = .85,
              position = position_dodge(width = .8), alpha = .3) +
  stat_summary(fun = mean, geom = "point",
               position = position_dodge(width = .8),
               colour = "black", size = 1.4) +
  scale_fill_manual(values = period_cols,  name = "Period") +
  scale_colour_manual(values = period_cols, name = "Period",
                      breaks = names(period_cols)) +
  
  labs(x = "Strain", y = "Growth rate µ (d\u207B\u00B9)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

#-------------------------------------------------------------------------------


draws_s54 <- pred_draws %>%         
  filter(
    Scenario == "SSP2-4.5",
    quant    == "Median",
    Period %in% c("Near Term (2021-2040)",
                  "Long Term (2081-2100)")
  ) %>% 
  mutate(
    Period = if_else(str_detect(Period, "2021"),
                     "Near-term", "Long-term"),
    # make sure the *strain* factor has the four names
    strain = factor(strain,
                    levels = c("CCAP 1085/20",
                               "CCAP 1085/24",
                               "UIO 483",
                               "K1912"))
  )


wanted_pairs <- list(
  c("UIO 483",        "K1912"),
  c("CCAP 1085/24",   "K1912"),
  c("UIO 483",        "CCAP 1085/20"),
  c("CCAP 1085/24",   "CCAP 1085/20")
)


pair_labels <- purrr::map_chr(wanted_pairs,
                              \(p) paste0(p[1], " \u2212 ", p[2]))  # U+2212 = true minus sign



contrast_one_period <- function(df_period, pairs){
  
  growth_list <- df_period %>% 
    split(.$strain) %>% 
    map(~ .x$growth)
  
  map_dfr(pairs, \(pr){
    d1 <- growth_list[[ pr[1] ]]
    d2 <- growth_list[[ pr[2] ]]
    n  <- min(length(d1), length(d2))
    
    diff <- d1[seq_len(n)] - d2[seq_len(n)]
    
    tibble(
      strain_1  = pr[1],
      strain_2  = pr[2],
      mean_diff = mean(diff),
      lci_95    = quantile(diff, .025),
      uci_95    = quantile(diff, .975),
      p_gt0     = mean(diff > 0)
    )
  })
}


contrast_tbl <- draws_s54 %>% 
  group_by(Period) %>% 
  group_modify(~ contrast_one_period(.x, wanted_pairs)) %>% 
  ungroup() %>% 
  mutate(
    comp = paste0(strain_1, " \u2212 ", strain_2),          # create the label
    comp = factor(comp, levels = pair_labels),              # enforce wanted order
    Period = factor(Period, levels = c("Near-term", "Long-term"))
  )


ggplot(contrast_tbl, aes(x = mean_diff, y = comp)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbarh(aes(xmin = lci_95, xmax = uci_95),
                 height = 0.25, linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x        = "Growth-rate difference µ (d⁻¹)",
    y        = NULL,
    title    = "Pairwise contrasts of strains",
    subtitle = "Scenario SSP2-4.5"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(face = "bold"))

