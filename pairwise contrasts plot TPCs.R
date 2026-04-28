
library (tidyverse)

while (!is.null(dev.list())) dev.off()   # close everything that might be open
dev.new()   
#combine all contrast tables
contrast_df <- bind_rows(
  tmax_unscaled_contrasts     %>% mutate(trait = "a) Tmax °C"),
  tmin_unscaled_contrasts     %>% mutate(trait = "b) Tmin °C"),
  Topt_contrasts     %>% mutate(trait = "c) Topt °C"),
  mumax_unscaled_contrasts    %>% mutate(trait = "d) μmax (day -1)"),
  Q10_contrasts %>% mutate(trait = "e) Q10"),
  breadth_contrasts           %>% mutate(trait = "f) ThermalBreadth at 80% μmax")
  ) %>% 
  mutate(pair = paste(strain_1, "–", strain_2),
         pair = fct_reorder(pair, mean_diff, .desc = TRUE),  
         sig   = if_else(sign(lci_95) == sign(uci_95),
                         "Significant", "Not significant"),
         trait = factor(trait,
                        levels = c("a) Tmax °C",
                                   "b) Tmin °C",
                                   "c) Topt °C",
                                   "d) μmax (day -1)",
                                   "e) Q10",
                                   "f) ThermalBreadth at 80% μmax"))
  ) 
  

ggplot(contrast_df,
       aes(x = mean_diff, y = pair)) +
  geom_vline(xintercept = 0, colour = "grey70", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lci_95, xmax = uci_95),
                 height = .25, linewidth = .8) +
  geom_point(size = 3, aes(colour = sig)) +
  scale_colour_manual(values = c("Not significant" = "blue",
                                 "Significant"      = "green"),
                      name = NULL) +
  facet_wrap(~ trait, scales = "free_y",nrow=3) +
  labs(x = "Posterior mean difference",
       y = NULL)+
       theme_bw(base_size = 10) +
  theme(panel.spacing   = unit(1, "lines"),
        legend.position = "bottom",
        axis.text.x     = element_text(angle = 90,
                                       vjust  = 0.5,
                                       hjust  = 0.5)) +
  coord_flip()          
